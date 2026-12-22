#include "check.hpp"
#include "audphys/room.hpp"
#include "audphys/fourier.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <numbers>
#include <cstdio>
#include <vector>

using namespace audphys;
using namespace audphys::room;

namespace {
const double RATE = 48000.0;
double sum(const std::vector<float>& y) { double s = 0; for (float v : y) s += double(v) * v; return std::sqrt(s); }  // the pulse's size: root of its energy
// Reverberation time from Schroeder's backward integration, fitted between -5 and -35 dB (T30 x 2)
double schroeder_t60(const std::vector<float>& y) {
	std::vector<double> E(y.size() + 1, 0.0);
	for (std::size_t i = y.size(); i-- > 0;) E[i] = E[i + 1] + double(y[i]) * y[i];
	double t5 = -1, t35 = -1;
	for (std::size_t i = 0; i < y.size(); ++i) {
		const double db = 10 * std::log10(E[i] / E[0]);
		if (t5 < 0 && db <= -5) t5 = i / RATE;
		if (t35 < 0 && db <= -35) { t35 = i / RATE; break; }
	}
	return 2.0 * (t35 - t5);
}
}

TEST(room_anechoic_direct_path) {
	// fully absorbing walls: only the direct sound, 1/R at R/c
	const Shoebox r = uniform(10, 8, 4, 1.0);
	const Point src{ 2, 3, 1.5 }, mic{ 6, 5, 1.5 };
	const double R = std::sqrt(16.0 + 4.0);
	const auto ir = impulse_response(r, src, { { mic, { 1, 0, 0 }, 0.0 } }, RATE, 0.1, 0.1);
	CHECK(ir.images == 1);
	CHECK_NEAR(sum(ir.channels[0]), 1.0 / R, 2e-2);  // the windowed sinc keeps ~97% of a unit pulse's energy
	std::size_t peak = 0;
	for (std::size_t i = 0; i < ir.channels[0].size(); ++i) if (std::abs(ir.channels[0][i]) > std::abs(ir.channels[0][peak])) peak = i;
	CHECK(std::abs(double(peak) - R / 343.0 * RATE) <= 0.5);
	// a cardioid facing away hears nothing; facing the source, all of it
	const auto back = impulse_response(r, src, { { mic, { 4, 2, 0 }, 0.5 } }, RATE, 0.1, 0.1);
	const auto front = impulse_response(r, src, { { mic, { -4, -2, 0 }, 0.5 } }, RATE, 0.1, 0.1);
	CHECK_ABS(sum(back.channels[0]), 0.0, 1e-6);
	CHECK_NEAR(sum(front.channels[0]), 1.0 / R, 2e-2);
}

TEST(room_reciprocity) {
	// swapping source and (omni) listener gives the same response
	const Shoebox r{ 7, 5, 3, { 0.1, 0.3, 0.2, 0.05, 0.4, 0.15 } };
	const Point a{ 1.2, 3.1, 1.0 }, b{ 5.3, 1.4, 2.2 };
	const auto ab = impulse_response(r, a, { { b, { 1, 0, 0 }, 0.0 } }, RATE, 0.15, 0.15);
	const auto ba = impulse_response(r, b, { { a, { 1, 0, 0 }, 0.0 } }, RATE, 0.15, 0.15);
	double worst = 0, scale = 0;
	for (std::size_t i = 0; i < ab.channels[0].size(); ++i) {
		worst = std::max(worst, double(std::abs(ab.channels[0][i] - ba.channels[0][i])));
		scale = std::max(scale, double(std::abs(ab.channels[0][i])));
	}
	CHECK_ABS(worst / scale, 0.0, 1e-5);
}

// Energy of the mirror-image field after time t: every direction u meets c t (|ux|/Lx + |uy|/Ly + |uz|/Lz)
// walls, so E(t) = mean over directions of (1 - alpha)^(that count) (times 1/R^2 from spreading, which
// the image density cancels). Its slope gives the images' own decay time.
double image_theory_t60(const Shoebox& r, double c = 343.0) {
	const int nt = 200, np = 400;
	auto E = [&](double t) {
		double s = 0, w = 0;
		for (int i = 0; i < nt; ++i) {
			const double th = std::numbers::pi * (i + 0.5) / nt;
			for (int j = 0; j < np; ++j) {
				const double ph = 2 * std::numbers::pi * (j + 0.5) / np;
				const double ux = std::sin(th) * std::cos(ph), uy = std::sin(th) * std::sin(ph), uz = std::cos(th);
				const double n = c * t * (std::abs(ux) / r.lx + std::abs(uy) / r.ly + std::abs(uz) / r.lz);
				s += std::sin(th) * std::pow(1 - r.absorption[0], n);
				w += std::sin(th);
			}
		}
		return s / w;
	};
	// Schroeder-style: integrated energy from t to infinity, fitted from -5 to -35 dB
	const double dt = 0.002;
	std::vector<double> e;
	for (double t = 0; t < 3.0; t += dt) e.push_back(E(t));
	std::vector<double> I(e.size() + 1, 0.0);
	for (std::size_t i = e.size(); i-- > 0;) I[i] = I[i + 1] + e[i];
	double t5 = -1, t35 = -1;
	for (std::size_t i = 0; i < e.size(); ++i) {
		const double db = 10 * std::log10(I[i] / I[0]);
		if (t5 < 0 && db <= -5) t5 = i * dt;
		if (t35 < 0 && db <= -35) { t35 = i * dt; break; }
	}
	return 2.0 * (t35 - t5);
}

TEST(room_decay_matches_reverberation_formulas) {
	const Shoebox r = uniform(8, 6, 4, 0.25);
	const Point src{ 2.1, 1.7, 1.3 };
	const std::vector<Capsule> mic{ { { 5.6, 4.1, 1.7 }, { 1, 0, 0 }, 0.0 } };
	// images only: they follow the direction-averaged prediction (checked independently of the image
	// sum above: an integral over directions), which decays more slowly than
	// Eyring's diffuse field (and Eyring more quickly than Sabine)
	const auto ir = impulse_response(r, src, mic, RATE, 1.2, 1.2);
	const double measured = schroeder_t60(ir.channels[0]), theory = image_theory_t60(r);
	CHECK(sabine_t60(r) > eyring_t60(r));
	CHECK(measured > eyring_t60(r));
	CHECK_NEAR(measured, theory, 0.05);
	// with the diffuse tail after 0.2 s the room rings at close to Eyring's time
	const auto mixed = impulse_response(r, src, mic, RATE, 1.2, 0.2);
	CHECK_NEAR(schroeder_t60(mixed.channels[0]), eyring_t60(r), 0.12);
	printf("    image T60 %.3f (theory %.3f), with tail %.3f, Eyring %.3f, Sabine %.3f\n", measured, theory,
	       schroeder_t60(mixed.channels[0]), eyring_t60(r), sabine_t60(r));
}

// Only the floor reflects (beta = 0.8): the response is the direct sound plus one floor bounce, from the
// mirror image below the floor, at its own delay and with amplitude 0.8 / R'
TEST(room_floor_reflection) {
	const Shoebox r{ 10, 8, 4, { 1, 1, 1, 1, 0.36, 1 } };
	const Point src{ 2, 3, 1.2 }, mic{ 7, 3, 1.6 };
	const double R1 = std::hypot(5.0, 0.4), R2 = std::hypot(5.0, 2.8);
	const auto ir = impulse_response(r, src, { { mic, { 1, 0, 0 }, 0.0 } }, RATE, 0.1, 0.1);
	CHECK(ir.images == 2);
	auto size_near = [&](double R) {
		const std::size_t c = std::size_t(std::lround(R / 343.0 * RATE));
		double e = 0; for (std::size_t i = c - 12; i <= c + 12; ++i) e += double(ir.channels[0][i]) * ir.channels[0][i];
		return std::sqrt(e);
	};
	CHECK_NEAR(size_near(R2) / size_near(R1), 0.8 * R1 / R2, 1e-2);
}

// ---- walls that absorb differently by frequency ----

namespace {
// The response kept to one frequency range: a linear-phase band-pass (difference of two Blackman-windowed
// sinc low-passes, stop band below -70 dB), so that the band's decay is not masked by leakage
std::vector<float> band_only(const std::vector<float>& y, double lo, double hi) {
	const int M = 1024;
	auto lp = [&](double fc) {
		std::vector<double> h(2 * M + 1);
		const double w = 2.0 * fc / RATE;
		for (int n = -M; n <= M; ++n) {
			const double t = double(n + M) / (2 * M), x = std::numbers::pi * n;
			h[std::size_t(n + M)] = (n == 0 ? w : std::sin(w * x) / x) * (0.42 - 0.5 * std::cos(2 * std::numbers::pi * t) + 0.08 * std::cos(4 * std::numbers::pi * t));
		}
		return h;
	};
	auto h = lp(hi);
	const auto l = lp(lo);
	for (std::size_t i = 0; i < h.size(); ++i) h[i] -= l[i];
	const auto z = fourier::convolve(std::vector<double>(y.begin(), y.end()), h);
	return std::vector<float>(z.begin() + M, z.begin() + M + long(y.size()));
}
}

TEST(room_flat_absorption_is_the_plain_shoebox) {
	// one band of walls: exactly the response with the Shoebox's own absorption
	const Shoebox r{ 7, 5, 3, { 0.1, 0.3, 0.2, 0.05, 0.4, 0.15 } };
	const Pose src{ { 1.5, 2.0, 1.1 }, 0.4, 0.1 };
	const std::vector<Capsule> mic{ { { 5.0, 3.5, 1.6 }, { 1, 0, 0 }, 0.5 } };
	const auto a = impulse_response(r, src, piston(0.15), mic, RATE, 0.4, 0.15);
	const auto b = impulse_response(r, Absorption::flat(r), src, piston(0.15), mic, RATE, 0.4, 0.15);
	CHECK(a.channels[0] == b.channels[0]);
	CHECK(a.t60 == b.t60);
	CHECK(b.band_edges.size() == 3 && b.band_t60.size() == 4);
	// several bands that all hold the same walls: the same response, up to rounding in the band filters.
	// (With a source whose gain changes inside a band, like a piston, the finer bands sample it more
	// finely and the responses differ; this one's gain depends on the band alone.)
	const Directivity stepped{ { 500, 2000, 8000 }, [](std::size_t b, double, const Point& d) { return 1.0 + 0.3 * double(b) * d.x; } };
	const auto a2 = impulse_response(r, src, stepped, mic, RATE, 0.4, 0.15);
	const Absorption same{ { 250, 1000, 4000 }, { r.absorption, r.absorption, r.absorption, r.absorption } };
	const auto c = impulse_response(r, same, src, stepped, mic, RATE, 0.4, 0.15);
	CHECK(c.band_edges == (std::vector<double>{ 250, 500, 1000, 2000, 4000, 8000 }));
	double worst = 0, top = 0;
	for (std::size_t i = 0; i < a2.channels[0].size(); ++i) {
		worst = std::max(worst, double(std::abs(a2.channels[0][i] - c.channels[0][i])));
		top = std::max(top, double(std::abs(a2.channels[0][i])));
	}
	CHECK_ABS(worst / top, 0.0, 1e-5);
}

TEST(room_banded_walls_ring_at_each_bands_time) {
	// hard below 1 kHz, soft above (like a room hung with curtains): the bass rings on, the treble dies
	const Shoebox size{ 8, 6, 4, {} };
	const Absorption walls{ { 1000 }, { { 0.08, 0.08, 0.08, 0.08, 0.08, 0.08 }, { 0.5, 0.5, 0.5, 0.5, 0.5, 0.5 } } };
	const auto t = eyring_t60(size, walls);
	CHECK(t.size() == 2);
	CHECK_NEAR(t[0], eyring_t60(uniform(8, 6, 4, 0.08)), 1e-12);
	CHECK_NEAR(t[1], eyring_t60(uniform(8, 6, 4, 0.5)), 1e-12);
	const Pose src{ { 2.1, 1.7, 1.3 } };
	const auto ir = impulse_response(size, walls, src, Directivity::omni(), { { { 5.6, 4.1, 1.7 }, { 1, 0, 0 }, 0.0 } }, RATE, 2.5, 0.2);
	CHECK(ir.band_t60.size() == 2);
	CHECK_NEAR(ir.t60, t[0], 1e-12);  // 707 Hz is in the lower band
	const double low = schroeder_t60(band_only(ir.channels[0], 125, 700)), high = schroeder_t60(band_only(ir.channels[0], 1500, 8000));
	// each band rings like a room with that band's walls everywhere
	const auto hard = impulse_response(uniform(8, 6, 4, 0.08), src.position, { { { 5.6, 4.1, 1.7 }, { 1, 0, 0 }, 0.0 } }, RATE, 2.5, 0.2);
	const auto soft = impulse_response(uniform(8, 6, 4, 0.5), src.position, { { { 5.6, 4.1, 1.7 }, { 1, 0, 0 }, 0.0 } }, RATE, 2.5, 0.2);
	const double low_ref = schroeder_t60(band_only(hard.channels[0], 125, 700)), high_ref = schroeder_t60(band_only(soft.channels[0], 1500, 8000));
	CHECK_NEAR(low, low_ref, 0.03);
	CHECK_NEAR(high, high_ref, 0.03);
	// the long one is mostly diffuse tail, at Eyring's time; the short one dies within the mirror images,
	// which decay a little more slowly than Eyring (room_decay_matches_reverberation_formulas)
	CHECK_NEAR(low, t[0], 0.12);
	CHECK(high < 0.2 * low);
	printf("    below 1 kHz T60 %.3f (hard room %.3f, Eyring %.3f), above %.3f (soft room %.3f, Eyring %.3f)\n", low, low_ref, t[0],
	       high, high_ref, t[1]);
}

TEST(room_banded_walls_are_checked) {
	const Shoebox size{ 5, 4, 3, {} };
	bool count = false, order = false, range = false;
	try { eyring_t60(size, Absorption{ { 500 }, { { 0.1, 0.1, 0.1, 0.1, 0.1, 0.1 } } }); } catch (const std::invalid_argument&) { count = true; }
	try { eyring_t60(size, Absorption{ { 900, 300 }, std::vector<std::array<double, 6>>(3, { 0.1, 0.1, 0.1, 0.1, 0.1, 0.1 }) }); } catch (const std::invalid_argument&) { order = true; }
	try { eyring_t60(size, Absorption{ {}, { { 0.1, 0.1, 1.2, 0.1, 0.1, 0.1 } } }); } catch (const std::invalid_argument&) { range = true; }
	CHECK(count && order && range);
	const Absorption w{ { 250, 1000 }, std::vector<std::array<double, 6>>(3) };
	CHECK(w.band_of(100) == 0 && w.band_of(250) == 1 && w.band_of(999) == 1 && w.band_of(5000) == 2);
}

// ---- directivity ----

TEST(room_directivity_bands_sum_to_the_plain_response) {
	// the same gain in every band: the band filters add back up to exactly the omni response
	const Shoebox r{ 7, 5, 3, { 0.1, 0.3, 0.2, 0.05, 0.4, 0.15 } };
	const Point s{ 1.5, 2.0, 1.1 }, m{ 5.0, 3.5, 1.6 };
	Directivity flat{ { 500, 2000, 8000 }, [](std::size_t, double, const Point&) { return 1.0; } };
	const auto a = impulse_response(r, s, { { m, { 1, 0, 0 }, 0.0 } }, RATE, 0.4, 0.15);
	const auto b = impulse_response(r, Pose{ s, 0.7, 0.0 }, flat, { { m, { 1, 0, 0 }, 0.0 } }, RATE, 0.4, 0.15);
	double worst = 0, top = 0;
	for (std::size_t i = 0; i < a.channels[0].size(); ++i) {
		worst = std::max(worst, double(std::abs(a.channels[0][i] - b.channels[0][i])));
		top = std::max(top, double(std::abs(a.channels[0][i])));
	}
	CHECK_ABS(worst / top, 0.0, 1e-5);
}

TEST(room_directivity_follows_facing_and_mirrors) {
	// a one-band cardioid source (1 + cos) / 2, in a room whose only reflecting wall is x = 0 (beta 0.8)
	Directivity card{ {}, [](std::size_t, double, const Point& d) { return 0.5 * (1.0 + d.x); } };
	const Shoebox anechoic = uniform(10, 8, 4, 1.0);
	const Point s{ 2, 3, 1.5 }, m{ 6, 3, 1.5 };
	auto size = [&](const Response& ir) { return sum(ir.channels[0]); };
	const std::vector<Capsule> omni{ { m, { 1, 0, 0 }, 0.0 } };
	// compared with an omni source at the same spot (same pulse shape), facing the mic, side-on, away
	const double ref = size(impulse_response(anechoic, s, omni, RATE, 0.1, 0.1));
	CHECK_NEAR(size(impulse_response(anechoic, Pose{ s, 0.0 }, card, omni, RATE, 0.1, 0.1)) / ref, 1.0, 1e-6);
	CHECK_NEAR(size(impulse_response(anechoic, Pose{ s, std::numbers::pi / 2 }, card, omni, RATE, 0.1, 0.1)) / ref, 0.5, 1e-6);
	CHECK_ABS(size(impulse_response(anechoic, Pose{ s, std::numbers::pi }, card, omni, RATE, 0.1, 0.1)) / ref, 0.0, 1e-6);
	// Facing the wall, away from the mic: no direct sound, but the wall's mirror image faces the mic, so
	// the reflection is as strong as an omni source's
	const Shoebox wall{ 10, 8, 4, { 0.36, 1, 1, 1, 1, 1 } };
	auto size_near = [&](const Response& ir, double R) {
		const std::size_t c = std::size_t(std::lround(R / 343.0 * RATE));
		double e = 0; for (std::size_t i = c - 12; i <= c + 12; ++i) e += double(ir.channels[0][i]) * ir.channels[0][i];
		return std::sqrt(e);
	};
	const auto ir = impulse_response(wall, Pose{ s, std::numbers::pi }, card, omni, RATE, 0.1, 0.1);
	const auto om = impulse_response(wall, s, omni, RATE, 0.1, 0.1);
	CHECK_ABS(size_near(ir, 4.0) / size_near(om, 4.0), 0.0, 3e-3);  // what is left is the 20 Hz high-pass's ringing
	CHECK_NEAR(size_near(ir, 8.0) / size_near(om, 8.0), 1.0, 3e-3);
}

TEST(room_directivity_patterns) {
	// dipole: power-normalized, on-axis gain sqrt(3) (directivity factor Q = 3)
	const auto d = dipole().normalized();
	for (std::size_t b = 0; b < d.bands(); ++b) {
		CHECK_NEAR(d.gain(b, d.centre(b), { 0, 0, 1 }), std::sqrt(3.0), 2e-3);
		CHECK_ABS(d.gain(b, d.centre(b), { 1, 0, 0 }), 0.0, 1e-12);
	}
	// a 20 cm disc: nearly omni at 250 Hz, strongly forward at 12 kHz
	const auto p = piston(0.2).normalized();
	const double lo_front = p.gain(0, 250, { 1, 0, 0 }), lo_back = p.gain(0, 250, { -1, 0, 0 });
	const double hi_front = p.gain(3, 12000, { 1, 0, 0 }), hi_side = p.gain(3, 12000, { 0, 1, 0 });
	CHECK(lo_back / lo_front > 0.6);
	CHECK(hi_front > 5.0 && hi_side / hi_front < 0.05);
	// a source that sends only low sound one way: what the mic gets has no highs
	Directivity lowonly{ { 500, 2000, 8000 }, [](std::size_t b, double, const Point&) { return b == 0 ? 1.0 : 0.0; } };
	const auto ir = impulse_response(uniform(10, 8, 4, 1.0), Pose{ { 2, 3, 1.5 } }, lowonly, { { { 6, 3, 1.5 }, { 1, 0, 0 }, 0.0 } }, RATE, 0.1, 0.1);
	std::vector<double> x(ir.channels[0].begin(), ir.channels[0].end());
	const auto X = fourier::rfft(x);
	double lo = 0, hi = 0;
	for (std::size_t k = 0; k < X.size(); ++k) { const double f = k * RATE / x.size(); (f < 400 ? lo : (f > 700 ? hi : lo)) += std::norm(X[k]) * (f < 400 || f > 700); }
	CHECK(hi / lo < 1e-3);
}

// ---- input checks and edge cases ----

TEST(room_rejects_bad_input) {
	const Shoebox r = uniform(6, 5, 3, 0.2);
	const Point s{ 2, 2, 1.5 };
	const std::vector<Capsule> mic{ { { 4, 3, 1.6 }, { 1, 0, 0 }, 0.0 } }, none;
	auto throws = [](auto f) { try { f(); } catch (const std::invalid_argument&) { return true; } return false; };
	CHECK(throws([&] { impulse_response(r, s, none, RATE, 0.1); }));
	CHECK(throws([&] { impulse_response(r, Pose{ s }, piston(0.1), none, RATE, 0.1); }));
	CHECK(throws([&] { impulse_response(r, Absorption::flat(r), Pose{ s }, piston(0.1), none, RATE, 0.1); }));
	CHECK(throws([&] { impulse_response(r, s, mic, RATE, 0.3, 0.0); }));
	CHECK(throws([&] { impulse_response(r, s, mic, RATE, 0.3, 0.005); }));  // before the direct sound arrives
	CHECK(throws([&] { impulse_response(r, s, mic, 0.0, 0.3); }));
	CHECK(throws([&] { impulse_response(r, s, mic, RATE, 0.0); }));
	CHECK(throws([&] { impulse_response(r, s, mic, RATE, 0.3, 0.25, -1); }));
	CHECK(throws([&] { impulse_response(r, s, { { { 4, 3, 1.6 }, { 1, 0, 0 }, 2.0 } }, RATE, 0.3); }));
	CHECK(throws([&] { impulse_response(r, Point{ 7, 2, 1.5 }, mic, RATE, 0.3); }));
	CHECK(throws([&] { impulse_response(r, s, { { { 4, 3, -0.1 }, { 1, 0, 0 }, 0.0 } }, RATE, 0.3); }));
	// a short tail_from that still follows the direct sound: accepted, and every sample is a number
	const auto ir = impulse_response(r, s, mic, RATE, 0.3, 0.012);
	bool finite = true;
	for (float v : ir.channels[0]) finite = finite && std::isfinite(v);
	CHECK(finite);
}

TEST(room_lossless_reverberation_is_infinite) {
	CHECK(eyring_t60(uniform(6, 5, 3, 0.0)) == std::numeric_limits<double>::infinity());
	CHECK(sabine_t60(uniform(6, 5, 3, 0.0)) == std::numeric_limits<double>::infinity());
}

TEST(room_max_order_counts_bounces) {
	// at most one bounce per axis: for each axis no bounce, the 0 wall or the L wall, 3 x 3 x 3 images
	const auto ir = impulse_response(uniform(6, 5, 3, 0.1), Point{ 2, 2, 1.5 }, { { { 4, 3, 1.6 }, { 1, 0, 0 }, 0.0 } }, RATE, 0.2, 0.2, 1);
	CHECK(ir.images == 27);
}

TEST(room_low_bands_are_separated) {
	// the 125-250 Hz band fully absorbing, the bands either side barely: late in the response almost
	// nothing is left between 125 and 250 Hz, while both neighbours ring on
	const double rate = 16000;
	const Shoebox size{ 5, 4, 3, {} };
	const std::array<double, 6> hard{ 0.05, 0.05, 0.05, 0.05, 0.05, 0.05 }, dead{ 1, 1, 1, 1, 1, 1 };
	const Absorption walls{ { 125, 250 }, { hard, dead, hard } };
	const auto ir = impulse_response(size, walls, Pose{ { 1.3, 1.1, 1.2 } }, Directivity::omni(), { { { 3.6, 2.7, 1.7 }, { 1, 0, 0 }, 0.0 } }, rate, 0.9, 0.1);
	const std::size_t a = std::size_t(0.3 * rate);
	std::vector<double> late(ir.channels[0].begin() + long(a), ir.channels[0].end());
	for (std::size_t i = 0; i < late.size(); ++i) {  // Blackman window: keeps the strong neighbours from leaking into the gap
		const double x = 2 * std::numbers::pi * double(i) / double(late.size() - 1);
		late[i] *= 0.42 - 0.5 * std::cos(x) + 0.08 * std::cos(2 * x);
	}
	const auto X = fourier::rfft(late);
	auto band = [&](double lo, double hi) {
		double e = 0; int n = 0;
		for (std::size_t k = 0; k < X.size(); ++k) { const double f = k * rate / late.size(); if (f >= lo && f <= hi) { e += std::norm(X[k]); ++n; } }
		return e / n;
	};
	const double mid = band(160, 195), below = band(50, 80), above = band(330, 400);
	printf("    late power 160-195 Hz vs 50-80 Hz: %.1f dB, vs 330-400 Hz: %.1f dB\n", 10 * std::log10(mid / below), 10 * std::log10(mid / above));
	CHECK(mid < 1e-4 * below && mid < 1e-4 * above);  // below -40 dB
}

TEST(room_normalized_at_asked_frequency) {
	// a piston asked at the centres of bands merged with octave walls keeps unit mean power
	const auto p = piston(0.15).normalized();
	for (double fc : { 177.0, 354.0, 707.0, 1414.0, 2828.0, 5657.0 }) {
		const std::size_t b = std::size_t(std::upper_bound(p.edges.begin(), p.edges.end(), fc) - p.edges.begin());
		const int n = 2000;
		double s = 0;
		for (int i = 0; i < n; ++i) {
			const double z = 1.0 - (2.0 * i + 1.0) / n, rr = std::sqrt(1.0 - z * z), ph = i * 2.399963229728653;
			const double g = p.gain(b, fc, { rr * std::cos(ph), rr * std::sin(ph), z });
			s += g * g;
		}
		CHECK_NEAR(s / n, 1.0, 1e-2);
	}
}

TEST(room_dipole_back_is_opposite_polarity) {
	// a vertical dipole, a mic straight above, only the floor reflecting: the direct sound leaves upward
	// (positive), the floor reflection leaves downward (negative) and arrives 1/3 as strong
	const Shoebox r{ 4, 4, 3, { 1, 1, 1, 1, 0, 1 } };
	const auto ir = impulse_response(r, Pose{ { 2, 2, 1 } }, dipole(), { { { 2, 2, 2 }, { 1, 0, 0 }, 0.0 } }, RATE, 0.02, 0.02);
	auto peak = [&](double R) {  // the pulse's size (root of its energy) with the sign of its largest sample
		const long c = std::lround(R / 343.0 * RATE);
		double best = 0, e = 0;
		for (long i = c - 12; i <= c + 12; ++i) {
			const double v = ir.channels[0][std::size_t(i)];
			e += v * v;
			if (std::abs(v) > std::abs(best)) best = v;
		}
		return std::copysign(std::sqrt(e), best);
	};
	const double direct = peak(1.0), floor = peak(3.0);
	CHECK(direct > 0 && floor < 0);
	CHECK_NEAR(-floor / direct, 1.0 / 3.0, 2e-2);
}

TEST(room_tail_is_one_diffuse_field) {
	// coincident capsules hear the same tail; capsules 2-2.5 m apart hear nearly independent ones
	const Shoebox r = uniform(7, 5, 3, 0.2);
	const Point s{ 1.5, 2.0, 1.2 };
	const std::vector<Capsule> caps{ { { 4.0, 2.5, 1.5 }, { 1, 0, 0 }, 0.0 }, { { 4.0, 2.5, 1.5 }, { 1, 0, 0 }, 0.0 }, { { 4.0, 0.5, 1.5 }, { 1, 0, 0 }, 0.0 },
	                                  { { 6.5, 2.5, 1.5 }, { 1, 0, 0 }, 0.0 } };
	const auto ir = impulse_response(r, s, caps, RATE, 0.5, 0.1);
	auto corr = [&](std::size_t i, std::size_t j) {
		double xy = 0, xx = 0, yy = 0;
		for (std::size_t n = std::size_t(0.2 * RATE); n < ir.channels[0].size(); ++n) {
			const double x = ir.channels[i][n], y = ir.channels[j][n];
			xy += x * y; xx += x * x; yy += y * y;
		}
		return xy / std::sqrt(xx * yy);
	};
	printf("    tail correlation: coincident %.3f, 2 m apart %.3f, 2.5 m apart %.3f\n", corr(0, 1), corr(0, 2), corr(0, 3));
	CHECK(corr(0, 1) > 0.95);
	CHECK(std::abs(corr(0, 2)) < 0.1 && std::abs(corr(0, 3)) < 0.1);
}

TEST(room_absorption_from_octaves) {
	std::array<std::array<double, 6>, 6> o{};
	for (auto& s : o) s = { 0.1, 0.2, 0.3, 0.4, 0.5, 0.6 };
	const auto a = room::Absorption::from_octaves(o);
	CHECK(a.bands.size() == 7 && a.edges.size() == 6);
	CHECK(a.bands[a.band_of(125.0)][0] == 0.1 && a.bands[a.band_of(10000.0)][5] == 0.6);
	CHECK_NEAR(a.bands[a.band_of(350.0)][3], 0.25, 1e-12);  // between the 250 and 500 Hz octaves
}
