#include "check.hpp"
#include "audphys/room.hpp"
#include "audphys/fourier.hpp"

#include <cmath>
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
