#include "audphys/room.hpp"

#include "audphys/acoustics.hpp"
#include "audphys/fourier.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <numbers>
#include <random>
#include <stdexcept>

namespace audphys::room {

namespace {
const double PI = std::numbers::pi;
}

double Shoebox::mean_absorption() const {
	const double ax = ly * lz, ay = lx * lz, az = lx * ly;
	return (ax * (absorption[0] + absorption[1]) + ay * (absorption[2] + absorption[3]) + az * (absorption[4] + absorption[5])) / surface();
}

Shoebox uniform(double lx, double ly, double lz, double alpha) {
	return { lx, ly, lz, { alpha, alpha, alpha, alpha, alpha, alpha } };
}

double sabine_t60(const Shoebox& r, const Air& air) {
	// 24 ln(10) / c = 0.161 s/m at c = 343 m/s
	const double a = r.mean_absorption();
	if (a == 0.0) return std::numeric_limits<double>::infinity();  // a lossless room rings for ever
	return 24.0 * std::log(10.0) / air.get_c() * r.volume() / (r.surface() * a);
}

double eyring_t60(const Shoebox& r, const Air& air) {
	const double a = r.mean_absorption();
	if (a == 0.0) return std::numeric_limits<double>::infinity();
	// log1p(-a) is ln(1 - a) without the rounding loss at small a
	return 24.0 * std::log(10.0) / air.get_c() * r.volume() / (-r.surface() * std::log1p(-std::min(a, 0.999999)));
}

std::size_t Absorption::band_of(double f) const {
	return std::size_t(std::upper_bound(edges.begin(), edges.end(), f) - edges.begin());
}

Absorption Absorption::from_octaves(const std::array<std::array<double, 6>, 6>& octaves) {
	Absorption a{ { 250, 500, 1000, 2000, 4000, 8000 }, std::vector<std::array<double, 6>>(7) };
	for (std::size_t s = 0; s < 6; ++s) {
		const auto& o = octaves[s];
		a.bands[0][s] = o[0];
		for (std::size_t b = 1; b <= 4; ++b) a.bands[b][s] = 0.5 * (o[b] + o[b + 1]);
		a.bands[5][s] = a.bands[6][s] = o[5];
	}
	return a;
}

Absorption Absorption::flat(const Shoebox& room) { return { {}, { room.absorption } }; }

namespace {
void check(const Absorption& w) {
	if (w.bands.size() != w.edges.size() + 1) throw std::invalid_argument("room: Absorption needs one entry per band (edges + 1)");
	for (std::size_t i = 0; i < w.edges.size(); ++i)
		if (!(w.edges[i] > 0.0) || (i > 0 && !(w.edges[i] > w.edges[i - 1]))) throw std::invalid_argument("room: band edges must be positive and ascending");
	for (const auto& b : w.bands)
		for (double a : b) if (!(a >= 0.0 && a <= 1.0)) throw std::invalid_argument("room: absorption must be in [0, 1]");
}
Shoebox with(const Shoebox& room, const std::array<double, 6>& absorption) { return { room.lx, room.ly, room.lz, absorption }; }

// What every impulse_response needs, checked once before any work
void check_inputs(const Shoebox& room, const Point& source, const std::vector<Capsule>& caps, double rate, double length,
                  double tail_from, int max_order) {
	if (!(room.lx > 0 && room.ly > 0 && room.lz > 0)) throw std::invalid_argument("room: dimensions must be > 0");
	if (caps.empty()) throw std::invalid_argument("room: need at least one capsule");
	if (!(rate > 0)) throw std::invalid_argument("room: rate must be > 0");
	if (!(length > 0)) throw std::invalid_argument("room: length must be > 0");
	if (!(tail_from > 0)) throw std::invalid_argument("room: tail_from must be > 0");
	if (max_order < 0) throw std::invalid_argument("room: max_order must be >= 0");
	// outside the room the mirror images mean nothing
	auto inside = [&](const Point& p) { return p.x >= 0 && p.x <= room.lx && p.y >= 0 && p.y <= room.ly && p.z >= 0 && p.z <= room.lz; };
	if (!inside(source)) throw std::invalid_argument("room: the source must be inside the room");
	for (const auto& cp : caps) {
		if (!(cp.pattern >= 0.0 && cp.pattern <= 1.0)) throw std::invalid_argument("room: capsule pattern must be in [0, 1]");
		if (!inside(cp.position)) throw std::invalid_argument("room: capsules must be inside the room");
	}
}
}

std::vector<double> eyring_t60(const Shoebox& room, const Absorption& walls, const Air& air) {
	check(walls);
	std::vector<double> t;
	for (const auto& b : walls.bands) t.push_back(eyring_t60(with(room, b), air));
	return t;
}

namespace {
// One band's response: every image weighted by gain(direction leaving the source, in its own frame).
// field: each capsule's tail noise, made on first use and kept for the other bands.
Response band_response(const Shoebox& room, const Pose& pose, const std::function<double(const Point&)>& emit,
                       const std::vector<Capsule>& caps, double rate, double length, double tail_from, int max_order,
                       unsigned seed, const Air& air, std::vector<std::vector<double>>& field) {
	const Point s = pose.position;
	// the source's frame: forward f, left l, up u
	const double cp = std::cos(pose.pitch);
	const double f[3] = { cp * std::cos(pose.yaw), cp * std::sin(pose.yaw), std::sin(pose.pitch) };
	const double l[3] = { -std::sin(pose.yaw), std::cos(pose.yaw), 0.0 };
	const double u[3] = { f[1] * l[2] - f[2] * l[1], f[2] * l[0] - f[0] * l[2], f[0] * l[1] - f[1] * l[0] };
	if (!(room.lx > 0 && room.ly > 0 && room.lz > 0)) throw std::invalid_argument("room: dimensions must be > 0");
	for (double a : room.absorption) if (!(a >= 0.0 && a <= 1.0)) throw std::invalid_argument("room: absorption must be in [0, 1]");
	const std::size_t N = std::size_t(std::ceil(length * rate));
	Response out;
	out.channels.assign(caps.size(), std::vector<float>(N, 0.0f));
	const double c = air.get_c();
	const double beta[6] = { std::sqrt(1 - room.absorption[0]), std::sqrt(1 - room.absorption[1]), std::sqrt(1 - room.absorption[2]),
	                         std::sqrt(1 - room.absorption[3]), std::sqrt(1 - room.absorption[4]), std::sqrt(1 - room.absorption[5]) };
	const double L[3] = { room.lx, room.ly, room.lz }, S[3] = { s.x, s.y, s.z };
	const double t_img = std::min(tail_from, length);
	const double reach = c * t_img;
	const int HALF = 8;  // windowed-sinc half width [samples]
	// For each capsule: unit axis
	std::vector<std::array<double, 3>> ax;
	for (const auto& cp : caps) {
		const double n = std::sqrt(cp.axis.x * cp.axis.x + cp.axis.y * cp.axis.y + cp.axis.z * cp.axis.z);
		if (!(n > 0.0) && cp.pattern != 0.0) throw std::invalid_argument("room: capsule axis must be non-zero");
		ax.push_back(n > 0 ? std::array<double, 3>{ cp.axis.x / n, cp.axis.y / n, cp.axis.z / n } : std::array<double, 3>{ 0, 0, 0 });
	}
	// image coordinate along one axis, and the bounces it took: (1 - 2p) S + 2 n L, |n - p| on the 0 wall, |n| on the L wall.
	// Images with more than max_order bounces on any one axis are skipped.
	auto nmax = [&](int k) { return std::min(max_order, int(std::ceil(reach / (2 * L[k]))) + 1); };
	const int NX = nmax(0), NY = nmax(1), NZ = nmax(2);
	for (int nx = -NX; nx <= NX; ++nx)
		for (int px = 0; px < 2; ++px) {
			if (std::abs(nx - px) + std::abs(nx) > max_order) continue;  // bounces on the x walls
			const double X = (1 - 2 * px) * S[0] + 2 * nx * L[0];
			const double gx = std::pow(beta[0], std::abs(nx - px)) * std::pow(beta[1], std::abs(nx));
			for (int ny = -NY; ny <= NY; ++ny)
				for (int py = 0; py < 2; ++py) {
					if (std::abs(ny - py) + std::abs(ny) > max_order) continue;
					const double Y = (1 - 2 * py) * S[1] + 2 * ny * L[1];
					const double gy = std::pow(beta[2], std::abs(ny - py)) * std::pow(beta[3], std::abs(ny));
					for (int nz = -NZ; nz <= NZ; ++nz)
						for (int pz = 0; pz < 2; ++pz) {
							if (std::abs(nz - pz) + std::abs(nz) > max_order) continue;
							const double Z = (1 - 2 * pz) * S[2] + 2 * nz * L[2];
							const double g = gx * gy * std::pow(beta[4], std::abs(nz - pz)) * std::pow(beta[5], std::abs(nz));
							if (g <= 0.0) continue;
							bool used = false;
							for (std::size_t k = 0; k < caps.size(); ++k) {
								const Point& m = caps[k].position;
								const double dx = X - m.x, dy = Y - m.y, dz = Z - m.z;
								const double R = std::sqrt(dx * dx + dy * dy + dz * dz);
								if (R > reach) continue;
								used = true;
								const double Rc = std::max(R, 0.05);
								const double cosv = (dx * ax[k][0] + dy * ax[k][1] + dz * ax[k][2]) / Rc;
								// direction leaving the image toward the capsule, un-mirrored into the real source's frame
								const double ex = -(1 - 2 * px) * dx / Rc, ey = -(1 - 2 * py) * dy / Rc, ez = -(1 - 2 * pz) * dz / Rc;
								const double d = emit({ ex * f[0] + ey * f[1] + ez * f[2], ex * l[0] + ey * l[1] + ez * l[2], ex * u[0] + ey * u[1] + ez * u[2] });
								const double a = (g / Rc) * d * ((1 - caps[k].pattern) + caps[k].pattern * cosv);
								const double t = R / c * rate;
								const long i0 = long(std::floor(t));
								auto& y = out.channels[k];
								for (long i = i0 - HALF + 1; i <= i0 + HALF; ++i) {
									if (i < 0 || i >= long(N)) continue;
									const double u = double(i) - t;
									const double sinc = std::abs(u) < 1e-12 ? 1.0 : std::sin(PI * u) / (PI * u);
									const double win = 0.5 * (1 + std::cos(PI * u / HALF));
									y[std::size_t(i)] += float(a * sinc * win);
								}
							}
							if (used) ++out.images;
						}
				}
		}
	// Every image arrives with positive sign, so overlapping arrivals pile up a slowly varying offset
	// that real rooms (frequency-dependent walls) do not have; Allen & Berkley remove it with a high-pass.
	// Second-order Butterworth at 20 Hz, run forward and backward (no phase shift).
	{
		const double wc = std::tan(PI * 20.0 / rate), k = 1.0 / (1.0 + std::sqrt(2.0) * wc + wc * wc);
		const double b0 = k, b1 = -2 * k, b2 = k, a1 = 2 * (wc * wc - 1) * k, a2 = (1 - std::sqrt(2.0) * wc + wc * wc) * k;
		const std::size_t M = std::min(N, std::size_t(t_img * rate) + 2 * HALF + 1);
		for (auto& y : out.channels)
			for (int pass = 0; pass < 2; ++pass) {
				double x1 = 0, x2 = 0, y1 = 0, y2 = 0;
				for (std::size_t n = 0; n < M; ++n) {
					const std::size_t i = pass == 0 ? n : M - 1 - n;
					const double x0 = y[i], y0 = b0 * x0 + b1 * x1 + b2 * x2 - a1 * y1 - a2 * y2;
					x2 = x1; x1 = x0; y2 = y1; y1 = y0;
					y[i] = float(y0);
				}
			}
	}
	// Statistical tail: one diffuse field that every capsule hears. K plane waves of noise arrive from random
	// directions; each capsule weights them by its pattern and hears each at its own delay. Capsules at one
	// spot then share the same noise, and spaced omnis grow apart with frequency (coherence sin(kd)/(kd)),
	// as in a real diffuse field. Each capsule's level is matched to its own image response.
	out.t60 = eyring_t60(room, air);
	const long Nl = long(N), j0 = long(t_img * rate);
	if (j0 < Nl) {
		const long W = long(0.03 * rate), blend = long(0.01 * rate);
		const long start = std::max(0L, j0 - blend), len = Nl - start;
		if (field.empty()) {
			// each capsule's share of the diffuse field, scaled to unit rms; the same in every band
			const int K = 64;
			std::mt19937 rng(seed);
			std::normal_distribution<double> G(0.0, 1.0);
			std::uniform_real_distribution<double> U(0.0, 1.0);
			std::vector<std::array<double, 3>> dirs(K);
			for (auto& dv : dirs) {
				const double z = 2 * U(rng) - 1, ph = 2 * PI * U(rng), rz = std::sqrt(std::max(0.0, 1 - z * z));
				dv = { rz * std::cos(ph), rz * std::sin(ph), z };
			}
			const double D0 = std::sqrt(room.lx * room.lx + room.ly * room.ly + room.lz * room.lz);  // |dir . x| <= D0 anywhere inside
			const long span = long(std::ceil(2 * D0 / c * rate));
			const long nlen = len + span + 2 * HALF + 2;
			std::vector<std::vector<double>> noise(K, std::vector<double>(std::size_t(nlen)));
			for (auto& nz : noise) for (double& v : nz) v = G(rng);
			for (std::size_t k = 0; k < caps.size(); ++k) {
				const Point& m = caps[k].position;
				std::vector<double> raw(std::size_t(len), 0.0);
				for (int j = 0; j < K; ++j) {
					const auto& dv = dirs[std::size_t(j)];
					const double w = (1 - caps[k].pattern) + caps[k].pattern * (ax[k][0] * dv[0] + ax[k][1] * dv[1] + ax[k][2] * dv[2]);
					if (w == 0.0) continue;
					// a wave from direction dv reaches points further along dv first: delay (D0 - dv . x) / c
					const double q0 = double(span) - (D0 - (dv[0] * m.x + dv[1] * m.y + dv[2] * m.z)) / c * rate + HALF;
					const long i0 = long(std::floor(q0));
					double h[2 * HALF];
					for (int t = 0; t < 2 * HALF; ++t) {
						const double v = double(i0 - HALF + 1 + t) - q0;
						const double sinc = std::abs(v) < 1e-12 ? 1.0 : std::sin(PI * v) / (PI * v);
						h[t] = w * sinc * 0.5 * (1 + std::cos(PI * v / HALF));
					}
					const double* nj = noise[std::size_t(j)].data() + (i0 - HALF + 1);
					for (long i = 0; i < len; ++i) {
						double acc = 0.0;
						for (int t = 0; t < 2 * HALF; ++t) acc += h[t] * nj[i + t];
						raw[std::size_t(i)] += acc;
					}
				}
				double pr = 0.0;
				for (double v : raw) pr += v * v;
				if (pr > 0.0) for (double& v : raw) v /= std::sqrt(pr / double(len));
				field.push_back(std::move(raw));
			}
		}
		const double decay = 3.0 * std::log(10.0) / (out.t60 * rate);  // amplitude: 60 dB over T60
		for (std::size_t k = 0; k < caps.size(); ++k) {
			auto& y = out.channels[k];
			const Point& m = caps[k].position;
			// level of the image response just before the join: after the direct sound, short of the last sinc spill
			const double Rd = std::sqrt((s.x - m.x) * (s.x - m.x) + (s.y - m.y) * (s.y - m.y) + (s.z - m.z) * (s.z - m.z));
			const long direct = long(std::ceil(Rd / c * rate));
			const long a = std::max(direct + HALF, j0 - W - HALF), b = j0 - HALF;
			if (a >= b) throw std::invalid_argument("room: tail_from too short for this source-capsule distance");
			double p = 0.0;
			for (long i = a; i < b; ++i) p += double(y[std::size_t(i)]) * y[std::size_t(i)];
			const double scale = std::sqrt(p / double(b - a));
			const double t_ref = 0.5 * double(a + b);
			const auto& raw = field[k];
			// blend over 10 ms: the images fade out, the noise fades in
			for (long i = start; i < Nl; ++i) {
				const double env = scale * std::exp(-decay * (double(i) - t_ref));
				const double wb = i < j0 ? double(i - start) / double(j0 - start) : 1.0;
				y[std::size_t(i)] = float((1 - wb) * y[std::size_t(i)] + wb * env * raw[std::size_t(i - start)]);
			}
		}
	}
	return out;
}

// Linear-phase low-pass (windowed sinc, Blackman), 2M + 1 taps, cutoff fc
std::vector<double> lowpass(double fc, double rate, int M) {
	std::vector<double> h(std::size_t(2 * M + 1));
	const double w = 2.0 * fc / rate;
	for (int n = -M; n <= M; ++n) {
		const double x = PI * w * n;
		const double sinc = n == 0 ? w : std::sin(x) / (PI * n);
		const double t = double(n + M) / (2 * M);
		h[std::size_t(n + M)] = sinc * (0.42 - 0.5 * std::cos(2 * PI * t) + 0.08 * std::cos(4 * PI * t));
	}
	return h;
}
} // namespace

Response impulse_response(const Shoebox& room, const Point& s, const std::vector<Capsule>& caps, double rate, double length,
                          double tail_from, int max_order, unsigned seed, const Air& air) {
	check_inputs(room, s, caps, rate, length, tail_from, max_order);
	std::vector<std::vector<double>> field;
	return band_response(room, Pose{ s }, [](const Point&) { return 1.0; }, caps, rate, length, tail_from, max_order, seed, air, field);
}

namespace {
// The response built in bands: band b uses room_of(b) and the source gains emit_of(b) (a function of the
// direction), its images and tail filtered to the band, and the bands summed. The filters are
// complementary (low-pass at the first edge, differences of low-passes between, the rest above the last):
// they add up to exactly the original when every band is the same.
Response banded(const std::vector<double>& edges, const std::function<Shoebox(std::size_t)>& room_of,
                const std::function<std::function<double(const Point&)>(std::size_t)>& emit_of, const Pose& pose,
                const std::vector<Capsule>& caps, double rate, double length, double tail_from, int max_order, unsigned seed,
                const Air& air) {
	const std::size_t B = edges.size() + 1;
	std::vector<std::vector<double>> field;  // the tail's noise, shared by every band
	if (B == 1) {
		Response r = band_response(room_of(0), pose, emit_of(0), caps, rate, length, tail_from, max_order, seed, air, field);
		r.band_t60 = { r.t60 };
		return r;
	}
	// long enough to resolve the lowest band: about 4 periods of its edge either side, and never coarser than
	// that for 125 Hz, so splitting the same bands at different edges gives the same filters
	const int M = std::max(256, int(std::ceil(4.0 * rate / std::min(edges.front(), 125.0))));
	std::vector<std::vector<double>> lp;
	for (double e : edges) lp.push_back(lowpass(e, rate, M));
	Response out;
	out.band_edges = edges;
	for (std::size_t b = 0; b < B; ++b) {
		std::vector<double> fb(std::size_t(2 * M + 1), 0.0);
		if (b == B - 1) fb[std::size_t(M)] = 1.0;
		if (b < B - 1) for (std::size_t i = 0; i < fb.size(); ++i) fb[i] += lp[b][i];
		if (b > 0) for (std::size_t i = 0; i < fb.size(); ++i) fb[i] -= lp[b - 1][i];
		const Response r = band_response(room_of(b), pose, emit_of(b), caps, rate, length, tail_from, max_order, seed, air,
		                                 field);  // the same tail noise in every band
		if (b == 0) { out.channels.assign(r.channels.size(), std::vector<float>(r.channels[0].size(), 0.0f)); out.images = r.images; out.t60 = r.t60; }
		out.band_t60.push_back(r.t60);
		for (std::size_t k = 0; k < r.channels.size(); ++k) {
			std::vector<double> x(r.channels[k].begin(), r.channels[k].end());
			const auto y = fourier::convolve(x, fb);
			for (std::size_t i = 0; i < out.channels[k].size(); ++i) out.channels[k][i] += float(y[i + std::size_t(M)]);
		}
	}
	return out;
}

// Geometric centre of band b of `edges`: half the first edge below it, twice the last above it
double centre_of(const std::vector<double>& edges, std::size_t b) {
	if (edges.empty()) return 1000.0;
	if (b == 0) return 0.5 * edges.front();
	if (b >= edges.size()) return 2.0 * edges.back();
	return std::sqrt(edges[b - 1] * edges[b]);
}
}

Response impulse_response(const Shoebox& room, const Pose& pose, const Directivity& dir, const std::vector<Capsule>& caps,
                          double rate, double length, double tail_from, int max_order, unsigned seed, const Air& air) {
	check_inputs(room, pose.position, caps, rate, length, tail_from, max_order);
	Response r = banded(dir.edges, [&](std::size_t) { return room; },
	                    [&](std::size_t b) { return std::function<double(const Point&)>([&dir, b, fc = dir.centre(b)](const Point& d) { return dir.gain(b, fc, d); }); },
	                    pose, caps, rate, length, tail_from, max_order, seed, air);
	r.band_edges.clear();  // one room in every band: the bands are the directivity's, not the room's
	r.band_t60.clear();
	return r;
}

Response impulse_response(const Shoebox& room, const Absorption& walls, const Pose& pose, const Directivity& dir,
                          const std::vector<Capsule>& caps, double rate, double length, double tail_from, int max_order,
                          unsigned seed, const Air& air) {
	check(walls);
	check_inputs(room, pose.position, caps, rate, length, tail_from, max_order);
	std::vector<double> edges = walls.edges;
	edges.insert(edges.end(), dir.edges.begin(), dir.edges.end());
	std::sort(edges.begin(), edges.end());
	edges.erase(std::unique(edges.begin(), edges.end(), [](double a, double b) { return std::abs(a - b) <= 1e-9 * b; }), edges.end());
	auto band_in = [](const std::vector<double>& e, double f) { return std::size_t(std::upper_bound(e.begin(), e.end(), f) - e.begin()); };
	Response r = banded(edges, [&](std::size_t b) { return with(room, walls.bands[walls.band_of(centre_of(edges, b))]); },
	                    [&](std::size_t b) {
		                    const double fc = centre_of(edges, b);
		                    const std::size_t db = band_in(dir.edges, fc);
		                    return std::function<double(const Point&)>([&dir, db, fc](const Point& d) { return dir.gain(db, fc, d); });
	                    },
	                    pose, caps, rate, length, tail_from, max_order, seed, air);
	if (!edges.empty()) r.t60 = r.band_t60[band_in(edges, 707.0)];
	return r;
}

// ---- Directivity ------------------------------------------------------------------------------------

double Directivity::centre(std::size_t b) const {
	if (edges.empty()) return 1000.0;
	if (b == 0) return 0.5 * edges.front();
	if (b >= edges.size()) return 2.0 * edges.back();
	return std::sqrt(edges[b - 1] * edges[b]);
}

Directivity Directivity::omni() { return { {}, [](std::size_t, double, const Point&) { return 1.0; } }; }

Directivity Directivity::normalized() const {
	// Normalized at the frequency actually asked for (a merged band may ask at another centre than the
	// pattern's own). The scale, the mean square over the sphere on a Fibonacci lattice of 4000 directions,
	// is worked out once per (band, frequency) and kept; the lock lets threads share one pattern.
	struct Cache { std::mutex m; std::map<std::pair<std::size_t, double>, double> scale; };
	auto g0 = gain;
	auto cache = std::make_shared<Cache>();
	return { edges, [g0, cache](std::size_t b, double fc, const Point& d) {
		std::unique_lock<std::mutex> lock(cache->m);
		double& scale = cache->scale[{ b, fc }];
		if (scale == 0.0) {
			const int n = 4000;
			double s = 0.0;
			for (int i = 0; i < n; ++i) {
				const double z = 1.0 - (2.0 * i + 1.0) / n, r = std::sqrt(1.0 - z * z), ph = i * PI * (3.0 - std::sqrt(5.0));
				const double g = g0(b, fc, { r * std::cos(ph), r * std::sin(ph), z });
				s += g * g;
			}
			scale = s > 0.0 ? 1.0 / std::sqrt(s / n) : 1.0;
		}
		const double k = scale;
		lock.unlock();
		return k * g0(b, fc, d);
	} };
}

Directivity piston(double a, const Air& air, double ka_max) {
	const double c = air.get_c();
	return { { 500.0, 2000.0, 8000.0 }, [a, c, ka_max](std::size_t, double fc, const Point& d) {
		const double ka = std::min(ka_max, 2.0 * PI * fc / c * a);
		const double cost = std::clamp(d.x, -1.0, 1.0), theta = std::acos(cost);
		const double rear = 1.0 / std::sqrt(1.0 + ka * ka);
		const double w = 1.0 - (1.0 - rear) * std::max(0.0, -cost);
		return acoustics::piston_directivity(ka, theta) * w;  // signed: side lobes alternate in polarity
	} };
}

Directivity dipole() {
	return { { 500.0, 2000.0, 8000.0 }, [](std::size_t, double, const Point& d) { return d.z; } };
}

} // namespace audphys::room
