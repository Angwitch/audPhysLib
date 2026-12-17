#include "studio.hpp"

#include "audphys/room.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace daw {

Walls flat_walls(double alpha) {
	Walls w;
	for (auto& s : w) s.fill(alpha);
	return w;
}

namespace {
// The walls in bands between the octave centres: edges at 250, 500, 1000, 2000, 4000 and 8000 Hz. The
// band below 250 Hz takes the 125 Hz octave; each band between two octaves the mean of the two; the
// bands above 4 kHz the 4 kHz octave.
audphys::room::Absorption absorption_of(const Walls& w) {
	audphys::room::Absorption a{ { 250, 500, 1000, 2000, 4000, 8000 }, std::vector<std::array<double, 6>>(7) };
	auto ok = [](double v) { return std::isfinite(v) ? std::clamp(v, 0.0, 0.99) : 0.1; };  // never throw inside WebAssembly
	for (std::size_t s = 0; s < std::size_t(SURFACES); ++s) {
		const auto& o = w[s];  // 125, 250, 500, 1000, 2000, 4000 Hz
		a.bands[0][s] = ok(o[0]);
		for (std::size_t b = 1; b <= 4; ++b) a.bands[b][s] = ok(0.5 * (o[b] + o[b + 1]));  // between o[b] and o[b + 1]
		a.bands[5][s] = ok(o[5]);
		a.bands[6][s] = ok(o[5]);
	}
	return a;
}
}

RoomResponse room_response(const RoomRequest& q) {
	using namespace audphys;
	const room::Shoebox box{ q.lx, q.ly, q.lz, {} };
	const room::Absorption walls = absorption_of(q.walls);
	const double fx = std::cos(q.facing), fy = std::sin(q.facing);
	const double lx_ = fy, ly_ = -fx;  // the microphone's left, in a y-down floor plan
	std::vector<room::Capsule> caps;
	if (q.kind == 1) {
		caps.push_back({ { q.mx + 0.2 * lx_, q.my + 0.2 * ly_, q.mz }, { fx, fy, 0 }, 0.0 });
		caps.push_back({ { q.mx - 0.2 * lx_, q.my - 0.2 * ly_, q.mz }, { fx, fy, 0 }, 0.0 });
	} else {
		const double a = q.kind == 2 ? 1.0 : 0.5;
		caps.push_back({ { q.mx, q.my, q.mz }, { fx + lx_, fy + ly_, 0 }, a });
		caps.push_back({ { q.mx, q.my, q.mz }, { fx - lx_, fy - ly_, 0 }, a });
	}
	// long enough for the longest-ringing band to die away by 60 dB (and 10% more), at most 6 s
	const auto t60s = room::eyring_t60(box, walls);
	const double longest = *std::max_element(t60s.begin(), t60s.end());
	const double length = std::fmin(6.0, std::fmax(0.3, 1.1 * longest + 0.1));
	const auto& rad = radiation(q.instrument);
	// the tail's level comes from the reflections after the direct sound: start it at 0.1 s, or 30 ms after
	// the farthest capsule hears the source in a large room
	double far = 0.0;
	for (const auto& cp : caps) far = std::fmax(far, std::hypot(cp.position.x - q.sx, cp.position.y - q.sy, cp.position.z - q.sz));
	const double tail_from = std::fmax(0.1, far / Air{}.get_c() + 0.03);
	auto r = room::impulse_response(box, walls, room::Pose{ { q.sx, q.sy, q.sz }, q.yaw, rad.pitch }, rad.pattern, caps, RATE, length, tail_from, 60, q.seed);
	return { std::move(r.channels[0]), std::move(r.channels[1]), r.t60 };
}

std::vector<double> radiation_pattern(int instrument, int band, double elevation, int n) {
	const auto& rad = radiation(instrument);
	const double cp = std::cos(rad.pitch), sp = std::sin(rad.pitch);
	std::vector<double> out(std::size_t(n), 0.0);
	for (int i = 0; i < n; ++i) {
		const double az = 2.0 * std::numbers::pi * i / n, ce = std::cos(elevation);
		const double wx = ce * std::cos(az), wy = ce * std::sin(az), wz = std::sin(elevation);  // world, yaw = 0
		// into the source frame tilted up by pitch: forward (cp, 0, sp), left (0, 1, 0), up (-sp, 0, cp)
		const audphys::Point d{ wx * cp + wz * sp, wy, -wx * sp + wz * cp };
		out[std::size_t(i)] = rad.pattern.gain(std::size_t(band), rad.pattern.centre(std::size_t(band)), d);
	}
	return out;
}

} // namespace daw
