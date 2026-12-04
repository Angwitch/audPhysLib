#include "studio.hpp"

#include "audphys/room.hpp"

#include <cmath>
#include <numbers>

namespace daw {

RoomResponse room_response(const RoomRequest& q) {
	using namespace audphys;
	const room::Shoebox box = room::uniform(q.lx, q.ly, q.lz, q.alpha);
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
	const double t60 = room::eyring_t60(box);
	const double length = std::fmin(4.0, std::fmax(0.3, 1.1 * t60 + 0.1));
	const auto& rad = radiation(q.instrument);
	auto r = room::impulse_response(box, room::Pose{ { q.sx, q.sy, q.sz }, q.yaw, rad.pitch }, rad.pattern, caps, RATE, length, 0.1, 60, q.seed);
	return { std::move(r.channels[0]), std::move(r.channels[1]), t60 };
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
