// The C interface the browser calls (WebAssembly). One note at a time: render, then read the buffers.
#include "instruments.hpp"
#include "audphys/room.hpp"

#include <cmath>

#include <algorithm>
#include <cstdlib>
#include <string>
#include <vector>

#define EXPORT(name) extern "C" __attribute__((export_name(#name)))

namespace {
std::string catalogue_text;
daw::Stereo last;
double params[daw::MAX_PARAMS];
}

EXPORT(daw_catalogue) const char* daw_catalogue() {
	catalogue_text = daw::catalogue_json();
	return catalogue_text.c_str();
}

// The instrument's controls for the next render: write MAX_PARAMS values here (catalogue order)
EXPORT(daw_params) double* daw_params() { return params; }

// The note's pitch and dynamics lines for the next render: [n, t0, v0, ..., m, t0, v0, ...] (n pitch
// points in cents, then m dynamics points 0..1; times in seconds from the note's start)
constexpr int CURVE_POINTS = 256;
namespace { double curve[2 + 4 * CURVE_POINTS]; }
EXPORT(daw_curve) double* daw_curve() { return curve; }

// Returns the number of frames; the samples are at daw_left() and daw_right()
EXPORT(daw_render) int daw_render(int instrument, int note, double velocity, double hold) {
	daw::Expression e;
	int k = 0;
	const int np = std::min(CURVE_POINTS, int(curve[k++]));
	for (int i = 0; i < np; ++i, k += 2) e.pitch.push_back({ curve[k], curve[k + 1] });
	const int nd = std::min(CURVE_POINTS, int(curve[k++]));
	for (int i = 0; i < nd; ++i, k += 2) e.dynamics.push_back({ curve[k], curve[k + 1] });
	curve[0] = 0.0;  // used once
	curve[1] = 0.0;
	last = daw::render(instrument, note, velocity, hold, params, &e);
	return int(last.left.size());
}
EXPORT(daw_left) float* daw_left() { return last.left.data(); }
EXPORT(daw_right) float* daw_right() { return last.right.data(); }
EXPORT(daw_rate) double daw_rate() { return daw::RATE; }

// Room impulse response from a source to a stereo microphone (floor-plan coordinates x across, y deep,
// z up; `facing` is the microphone's direction in the floor plane [rad]). kind: 0 XY cardioids at +-45
// degrees, 1 spaced omni pair 40 cm apart, 2 Blumlein figure-of-8s. Returns frames; data at
// daw_room_left / daw_room_right. Also stores the room's T60 (daw_room_t60).
namespace { std::vector<float> room_l, room_r; double room_t60 = 0.0; }
EXPORT(daw_room) int daw_room(double lx, double ly, double lz, double alpha, double sx, double sy, double sz, double mx, double my,
                              double mz, double facing, int kind, unsigned seed, int instrument, double yaw) {
	using namespace audphys;
	const room::Shoebox box = room::uniform(lx, ly, lz, alpha);
	const double fx = std::cos(facing), fy = std::sin(facing);
	const double lx_ = fy, ly_ = -fx;  // the microphone's left, in a y-down floor plan
	std::vector<room::Capsule> caps;
	if (kind == 1) {
		caps.push_back({ { mx + 0.2 * lx_, my + 0.2 * ly_, mz }, { fx, fy, 0 }, 0.0 });
		caps.push_back({ { mx - 0.2 * lx_, my - 0.2 * ly_, mz }, { fx, fy, 0 }, 0.0 });
	} else {
		const double a = kind == 2 ? 1.0 : 0.5;
		caps.push_back({ { mx, my, mz }, { fx + lx_, fy + ly_, 0 }, a });
		caps.push_back({ { mx, my, mz }, { fx - lx_, fy - ly_, 0 }, a });
	}
	const double t60 = room::eyring_t60(box);
	const double length = std::fmin(4.0, std::fmax(0.3, 1.1 * t60 + 0.1));
	const auto& rad = daw::radiation(instrument);
	const auto r = room::impulse_response(box, room::Pose{ { sx, sy, sz }, yaw, rad.pitch }, rad.pattern, caps, daw::RATE, length, 0.1, 60, seed);
	room_l = r.channels[0];
	room_r = r.channels[1];
	room_t60 = t60;
	return int(room_l.size());
}
EXPORT(daw_room_left) float* daw_room_left() { return room_l.data(); }
EXPORT(daw_room_right) float* daw_room_right() { return room_r.data(); }
EXPORT(daw_room_t60) double daw_room_t60() { return room_t60; }

// The instrument's pattern as seen around it in the floor plan: gains (power-normalized, 1 = omni) at n
// directions of azimuth, measured from the way it faces, at the given elevation [rad], for one band
namespace { std::vector<double> pattern_data; }
EXPORT(daw_pattern) double* daw_pattern(int instrument, int band, double elevation, int n) {
	const auto& rad = daw::radiation(instrument);
	const double cp = std::cos(rad.pitch), sp = std::sin(rad.pitch);
	pattern_data.assign(std::size_t(n), 0.0);
	for (int i = 0; i < n; ++i) {
		const double az = 2.0 * 3.141592653589793 * i / n, ce = std::cos(elevation);
		const double wx = ce * std::cos(az), wy = ce * std::sin(az), wz = std::sin(elevation);  // world, yaw = 0
		// into the source frame tilted up by pitch: forward (cp, 0, sp), left (0, 1, 0), up (-sp, 0, cp)
		const audphys::Point d{ wx * cp + wz * sp, wy, -wx * sp + wz * cp };
		pattern_data[std::size_t(i)] = rad.pattern.gain(std::size_t(band), rad.pattern.centre(std::size_t(band)), d);
	}
	return pattern_data.data();
}
EXPORT(daw_radiation) const char* daw_radiation(int instrument) { return daw::radiation(instrument).summary; }

// Exceptions cannot unwind in this build: a throw stops the call (a WebAssembly trap)
extern "C" void* __cxa_allocate_exception(std::size_t n) noexcept { return std::malloc(n); }
extern "C" [[noreturn]] void __cxa_throw(void*, void*, void (*)(void*)) { __builtin_trap(); }
extern "C" [[noreturn]] void __cxa_rethrow() { __builtin_trap(); }
extern "C" void* __cxa_begin_catch(void* e) noexcept { return e; }
extern "C" void __cxa_end_catch() {}
