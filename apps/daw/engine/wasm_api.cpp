// The C interface the browser calls (WebAssembly). One note at a time: render, then read the buffers.
#include "instruments.hpp"
#include "studio.hpp"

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

// Room impulse response (see studio.hpp). The walls first go into daw_walls(): 6 surfaces x 6 octaves,
// surface by surface. Returns frames; data at daw_room_left / daw_room_right; the room's mid-frequency
// T60 at daw_room_t60.
namespace { daw::RoomResponse room; std::vector<double> pattern_data; double walls[daw::SURFACES * daw::OCTAVES]; }
EXPORT(daw_walls) double* daw_walls() { return walls; }
EXPORT(daw_room) int daw_room(double lx, double ly, double lz, double sx, double sy, double sz, double mx, double my,
                              double mz, double facing, int kind, unsigned seed, int instrument, double yaw) {
	daw::RoomRequest q{ lx, ly, lz, {}, sx, sy, sz, mx, my, mz, facing, kind, seed, instrument, yaw };
	for (int s = 0; s < daw::SURFACES; ++s)
		for (int o = 0; o < daw::OCTAVES; ++o) q.walls[std::size_t(s)][std::size_t(o)] = walls[s * daw::OCTAVES + o];
	if (instrument < 0 || std::size_t(instrument) >= daw::catalogue().size()) return 0;
	room = daw::room_response(q);
	return int(room.left.size());
}
EXPORT(daw_room_left) float* daw_room_left() { return room.left.data(); }
EXPORT(daw_room_right) float* daw_room_right() { return room.right.data(); }
EXPORT(daw_room_t60) double daw_room_t60() { return room.t60; }

// The instrument's pattern in the floor plan for one band (see studio.hpp)
EXPORT(daw_pattern) double* daw_pattern(int instrument, int band, double elevation, int n) {
	pattern_data = daw::radiation_pattern(instrument, band, elevation, n);
	return pattern_data.data();
}
EXPORT(daw_radiation) const char* daw_radiation(int instrument) { return daw::radiation(instrument).summary; }

// Exceptions cannot unwind in this build: a throw stops the call (a WebAssembly trap)
extern "C" void* __cxa_allocate_exception(std::size_t n) noexcept { return std::malloc(n); }
extern "C" [[noreturn]] void __cxa_throw(void*, void*, void (*)(void*)) { __builtin_trap(); }
extern "C" [[noreturn]] void __cxa_rethrow() { __builtin_trap(); }
extern "C" void* __cxa_begin_catch(void* e) noexcept { return e; }
extern "C" void __cxa_end_catch() {}
