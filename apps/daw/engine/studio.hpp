#pragma once
// ---- What the studio asks the engine for, besides notes ----------------------------------------------
// Shared by the browser engine (wasm_api.cpp) and the desktop program (../desktop/main.cpp).

#include "instruments.hpp"

#include <array>
#include <vector>

namespace daw {

// Room impulse response from a source to a stereo microphone. Floor-plan coordinates: x across, y deep,
// z up [m]; `facing` is the microphone's direction in the floor plane [rad]; kind 0 = XY cardioids at
// +-45 degrees, 1 = spaced omni pair 40 cm apart, 2 = Blumlein figure-of-8s. The source is the given
// instrument, turned to `yaw` [rad], radiating its own pattern (radiation()).
//
// The walls: for each surface, the fraction of sound energy it absorbs at the octaves 125, 250, 500,
// 1000, 2000 and 4000 Hz (the way absorption coefficients are published). Surfaces in the library's
// order: x = 0 and x = lx (left, right on the plan), y = 0 and y = ly (top, bottom), floor, ceiling.
constexpr int SURFACES = 6, OCTAVES = 6;
using Walls = std::array<std::array<double, OCTAVES>, SURFACES>;
Walls flat_walls(double alpha);  // every surface absorbing the same at every frequency

struct RoomRequest {
	double lx, ly, lz;         // room size [m]
	Walls walls;
	double sx, sy, sz;         // source
	double mx, my, mz, facing; // microphone
	int kind;
	unsigned seed;
	int instrument;
	double yaw;
};
// t60: the reverberation time at mid frequencies (the band holding 707 Hz) [s]
struct RoomResponse { std::vector<float> left, right; double t60 = 0.0; };
RoomResponse room_response(const RoomRequest& r);

// The instrument's pattern as seen around it in the floor plan: gains (power-normalized, 1 = omni) at n
// directions of azimuth, measured from the way it faces, at the given elevation [rad], for one band
std::vector<double> radiation_pattern(int instrument, int band, double elevation, int n);

} // namespace daw
