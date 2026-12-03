#pragma once
// ---- Example instruments, designed with audPhysLib ---------------------------------------------------
//
// Each instrument is a recipe: which library parts, how they are joined, how they are played and how
// the sound is picked up. render() plays one note; modes() lists the note's vibration modes for the
// spectrum display. Everything here is application code (layer 4): the physics is in the library.

#include <string>
#include "audphys/room.hpp"
#include <vector>

namespace daw {

constexpr double RATE = 48000.0;
constexpr int MAX_PARAMS = 4;

struct Param { const char* name; const char* unit; double lo, hi, def; };

struct InstrumentInfo {
	const char* id;
	const char* name;
	const char* family;
	int lowest, highest;          // MIDI notes
	bool sustained;               // keeps sounding while held (bowed, blown)
	double tail;                  // seconds of sound after release (or after the strike)
	std::vector<Param> params;
	const char* about;            // one paragraph: how it is built
};

const std::vector<InstrumentInfo>& catalogue();
std::string catalogue_json();

struct Stereo { std::vector<float> left, right; };

// note: MIDI number; velocity 0..1; hold: seconds the key is down; params: one value per Param
// (in its own units). Returns about hold + tail seconds of sound, at RATE.
Stereo render(int instrument, int note, double velocity, double hold, const double* params);

// How the instrument sends its sound into the room: a power-normalized pattern in its own frame
// (x forward, the way the player faces it; z up), tilted up by `pitch`.
struct Radiation { audphys::room::Directivity pattern; double pitch; const char* summary; };
const Radiation& radiation(int instrument);

struct Mode { double hz, t60, level_db; int part; };  // part: 0 = the element played, 1 = body / resonator
std::vector<Mode> modes(int instrument, int note, const double* params);

} // namespace daw
