#pragma once
// ---- Example instruments, designed with audPhysLib ---------------------------------------------------
//
// Each instrument is a recipe: which library parts, how they are joined, how they are played and how
// the sound is picked up. render() plays one note. Each instrument has playing controls (where and how
// it is struck, bowed or blown) and construction controls (materials and sizes); a change of
// construction is retuned, as an instrument maker would, so every note still sounds at its pitch.
// Everything here is application code (layer 4): the physics is in the library.

#include <string>
#include "audphys/room.hpp"
#include <vector>

namespace daw {

constexpr double RATE = 48000.0;
constexpr int MAX_PARAMS = 12;

// A control. Playing controls come first, then construction (build = true). A choice has its options
// separated by '|' and takes the values 0, 1, 2, ...
struct Param { const char* name; const char* unit; double lo, hi, def; bool build = false; const char* choices = nullptr; };

struct InstrumentInfo {
	const char* id;
	const char* name;
	const char* family;
	int lowest, highest;          // MIDI notes
	bool sustained;               // keeps sounding while held (bowed, blown)
	double tail;                  // seconds of sound after release (or after the strike)
	bool expressive;              // follows pitch and dynamics lines during a note (bowed, blown)
	std::vector<Param> params;
	const char* about;            // one paragraph: how it is built
	bool pitched = true;          // false: the keys choose a size, not a pitch
	const char* uses = "";       // the audPhysLib parts it runs on, one per line: header|name|what it does here
};

const std::vector<InstrumentInfo>& catalogue();
std::string catalogue_json();

struct Stereo { std::vector<float> left, right; };

// A player's continuous control during one note, as lines drawn over it: pitch in cents from the note,
// and dynamics 0..1 (in place of the key velocity: bow speed and force, or breath). Each is a list of
// (seconds from the note's start, value) points joined by straight lines and held flat past both
// ends; an empty list leaves the note's own pitch or velocity. Only expressive instruments follow them.
struct Expression {
	std::vector<std::pair<double, double>> pitch, dynamics;
	double pitch_at(double t) const;
	double dynamics_at(double t, double velocity) const;
};

// note: MIDI number; velocity 0..1; hold: seconds the key is down; params: one value per Param
// (in its own units). Returns about hold + tail seconds of sound, at RATE.
Stereo render(int instrument, int note, double velocity, double hold, const double* params, const Expression* expression = nullptr);

// How the instrument sends its sound into the room: a power-normalized pattern in its own frame
// (x forward, the way the player faces it; z up), tilted up by `pitch`.
struct Radiation { audphys::room::Directivity pattern; double pitch; const char* summary; };
const Radiation& radiation(int instrument);

} // namespace daw
