#pragma once
// ---- Working on finished sound: pitch, filters, fades ---------------------------------------------
//
// Everything else in the library makes sound; this measures and tidies it. Frequencies are in rad/s, as everywhere.

#include <cstddef>
#include <vector>

namespace audphys::signal {

// Equal temperament: the frequency of MIDI note n (69 = A4), twelve equal steps to the octave [rad/s]
double note_omega(double n, double a4 = 2764.601535159018);  // 2 pi 440
// The interval from one frequency to another in cents, 1200 to the octave
double cents(double from, double to);

// Pitch by spectrum: the strongest peak within `tolerance` of `near`, in the `count` samples after `from` (Hann window,
// 8x zero padding, parabolic interpolation). [rad/s]
double peak_omega(const std::vector<float>& y, double sample_rate, double near, std::size_t from, std::size_t count, double tolerance = 0.03);
// Pitch by counting: the mean rate at which y rises through its mean between two samples, for a steady tone with
// one rise per period. 0 if it does not repeat. [rad/s]
double crossing_omega(const std::vector<float>& y, double sample_rate, std::size_t from, std::size_t to);

// Fourth-order high-pass, two equal Butterworth sections (6 dB down at w): takes away motion too slow to be sound
void highpass(std::vector<float>& y, double sample_rate, double w);
// From sample `from` on, y dies away with time constant tau [s]: a damper falling on a string
void fade(std::vector<float>& y, double sample_rate, std::size_t from, double tau);

} // namespace audphys::signal
