#pragma once
// ---- Room acoustics: a rectangular room (Kinsler ch. 12) ---------------------------------------------
//
// Sound from a source reaches a listener directly and by bouncing off the walls. In a rectangular
// ("shoebox") room every bounce path is the straight line from a mirror image of the source, so the
// impulse response is a sum of delayed, weakened copies (Allen & Berkley's image-source method, 1979):
//     image at (+-x_s + 2 n_x L_x, +-y_s + 2 n_y L_y, +-z_s + 2 n_z L_z),
//     arriving after R / c, with amplitude  (product of the walls' reflection factors) / R
// A wall that absorbs a fraction alpha of the energy reflects pressure by beta = sqrt(1 - alpha).
// Amplitudes are relative to the direct sound at 1 m: a source 4 m away arrives at 1/4. All images carry
// the same sign, so their sum has a slowly drifting offset no real room has: like Allen & Berkley, the
// response is high-passed (20 Hz, zero phase).
//
// Late in the response the images become so dense that they are a diffuse field. In real rooms the walls
// also scatter, which the mirror images lack: alone they decay too slowly (grazing paths that meet few
// walls survive longest). After `tail_from` seconds the response therefore continues as noise decaying at
// the rate of Eyring's diffuse-field reverberation time,
//     T60 = 0.161 V / (-S ln(1 - mean alpha))      (Sabine's 0.161 V / (S alpha) for small alpha)
// with its power matched to the image response just before the join.
//
// Each microphone capsule has a position, an axis and a first-order pattern
//     gain(theta) = (1 - a) + a cos(theta)    a = 0 omni, 0.5 cardioid, 1 figure-of-8
// where theta is the angle between the capsule's axis and the direction the sound comes from.
// Not modelled: frequency-dependent absorption, air absorption, scattering, the source's own directivity.

#include <array>
#include <cstddef>
#include <functional>
#include <vector>
#include "air.hpp"
#include "modal.hpp"

namespace audphys::room {

struct Shoebox {
	double lx, ly, lz;                  // [m], the room spans [0, lx] x [0, ly] x [0, lz]
	std::array<double, 6> absorption;   // energy absorbed per bounce: walls x = 0, x = lx, y = 0, y = ly, floor, ceiling
	double volume() const { return lx * ly * lz; }
	double surface() const { return 2 * (lx * ly + lx * lz + ly * lz); }
	double mean_absorption() const;     // area-weighted
};

Shoebox uniform(double lx, double ly, double lz, double alpha);

double sabine_t60(const Shoebox& room, const Air& air = {});
double eyring_t60(const Shoebox& room, const Air& air = {});

struct Capsule {
	Point position;
	Point axis;             // need not be unit length
	double pattern = 0.0;   // a, see above
};

// ---- Source directivity --------------------------------------------------------------------------
//
// How strongly a source sends sound in each direction, per frequency band. Directions are given in the
// source's own frame: x forward (the way it faces), y to its left, z up. A reflection in a wall mirrors
// the source, so each image source also carries the mirrored orientation.
struct Directivity {
	std::vector<double> edges;  // band edges [Hz], ascending; there are edges.size() + 1 bands
	std::function<double(std::size_t band, double f_centre, const Point& dir)> gain;
	std::size_t bands() const { return edges.size() + 1; }
	double centre(std::size_t band) const;  // geometric centre; half the first edge, twice the last
	// Each band scaled so the mean of gain^2 over all directions is 1: the same sound power whatever
	// the pattern, so a directional source is louder ahead and quieter elsewhere, and the reverberant
	// field it excites is unchanged (Kinsler's directivity factor Q is then the on-axis gain squared).
	Directivity normalized() const;
	static Directivity omni();
};
// Standard patterns (bands 0-500, 500-2000, 2000-8000 Hz and above):
// A vibrating disc of the given radius facing forward: the baffled piston's 2 J1(ka sin t)/(ka sin t)
// ahead; behind, the sound bends round a body that is not an infinite baffle, weakened toward the rear
// by 1/sqrt(1 + (ka)^2) (omni when small against the wavelength, one-sided when large).
// ka_max: a plate (soundboard, top) moves as one piece only up to its first few modes; higher up it
// breaks into zones of about a bending wavelength that radiate side by side, so its beam stops
// narrowing. ka is capped there (about 3 for wooden plates); the default leaves a rigid piston.
Directivity piston(double radius, const Air& air = {}, double ka_max = 1e9);
// A bar or plate vibrating along the source's z axis, small against the wavelength: a dipole |cos|.
Directivity dipole();

struct Pose {
	Point position;
	double yaw = 0.0;    // facing direction in the floor plane, from +x toward +y [rad]
	double pitch = 0.0;  // tilt of the facing direction above the floor [rad]
};

struct Response {
	std::vector<std::vector<float>> channels;  // one per capsule, at the given sample rate
	std::size_t images = 0;                    // image sources used
	double t60 = 0.0;                          // the tail's reverberation time [s]
};

// Impulse response from `source` to each capsule, `length` seconds long. Image sources whose sound
// arrives before tail_from (and at most max_order bounces away per axis) are summed exactly, each placed
// with a windowed-sinc fractional delay; the rest is the statistical tail. seed: tail noise (decorrelated
// between capsules).
Response impulse_response(const Shoebox& room, const Point& source, const std::vector<Capsule>& capsules, double rate,
                          double length, double tail_from = 0.25, int max_order = 60, unsigned seed = 1, const Air& air = {});

// The same for a directional source. Each band's images (and tail) are built with that band's gains,
// then the bands are joined with complementary linear-phase filters (they sum to exactly the original
// when every band has the same gains).
Response impulse_response(const Shoebox& room, const Pose& source, const Directivity& directivity,
                          const std::vector<Capsule>& capsules, double rate, double length, double tail_from = 0.25,
                          int max_order = 60, unsigned seed = 1, const Air& air = {});

} // namespace audphys::room
