#pragma once
// Designs computed once, natively, by generate_tables.cpp (the root searches and finite-element solves
// that would be slow in a browser), stored as plain numbers in tables.cpp.

namespace daw::tables {

// Marimba: rosewood bars with a parabolic arch under the middle half; length and arch depth chosen so
// that f1 = the note and f2 = 4 f1 (when an arch can do it; otherwise depth 0 and f1 alone)
struct MarimbaBar { int note; double length, depth, width, thickness; };
extern const MarimbaBar marimba[];
extern const int marimba_count;

// Timpani: tension chosen so that the air-loaded (1,1) mode, the drum's pitch, is the note. Microphones
// at (+-0.4, 0, 1.2) m above the head's centre.
struct TimpaniNote { int note; double radius, tension; int first, count; };
struct TimpaniMode { int m; double j, omega, decay, mass; double mic[2][2]; };  // pressure (Re, Im) at the two microphones per unit velocity (cos partner)
extern const TimpaniNote timpani[];
extern const int timpani_count;
extern const TimpaniMode timpani_modes[];

// Guitar body: the braced spruce top (finite elements), its modes seen at the six saddle points and
// the sound field of each mode at two microphones (pressure and its gradient, complex, per unit modal
// velocity). Static compliance between the saddle points closes the residual flexibility.
constexpr int GUITAR_SADDLES = 6;
struct BodyMode {
	double omega, decay, mass;
	double phi[GUITAR_SADDLES];
	double field[2][8];  // per microphone: Re p, Im p, Re dp/dx, Im dp/dx, Re dp/dy, Im, Re dp/dz, Im
};
extern const BodyMode guitar_body[];
extern const int guitar_body_count;
extern const double guitar_saddle_x[GUITAR_SADDLES], guitar_saddle_y;
extern const double guitar_compliance[GUITAR_SADDLES * GUITAR_SADDLES];
extern const double guitar_mic[2][3];
extern const double guitar_centre[3];

} // namespace daw::tables
