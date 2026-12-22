#pragma once
// ---- Strings (Kinsler ch. 2) -------------------------------------------------------------------
//
// A flexible string of length L, linear density mu and tension T carries transverse waves at
// c = sqrt(T / mu). As a part it is a ModalModel (modal.hpp): its modes, their losses and shapes.
//
// Each end is Fixed or Free:
//   Fixed  held still (or nearly: a Support adds a small pitch shift and a loss, below)
//   Free   no sideways force at the end -- the end is meant to be joined to another part (a bridge,
//          a soundboard) with Instrument::connect, which then supplies the real boundary.
// Mode shapes, x measured from the left end:
//   fixed-fixed  sin(n pi x / L)            k_n L = n pi
//   fixed-free   sin((n - 1/2) pi x / L)    k_n L = (n - 1/2) pi
//   free-fixed   cos((n - 1/2) pi x / L)
//   free-free    cos(n pi x / L), n >= 1    (the n = 0 sideways drift of the whole string is left out)
// Every one has modal mass mu L / 2.

#include <cmath>
#include <complex>
#include <cstddef>
#include <functional>
#include <numbers>
#include <stdexcept>
#include "air.hpp"
#include "modal.hpp"

namespace audphys::strings {

// ---- Shared types -----------------------------------------------------------

// One end of a string, modelled as a mass-spring-damper the string pulls on.
// Mechanical impedance  Z(w) = R + j(w m - K/w)   [N s/m]
// Admittance            Y(w) = 1/Z                [m/(N s)]
// Support::rigid() = perfectly fixed end (Y = 0).
// This is a one-way perturbation (the support takes energy but never drives the string back). For a
// support that vibrates in its own right, give the string a Free end and connect it to that part.
class Support {
public:
	static Support rigid() { return Support(); }
	Support(double m_, double K_, double R_) : m(m_), K(K_), R(R_), fixed(false) {
		if (!(m >= 0.0) || !(K >= 0.0) || !(R >= 0.0)) throw std::invalid_argument("Support: need m, K, R >= 0");
	}
	bool is_rigid() const { return fixed; }
	std::complex<double> admittance(double w) const {
		if (fixed) return { 0.0, 0.0 };
		return 1.0 / std::complex<double>(R, w * m - K / w);
	}
private:
	double m = 0.0;  // moving mass of the support [kg]
	double K = 0.0;  // stiffness [N/m]
	double R = 0.0;  // mechanical resistance [N s/m]
	bool fixed = true;
	Support() = default;  // private: use Support::rigid()
};

class String {
public:
	String(double L_, double mu_, double T_, double r_, std::complex<double> E_,
	       Support left_ = Support::rigid(), Support right_ = Support::rigid())
		: L(L_), mu(mu_), T(T_), r(r_), E(E_), left(left_), right(right_) {
		if (!(L > 0.0) || !(mu > 0.0) || !(T > 0.0) || !(r > 0.0))
			throw std::invalid_argument("String: need L, mu, T, r > 0");
		if (!(E.real() > 0) || !(E.imag() >= 0)) 
			throw std::invalid_argument("String: need real(E) > 0 and Im(E) >= 0");
	}
	double get_length() const { return L; }
	double get_mu() const { return mu; }
	double get_rho() const { return mu / (std::numbers::pi * r * r); }
	double get_tension() const { return T; }
	double get_radius() const { return r; }
	double wavespeed() const { return std::sqrt(T / mu); }
	double impedance() const { return std::sqrt(T * mu); }                          // Z0 [N s/m]
	double fundamental() const { return std::numbers::pi * wavespeed() / L; }       // rigid-end w1 [rad/s]
	std::complex<double> get_young_mod() const { return E; }
	const Support& get_left() const { return left; }
	const Support& get_right() const { return right; }
	// Mirrors any position back onto [0, L] (reflection at both ends).
	double check_length(double x) const {
		x = std::fmod(std::abs(x), 2.0 * L);
		return x > L ? 2.0 * L - x : x;
	}
private:
	double L;                // length [m]
	double mu;               // linear density [kg/m]
	double T;                // tension [N]
	double r;                // radius [m]
	std::complex<double> E;  // Young's modulus, imaginary part = internal loss [N/m^2]
	Support left;            // end at x = 0
	Support right;           // end at x = L
};

using Air = audphys::Air;  // shared definition in air.hpp

// ---- Mode frequencies and decay (fixed-fixed) ----------------------------------

// Each mode n has wavenumber k_n with k_n L = n pi + delta_n. For supports much stiffer
// or heavier than the string (|delta_n| << 1), each end contributes
//     delta = j Z0 Y(w_n)
// The real part shifts the pitch; the imaginary part is energy lost into the support.
// Mode shapes are kept as sin(n pi x / L), which is correct to the same order.
std::complex<double> support_shift(const String& s, std::size_t n);  // total delta_n from both ends
double mode_frequency(const String& s, std::size_t n);                // w_n = c (n pi + Re delta_n) / L [rad/s]

// Decay times for amplitude A = A0 e^(-t/tau)
double tau_air(const Air& air, const String& s, double w);   // viscous drag of the air
double tau_internal(const String& s, double w);              // internal friction, 2 Re E / (w Im E)
double tau_support(const String& s, std::size_t n);          // L / (c Im delta_n)
double tau_total(const Air& air, const String& s, std::size_t n);

// ---- As a part ---------------------------------------------------------------------

enum class End { Fixed, Free };

// Every mode up to omega_max [rad/s]. Losses: air and internal friction, plus the Supports' loss and
// pitch shift at Fixed ends. Points use x, in metres from the left end.
ModalModel modal_model(const String& s, const Air& air, double omega_max,
                       End left = End::Fixed, End right = End::Fixed);

// ---- Stiff strings (piano wire) --------------------------------------------------------
//
// A real wire also resists bending. With bending stiffness E I (I = pi r_core^4 / 4 for the solid steel
// core; a copper winding adds mass but almost no stiffness) the equation becomes
//     mu y_tt = T y_xx - E I y_xxxx
// and with hinged ends (y = y_xx = 0, close to a piano's agraffe and bridge pins) the modes are still
// sin(n pi x / L), at
//     w_n = n w_1 sqrt(1 + B n^2),   B = pi^2 E I / (T L^2)            (the inharmonicity coefficient)
// so the overtones run progressively sharp -- the reason pianos are "stretch tuned".

double inharmonicity(const String& s, double core_radius);  // B; E is Re of the string's Young's modulus

// Every mode up to omega_max. Losses: air (outer radius) and internal friction (Im E). The static
// compliance includes bending, so the residual flexibility at a hammer or a joint is exact.
ModalModel stiff_modal_model(const String& s, double core_radius, const Air& air, double omega_max);

// ---- Choosing a string for a pitch ---------------------------------------------------------------
//
// The mass per length [kg/m] that puts the first mode of a string of length L and tension T at angular frequency w.
double mass_for_pitch(double L, double T, double w);
// The same for a stiff string on hinges, whose stiffness raises the first mode by sqrt(1 + B) (inharmonicity): the
// string has to be that much heavier. With a given core (a wound string), or as a solid wire of a given density,
// whose radius then follows from the mass.
double stiff_mass_for_pitch(double L, double T, double w, double youngs_modulus, double core_radius);
double solid_wire_mass_for_pitch(double L, double T, double w, double youngs_modulus, double density);
// First mode of a string fixed at one end and resting at the other on something that gives: compliance(w) is that
// thing's displacement per newton at w [m/N], losses left out (a soundboard: sum of phi^2 / m (w_k^2 - w^2)). The end
// condition is tan(w L / c) = -w Z0 compliance(w); a support that yields lowers the pitch, one driven above its own
// resonance raises it. [rad/s]
double frequency_on_support(double L, double T, double mu, const std::function<double(double w)>& compliance);

} // namespace audphys::strings
