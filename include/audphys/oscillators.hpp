#pragma once
// ---- Simple oscillators (Kinsler ch. 1) ------------------------------------------------------
//
// Equation of motion for a mass m on a spring K with mechanical resistance R, driven by F cos(w t):
//     m x'' + R x' + K x = F cos(w t)
// Solution = free (transient) part + steady-state part:
//     x(t) = x_h(t) + x_p(t)
// The transient's two constants are chosen so that x(0) = x0 and x'(0) = v0 for the *total* motion.
//
// Free part, by regime (alpha = R / 2m, w0 = sqrt(K/m)):
//     alpha <  w0  underdamped:  e^(-alpha t) (C1 cos wd t + C2 sin wd t),  wd = sqrt(w0^2 - alpha^2)
//     alpha == w0  critical:     e^(-alpha t) (C1 + C2 t)
//     alpha >  w0  overdamped:   C1 e^(r1 t) + C2 e^(r2 t),  r = -alpha +- sqrt(alpha^2 - w0^2)
// R = 0 is the underdamped case with alpha = 0 (pure cosine).
//
// Steady part, with mechanical impedance Zm = R + j(w m - K/w) = |Zm| e^(j theta):
//     x_p = F / (w |Zm|) sin(w t - theta)
// Undriven-resistance resonance (R = 0, w = w0) has Zm = 0: the amplitude grows without bound,
//     x_p = F t sin(w0 t) / (2 m w0)

#include <cmath>
#include <complex>
#include <limits>
#include <numbers>
#include <stdexcept>
#include "modal.hpp"
#include "air.hpp"

namespace audphys::oscillators {

class Oscillator {
public:
	Oscillator(double m_, double K_, double R_ = 0.0) : m(m_), K(K_), R(R_) {
		if (!(m > 0.0) || !(K > 0.0) || !(R >= 0.0))
			throw std::invalid_argument("Oscillator: need m > 0, K > 0, R >= 0");
	}

	// Gas trapped in a cylinder of cross-section S [m^2] and length L [m], closed by a piston of
	// mass m [kg]: K = gamma Pa S / L. gamma = 1.4 for air, Pa = 101325 Pa at sea level.
	static Oscillator enclosed_air(double m, double S, double L, Air air = {}) {
		return Oscillator(m, air.get_gamma() * air.get_Pa() * S / L);
	}

	// Helmholtz resonator: neck of area S [m^2] and effective length L [m] (end corrections
	// included) on a cavity of volume V [m^3]. The air in the neck is the mass, the cavity the spring:
	//     m = rho S L,   K = rho c^2 S^2 / V
	static Oscillator helmholtz(double S, double L, double V, Air air = {}) {
		return Oscillator(air.get_rho() * S * L, air.get_rho() * air.get_c() * air.get_c() * S * S / V);
	}

	double get_mass() const { return m; }
	double get_K() const { return K; }
	double get_R() const { return R; }
	double natural_frequency() const { return std::sqrt(K / m); }   // w0, undamped [rad/s]
	double alpha() const { return R / (2.0 * m); }                  // decay rate [1/s]
	// Q = w0 / (2 alpha); infinite without resistance
	double quality_factor() const {
		return R == 0.0 ? std::numeric_limits<double>::infinity() : natural_frequency() / (2.0 * alpha());
	}
	// Zm(w) = R + j(w m - K/w) [N s/m]
	std::complex<double> mechanical_impedance(double w) const { return { R, w * m - K / w }; }

private:
	double m;  // mass [kg]
	double K;  // spring constant [N/m]
	double R;  // mechanical resistance [N s/m]
};

// Sinusoidal driving force F cos(w t), starting at t = 0
struct Drive {
	double F = 0.0;  // amplitude [N]
	double w = 0.0;  // angular frequency [rad/s]
};
// Reference material only, not used in engine but can produce equivalent results. 
class WaveMotion {
public:
	enum class Regime { Underdamped, Critical, Overdamped };

	// x0 [m], v0 [m/s]: state at t = 0. Leave drive at its default for free vibration.
	WaveMotion(const Oscillator& o, double x0, double v0, Drive drive = {});

	double displacement(double t) const { return homogeneous(t, 0) + particular(t, 0); }  // [m]
	double velocity(double t) const     { return homogeneous(t, 1) + particular(t, 1); }  // [m/s]
	double acceleration(double t) const { return homogeneous(t, 2) + particular(t, 2); }  // [m/s^2]

	Regime regime() const { return reg; }
	double damped_frequency() const { return wd; }      // wd [rad/s]; 0 unless underdamped
	double period() const {
		if (reg != Regime::Underdamped) throw std::logic_error("WaveMotion::period: only when underdamped");
		return 2.0 * std::numbers::pi / wd;
	}  // of the free part [s]
	// Free part written as A e^(-alpha t) cos(wd t + phi), only meaningful when underdamped.
	double get_A() const { return std::abs(Cc); }
	double get_phi() const { return std::arg(Cc); }

	// Steady-state displacement amplitude F / (w |Zm|) and phase theta = arg Zm. Infinite at
	// undamped resonance.
	double steady_amplitude() const { return X; }
	double steady_phase() const { return theta; }

private:
	double homogeneous(double t, int k) const;  // k-th time derivative of the free part
	double particular(double t, int k) const;   // k-th time derivative of the steady part

	Oscillator osc;
	Drive drive;
	Regime reg = Regime::Underdamped;
	double a = 0.0;    // alpha
	double wd = 0.0;   // damped frequency (underdamped)
	double r1 = 0.0, r2 = 0.0;  // real roots (overdamped)
	double C1 = 0.0, C2 = 0.0;  // free-part constants (critical / overdamped)
	std::complex<double> Cc{0.0, 0.0};  // underdamped: free part = Re(Cc e^((-alpha + j wd) t))
	bool driven = false;
	bool secular = false;  // R = 0 and w = w0: linearly growing response
	double X = 0.0, theta = 0.0;
};

// As a part: one mode at w0 = sqrt(K/m), decay rate R / 2m, modal mass m, and the same displacement
// at every point. Use it for anything that moves as one lump: a bridge, a body resonance, a tuned mass.
ModalModel modal_model(const Oscillator& o);

} // namespace audphys::oscillators
