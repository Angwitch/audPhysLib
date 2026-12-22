#pragma once
// ---- Sound in air (Kinsler ch. 5-7) -------------------------------------------------------------
//
// Time dependence e^{j w t} throughout, so an outgoing wave is e^{j(w t - k r)}, k = w / c.
//
// Waves: a plane wave has p / u = rho c; a spherical wave from a small source has
//     p / u = rho c  j k r / (1 + j k r)                     (Kinsler 5.11.10)
// which is mass-like close to the source (k r << 1) and tends to rho c far away.
//
// Radiation impedance (force / velocity on the radiating surface, [N s/m]):
//   baffled piston, radius a:   Z = rho c pi a^2 [R1(2ka) + j X1(2ka)],
//                               R1(x) = 1 - 2 J1(x)/x,  X1(x) = 2 H1(x)/x   (Kinsler 7.5.11)
//   pulsating sphere, radius a: Z = rho c 4 pi a^2  j k a / (1 + j k a)
//
// Radiation from a vibrating part to a listening point: a Radiator gives, for each mode, the pressure
// and pressure gradient at a point per unit modal velocity. A flat part set in a rigid infinite baffle
// radiates by the Rayleigh integral (Kinsler 7.4.4)
//     p(x) = (j w rho / 2 pi) integral v(xi) e^{-j k R} / R dS,   R = |x - xi|
// which holds near and far. A small opening (a pipe's end) radiates as a point source.

#include <array>
#include <complex>
#include <cstddef>
#include <functional>
#include <vector>
#include "air.hpp"
#include "modal.hpp"

namespace audphys::acoustics {

using Complex = std::complex<double>;

// ---- Waves and levels
inline double wavenumber(double w, const Air& air) { return w / air.get_c(); }
Complex spherical_wave_impedance(double k, double r, const Air& air);  // p / u [Pa s/m]
double spl(double p_rms);                // sound pressure level [dB re 20 uPa]
double pressure_from_spl(double level);  // p_rms [Pa]
double intensity_level(double I);        // [dB re 1e-12 W/m^2]

// ---- Radiation of simple sources
double piston_R1(double x);  // 1 - 2 J1(x) / x
double piston_X1(double x);  // 2 H1(x) / x
Complex piston_impedance(double a, double w, const Air& air);           // baffled piston [N s/m]
double piston_directivity(double ka, double theta);                      // 2 J1(ka sin t) / (ka sin t)
Complex pulsating_sphere_impedance(double a, double w, const Air& air);  // [N s/m]
// Exact on-axis pressure amplitude of a baffled piston moving with velocity amplitude U0, at distance r
// (Kinsler 7.4.4): |p| = 2 rho c U0 |sin(k (sqrt(r^2 + a^2) - r) / 2)|
double piston_axial_pressure(double a, double U0, double r, double w, const Air& air);  // U0: piston speed amplitude [m/s]
// A thin baffled sheet of mass sigma [kg/m^2] pushed at one point, heard far off at distance r: well above its low modes
// it answers by its mass alone, so its whole volume acceleration is F / sigma however the ripple spreads, and the pressure
// follows the force itself, p(t) = F(t - r / c) rho / (2 pi sigma r). Returns p per newton: the click of a stick, or the
// share of the modes left out of a modal sum.
double point_force_pressure(double sigma, double r, const Air& air);
// How much of its sound a disc of radius a sends round to its other side: low sound bends round the edge, high sound
// does not. 1 / (1 + (k a)^2), a smooth stand-in for the exact diffraction. A thin plate with both faces open sounds in
// opposite phase on its two sides, so 1 - bend_round is what is left of its baffled sound: it has no bass.
double bend_round(double a, double w, const Air& air);

// ---- Modal radiation impedance of a flat, baffled, circular mode shape W(r) cos(m theta)
//
// In wavenumber space the baffled plane is diagonal: a velocity pattern with 2-D Fourier transform V
// produces pressure P = rho w V / k_z, k_z = sqrt(k^2 - kappa^2) (or -j sqrt(kappa^2 - k^2) above k).
// For a mode, with h(kappa) its Hankel transform integral_0^a W(r) J_m(kappa r) r dr, the force it feels
// per unit modal velocity is
//     Z = rho w c_m integral_0^inf h(kappa)^2 kappa / k_z d kappa,     c_m = 2 pi (m = 0), pi (m >= 1)
// Real part (kappa < k): radiation resistance. Imaginary part (kappa > k): the mass of air carried along.
// tail_coeff, tail_power: h(kappa)^2 ~ tail_coeff kappa^-tail_power on average far out (used for the
// part of the integral beyond the last panel).
// panels: how many panels (each pi / a wide in kappa) to integrate explicitly beyond k before the tail.
Complex circular_mode_impedance(const std::function<double(double)>& h, std::size_t m, double a, double w,
                                const Air& air, double tail_coeff, double tail_power, std::size_t panels);

// ---- Radiators: from a part's modes to the sound at a point in space
class Radiator {
public:
	virtual ~Radiator() = default;
	// Pressure p and its gradient at world point x per unit modal velocity of mode n, at frequency w
	virtual void field(std::size_t n, double w, const Point& x, Complex& p, std::array<Complex, 3>& grad) const = 0;
	virtual Point reference() const = 0;  // where the sound comes from, for a microphone's bulk delay
	virtual std::size_t modes() const = 0;
};

// A flat part in the plane z = centre.z of the world, set in an infinite rigid baffle, radiating into
// z > centre.z. Part points (x, y) are relative to `centre`. Integrates the Rayleigh integral with
// Gauss-Legendre in r (or x, y) and the trapezoid rule in theta, fine enough for each mode's frequency.
class BaffledCircle : public Radiator {
public:
	BaffledCircle(const ModalModel& model, double radius, Point centre, Air air = {});
	void field(std::size_t n, double w, const Point& x, Complex& p, std::array<Complex, 3>& grad) const override;
	Point reference() const override { return c0; }
	std::size_t modes() const override { return mm.count(); }
private:
	ModalModel mm;
	double a;
	Point c0;
	Air air;
};

class BaffledRectangle : public Radiator {
public:
	BaffledRectangle(const ModalModel& model, double lx, double ly, Point corner, Air air = {});
	void field(std::size_t n, double w, const Point& x, Complex& p, std::array<Complex, 3>& grad) const override;
	Point reference() const override { return { c0.x + lx / 2, c0.y + ly / 2, c0.z }; }
	std::size_t modes() const override { return mm.count(); }
private:
	ModalModel mm;
	double lx, ly;
	Point c0;
	Air air;
};

// A field worked out beforehand, for microphones at fixed places: sound[n][k] is mode n's at places[k]. A microphone gets
// the nearest place's. (Slow integrals are done once, with a design.) k_freq: for a part whose modes have all moved
// in frequency by this factor, taken as a small source, whose sound goes with its acceleration.
class StoredField : public Radiator {
public:
	struct Sound { Complex p; std::array<Complex, 3> grad = {}; };
	StoredField(std::vector<Point> places, std::vector<std::vector<Sound>> sound, Point reference = {}, double k_freq = 1.0);
	void field(std::size_t n, double w, const Point& x, Complex& p, std::array<Complex, 3>& grad) const override;
	Point reference() const override { return ref; }
	std::size_t modes() const override { return sound.size(); }
private:
	std::vector<Point> places;
	std::vector<std::vector<Sound>> sound;
	Point ref;
	double scale;
};

// A small source at `position` emitting volume velocity Q(n, w) per unit modal velocity of mode n:
//     p = j w rho Q e^{-j k R} / (4 pi R)          (free space; twice that in a half-space)
class PointSource : public Radiator {
public:
	using VolumeVelocity = std::function<Complex(std::size_t n, double w)>;
	PointSource(std::size_t modes, VolumeVelocity Q, Point position, Air air = {}, bool half_space = false);
	void field(std::size_t n, double w, const Point& x, Complex& p, std::array<Complex, 3>& grad) const override;
	Point reference() const override { return pos; }
	std::size_t modes() const override { return count; }
private:
	std::size_t count;
	VolumeVelocity Q;
	Point pos;
	Air air;
	double factor;
};

// ---- Microphone
// position, and the direction it faces (need not be normalized). Pattern:
//     signal = (1 - a) p - a rho c (u . axis)
// a = 0 pressure (omni), 0.5 cardioid, 1 figure-of-8 (pressure gradient). Near a source the gradient part
// sees the near-field velocity too, which raises the bass: the proximity effect, with no extra modelling.
// The diaphragm is a resonator (frequency, Q) with flat response below it.
struct Microphone {
	Point position;
	Point axis{ 0.0, 0.0, -1.0 };
	double pattern = 0.0;            // a, see above
	double sensitivity = 0.012;      // [V/Pa], ~ -38 dBV/Pa: a typical small-diaphragm condenser
	                                 // (negative: polarity reversed, as for a second one under a snare)
	double diaphragm_hz = 20000.0;   // diaphragm resonance [Hz]
	double diaphragm_q = 1.0;
	double self_noise_dba = 15.0;    // equivalent noise level [dB SPL]; added as white noise
	double max_spl = 135.0;          // clips above this (sine peak) [dB SPL]
	unsigned seed = 1;               // noise generator seed
	// The sound of a mode needs its acceleration, which an Instrument takes to be that of free motion. While something
	// pushes on the part (a stick, a joint, a contact) there is also F phi / m; true adds what that sounds like. Without
	// it a steady push is heard as a steady pressure. Off by default: the sound of earlier designs is unchanged.
	bool hears_pushes = false;
};

// The microphone's response to a sinusoid at w, as a complex number multiplying the pressure: the
// pattern mixes p and the velocity, then the diaphragm filters
Complex microphone_gain(const Microphone& mic, double w, const Air& air, const Complex& p,
                        const std::array<Complex, 3>& grad);

} // namespace audphys::acoustics
