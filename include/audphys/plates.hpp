#pragma once
// ---- Thin plates (Kinsler ch. 4; Leissa, "Vibration of Plates", NASA SP-160) ------------------
//
// A thin plate of thickness h bends rather than stretches. Two speeds matter:
//   c_p = sqrt(E / (rho (1 - v^2)))          longitudinal (in-plane) wave speed of a plate
//   bending stiffness D = E h^3 / (12 (1 - v^2))
// Bending waves obey  D lap^2 y + rho h y_tt = 0, so a wave of wave number k has
//   w = k^2 sqrt(D / (rho h)) = k^2 h c_p / sqrt(12)       [rad/s]
// and bending waves are dispersive: their speed grows with frequency, v_bend = sqrt(w h c_p / sqrt(12)).
//
// Circular plate, radius a: a mode with m nodal diameters is
//     W(r) cos(m theta),   W(r) = A J_m(lambda r/a) + B I_m(lambda r/a),   w = (lambda/a)^2 sqrt(D / rho h)
// The J part oscillates, the I part is the evanescent near-edge field. The edge supplies two conditions,
// which fix B/A and the allowed lambda:
//     clamped           W = 0,   W_r = 0
//     simply supported  W = 0,   M_r = 0          M_r ~ W_rr + v (W_r / r - m^2 W / r^2)
//     free              M_r = 0, V_r = 0          V_r ~ d/dr(lap W) - (1 - v) m^2 (W_r / r^2 - W / r^3)
// (V_r is Kirchhoff's effective edge shear). lambda solves det = 0 of that 2x2 system.

#include <cstddef>
#include <stdexcept>
#include "modal.hpp"

namespace audphys::plates {

// Material and thickness, shared by every plate shape
class Plate {
public:
	Plate(double rho_, double v_, double E_, double h_) : rho(rho_), v(v_), E(E_), h(h_) {
		if (!(rho > 0.0) || !(E > 0.0) || !(h > 0.0) || !(v > -1.0 && v < 0.5))
			throw std::invalid_argument("Plate: need rho, E, h > 0 and -1 < v < 0.5");
	}

	double get_rho() const { return rho; }
	double get_poisson() const { return v; }
	double get_youngs_mod() const { return E; }
	double get_thickness() const { return h; }
	double mass_per_area() const { return rho * h; }

	double long_wave_speed() const;               // c_p [m/s]
	double bending_stiffness() const;             // D [N m]
	double bending_wave_speed(double w) const;    // [m/s] at angular frequency w
	double frequency(double k) const;             // w = k^2 sqrt(D / rho h) [rad/s], k [1/m]

private:
	double rho;  // density [kg/m^3]
	double v;    // Poisson's ratio, usually ~0.3
	double E;    // Young's modulus [Pa]
	double h;    // thickness [m]
};

// A plate made of another material or thickness, with the same outline and edges, keeps its mode shapes. (For a grained
// wood, when all its stiffnesses change in the same ratio; E then stands for any one of them.) Going from one to the
// other multiplies every frequency by h sqrt(E / rho), every modal mass by rho h, and the static compliance by 1 / (E h^3).
double frequency_ratio(const Plate& from, const Plate& to);
double mass_ratio(const Plate& from, const Plate& to);
double compliance_ratio(const Plate& from, const Plate& to);

enum class BoundaryCondition { Free, Clamped, SimplySupported };

// Circular plate of radius a. Mode (m, n): m nodal diameters, n-th root of the frequency equation
// (n >= 1, in increasing order; a free plate's rigid motions at lambda = 0 are not counted).
class CircularPlate {
public:
	CircularPlate(const Plate& p_, double a_, BoundaryCondition bc_ = BoundaryCondition::Clamped)
		: p(p_), a(a_), bc(bc_) {
		if (!(a > 0.0)) throw std::invalid_argument("CircularPlate: radius must be > 0");
	}

	const Plate& material() const { return p; }
	double get_radius() const { return a; }
	BoundaryCondition get_bc() const { return bc; }

	// The edge conditions' determinant at lambda (zero at a mode); exposed for testing
	double frequency_equation(std::size_t m, double lambda) const;
	double lambda(std::size_t m, std::size_t n) const;       // dimensionless wavenumber lambda = k a
	double frequency(std::size_t m, std::size_t n) const;    // [rad/s]
	// Radial shape W(r) at r [m], with the J coefficient scaled so the larger of |A|, |B| is 1
	double radial_shape(std::size_t m, double lambda, double r) const;
	// Roots lambda_mn <= lambda_max for one m, in increasing order
	std::vector<double> lambdas(std::size_t m, double lambda_max) const;

private:
	Plate p;
	double a;  // radius [m]
	BoundaryCondition bc;
};

// Simply supported rectangular plate, Lx by Ly: modes sin(m pi x/Lx) sin(n pi y/Ly), exact,
//     w_mn = sqrt(D / rho h) [(m pi/Lx)^2 + (n pi/Ly)^2]
class RectangularPlate {
public:
	RectangularPlate(const Plate& p_, double lx_, double ly_) : p(p_), lx(lx_), ly(ly_) {
		if (!(lx > 0.0) || !(ly > 0.0)) throw std::invalid_argument("RectangularPlate: sides must be > 0");
	}
	const Plate& material() const { return p; }
	double get_lx() const { return lx; }
	double get_ly() const { return ly; }
	double frequency(std::size_t m, std::size_t n) const;  // [rad/s], m, n >= 1
private:
	Plate p;
	double lx, ly;
};

// Chladni's law for free plates: f_mn ~ C (m + 2n)^p. C and p are measured for a given plate
// (p = 2 for a flat plate, less for curved ones such as cymbals and bells). Returns C (m + 2n)^p
// in whatever unit C is given in.
double chladni(double C, double p, std::size_t m, std::size_t n);

// Clamped elliptical plate, semi-axes a >= b, moderately small eccentricity. Fundamental only:
//     f = 0.291 c_p h / a^2 sqrt(1 + (2/3)(a/b)^2 + (a/b)^4)    [Hz in Kinsler; returned in rad/s]
// Kinsler's approximation: at a = b it gives 0.475 c_p h / a^2, about 1.2% above the exact clamped disc.
class EllipticalPlate {
public:
	EllipticalPlate(const Plate& p_, double a_, double b_) : p(p_), a(a_), b(b_) {
		if (!(b > 0.0) || a < b) throw std::invalid_argument("EllipticalPlate: need a >= b > 0");
	}
	const Plate& material() const { return p; }
	double get_major_axis() const { return a; }
	double get_minor_axis() const { return b; }
	double frequency() const;  // fundamental [rad/s]
private:
	Plate p;
	double a;  // semi-major axis [m]
	double b;  // semi-minor axis [m]
};

// ---- As parts ------------------------------------------------------------------------------
// Damping is a loss factor eta (decay rate eta w / 2) until radiation (Step 6) supplies one.
//
// Circular: points use x, y in metres from the centre; every m >= 1 mode comes as a cos/sin pair.
// Modal masses rho h integral W^2 dA by Gauss-Legendre quadrature. A clamped or simply supported plate
// carries its exact static compliance (the disc's biharmonic Green's function for that edge).
ModalModel modal_model(const CircularPlate& plate, double omega_max, double eta);
// Rectangular, simply supported: points use x in [0, Lx], y in [0, Ly] from a corner; modal mass
// rho h Lx Ly / 4; static compliance from Levy's single series (to ~1e-6).
ModalModel modal_model(const RectangularPlate& plate, double omega_max, double eta);

} // namespace audphys::plates
