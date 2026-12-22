#pragma once
#include <array>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>
#include <string>
#include "acoustics.hpp"
#include "air.hpp"
#include "modal.hpp"
#include "special.hpp"

namespace audphys::membranes{
// Rectangular membrane with dimensions (Lx,Ly), constant surface tension T, and fixed rim
class RectangularMembrane{
public:
	RectangularMembrane(double lx, double ly, double tension, double sigma) : lx(lx), ly(ly), tension(tension), sigma(sigma) {
		if (!(lx > 0.0) || !(ly > 0.0) || !(tension > 0.0) || !(sigma > 0.0))
			throw std::invalid_argument("RectangularMembrane: need lx, ly, tension, sigma > 0");
	}

	double get_lx() const {return lx;};
	double get_ly() const {return ly;};
	double get_tension() const {return tension;};
	double get_sigma() const {return sigma;};

	// w_mn = pi sqrt(T/sigma) sqrt(m^2/Lx^2 + n^2/Ly^2)  [rad/s], m, n >= 1
	double mode_frequencies(std::size_t m, std::size_t n) const;

	// z_mn(x,y,t) = A sin(m pi x / Lx) sin(n pi y / Ly) (M sin(omega t) + N cos(omega t)), omega = omega_mn
	// M, N are constants determined by the initial conditions
	double mode_shape(std::size_t m, std::size_t n, double x, double y, double t, double A, double M, double N) const;
	// square membrane (Lx = Ly) has degenerate modes, z(x,y,t) = (a z_mn + b z_nm) cos(omega_mn t) where a^2+b^2=1
	// b is taken as sqrt(1 - a^2); returns NaN if Lx != Ly (to 1e-12 relative) or |a| > 1
	double mode_shape(std::size_t m, std::size_t n, double x, double y, double t, double a) const;

private:
	double lx;		// x length [m]
	double ly;		// y length [m]
	double tension;  // tension [N]
	double sigma;    // area density [kg/m^2]
};

// Table of the positive zeros j_mn of J_m, for 0 <= m <= max_m and 1 <= n <= max_n.
// j_mn is the n-th place where J_m crosses zero; a circular membrane mode (m,n) has
// m nodal diameters and n nodal circles (the rim counts as one).
class BesselZeroTable{
public:
	BesselZeroTable(std::size_t max_m, std::size_t max_n);

	std::size_t max_m() const {return M;};
	std::size_t max_n() const {return N;};
	bool contains(std::size_t m, std::size_t n) const {return m <= M && n >= 1 && n <= N;};
	double zero(std::size_t m, std::size_t n) const; // j_mn; throws std::out_of_range outside the table

	// Number of independent mode shapes sharing the frequency of mode (m,n), found by
	// searching the table for every (m',n') with |j_m'n' - j_mn| <= rel_tol * j_mn.
	// Each match counts 1 if m' = 0 (cos(0 theta) only) and 2 if m' >= 1 (cos and sin of m' theta).
	// Default tolerance sits far above the table's error (~1e-14) and below the closest distinct pair
	// for m,n <= 30, j_16,2 vs j_20,1 (~5e-6 apart).
	std::size_t degeneracy(std::size_t m, std::size_t n, double rel_tol = 1e-6) const;

private:
	std::size_t M, N;
	std::vector<double> z;	// row-major, (M+1) rows x N columns
};

// Bessel functions live in special.hpp; these names are kept so existing code still compiles.
using special::bessel;
using special::neumann;
using special::bessel_zeros;

// Circular membrane with radius a, constant surface tension T, and fixed rim
class CircularMembrane{
public:
	CircularMembrane(double a, double tension, double sigma) : a(a), tension(tension), sigma(sigma) {
		if (!(a > 0.0) || !(tension > 0.0) || !(sigma > 0.0))
			throw std::invalid_argument("CircularMembrane: need radius, tension, sigma > 0");
	}

	double get_radius() const {return a;};
	double get_tension() const {return tension;};
	double get_sigma() const {return sigma;};

	// w_mn = (j_mn / a) sqrt(T/sigma)  [rad/s], j_mn the n-th zero of J_m (n >= 1). NaN if n == 0
	double mode_frequencies(std::size_t m, std::size_t n) const;
	// Number of mode shapes vibrating at w_mn (1 for m = 0, 2 for m >= 1: cos and sin of m theta)
	std::size_t degeneracy(std::size_t m, std::size_t n) const;

	static const BesselZeroTable& zero_table(); // shared table, m <= 30, n <= 30

private:
	double a;		// radius [m]
	double tension;  // tension [N]
	double sigma; 	// area density [kg/m^2]

};

// ---- As parts ----------------------------------------------------------------------------
//
// Ideal membranes (no air around them yet: Step 6 adds air loading) as ModalModels. Damping is a loss
// factor eta, decay rate eta w / 2 for every mode, until radiation supplies a physical one.
//
// Circular: points use x, y in metres from the centre. Every mode (m, n) with m >= 1 is a pair,
// J_m(j_mn r/a) cos(m theta) and J_m(j_mn r/a) sin(m theta), both included, so a strike or pickup
// anywhere on the head sees the right modes. Modal mass sigma pi a^2 J_{m+1}(j_mn)^2 / 2, doubled for m = 0.
ModalModel modal_model(const CircularMembrane& mem, double omega_max, double eta);
// Rectangular: points use x in [0, Lx], y in [0, Ly] from a corner. Shapes sin(m pi x/Lx) sin(n pi y/Ly),
// modal mass sigma Lx Ly / 4.
ModalModel modal_model(const RectangularMembrane& mem, double omega_max, double eta);

// ---- Air loading --------------------------------------------------------------------------
//
// A membrane is light, and the air it moves changes it a lot. For a circular membrane set in a rigid
// baffle, each mode feels a radiation impedance (acoustics::circular_mode_impedance) whose imaginary part
// is a mass of air carried along and whose real part is energy radiated as sound. With the mode's Hankel
// transform in closed form (Lommel's integral, using J_m(j_mn) = 0)
//     h(kappa) = a alpha J_{m+1}(j_mn) J_m(kappa a) / (alpha^2 - kappa^2),   alpha = j_mn / a,
// the added mass M_a(w) and resistance R(w) follow, and each mode's frequency is found self-consistently:
//     w^2 = (K_n + K_cav) / (m_n + M_a(w))
// An enclosed cavity of volume V behind the head (a kettle) acts as an air spring on the modes that
// change its volume, the axisymmetric (0, n) modes: K_cav = rho c^2 (integral phi dS)^2 / V
// (uniform cavity pressure: valid while the cavity is small against the wavelength).
// Damping: eta w / 2 (the head's own loss) plus R / 2(m_n + M_a) (radiation).
// Not included: coupling between modes through the air (off-diagonal radiation impedance), air inside
// the kettle beyond its springiness, and the kettle's own resonances.

// Radiation impedance of mode (m, n) per unit modal velocity [N s/m] at angular frequency w
std::complex<double> radiation_impedance(const CircularMembrane& mem, std::size_t m, std::size_t n, double w, const Air& air);

// The air-loaded membrane as a part.
//   cavity_volume: 0 = nothing enclosed behind the head; > 0 = a closed kettle or shell of that volume [m^3].
//   faces: how many faces carry air (2 for a drum: air outside and inside). The inner face is treated like
//          the outer one, as if it also looked into a half-space; that is approximate for a kettle, but
//          the kettle's air acts on the asymmetric modes mostly as extra moving mass, which this captures.
//          Only the outer face radiates sound.
ModalModel air_loaded_model(const CircularMembrane& mem, const Air& air, double omega_max, double eta,
                            double cavity_volume = 0.0, int faces = 1);

// The same, as a plain list (one entry per (m, n); the m > 0 entries stand for both partners), so that
// designs can be computed once, stored, and rebuilt quickly with modal_model(list, radius).
struct AirLoadedMode {
	std::size_t m, n;   // nodal diameters, nodal circles + 1
	double j;           // Bessel zero j_mn: the shape is J_m(j r / a) cos(m theta) (and sin)
	double omega, decay_rate, modal_mass;
};
std::vector<AirLoadedMode> air_loaded_modes(const CircularMembrane& mem, const Air& air, double omega_max, double eta,
                                            double cavity_volume = 0.0, int faces = 1);
ModalModel modal_model(const std::vector<AirLoadedMode>& modes, double radius);

// ---- Two heads on one shell: a drum ----------------------------------------------------------
//
// A head at each end of a rigid shell of length `depth`, each carrying the air on both its faces. The air shut
// inside joins them: it is stiff, and every (0, n) mode changes its volume,
//     K_ij = m_i w_i^2 delta_ij + (rho c^2 / V) S_i S_j,    S_i = the volume mode i displaces, inward positive,
// an eigenproblem over the (0, n) modes of both heads together. In the lowest one both heads move the same way and
// carry the air between them. Modes with nodal diameters leave the volume alone and stay on their own head.
// Radiation: low sound bends round the drum and high sound does not. A face sends 1 - q / 2 of its baffled pressure
// to its own side and q / 2 to the other, q = 1 / (1 + (k a)^2); heads that move the same way so cancel in part in
// the bass, in what is heard and in what the sound costs them.
// Points: x, y on the head, z = 0 the struck head, z = 1 the other. Both count motion from the struck head toward
// the other as positive. Only the cos partners are kept: strike on the x axis (y = 0).
// Not included: the shell's own vibration, sideways modes of the air inside, a vent or a hole.
class TwoHeads {
public:
	struct Mode {
		std::size_t m;                      // nodal diameters
		double omega, radiation;            // [rad/s]; decay rate by radiation [1/s]. The modal mass is 1
		std::array<double, 2> share;        // of its energy, in each head (0 struck, 1 other)
		std::array<std::vector<std::pair<double, double>>, 2> head;  // the shape on each: sum of c J_m(j r / a) cos(m theta)
	};
	// Every mode whose Bessel zeros lie below j_max, the joined (0, n) ones first, lowest first. The two heads must
	// have the same radius. both = false leaves out the modes that belong to the other head alone: nothing moves
	// them unless something touches that head.
	TwoHeads(const CircularMembrane& struck, const CircularMembrane& other, double depth, const Air& air, double j_max, bool both = true);

	const std::vector<Mode>& modes() const { return list; }
	const CircularMembrane& head(std::size_t h) const { return h == 0 ? struck : other; }
	double depth() const { return length; }
	double deflection(std::size_t n, std::size_t head, double r) const;  // of mode n on a head, along theta = 0
	// The kinetic energy a ring from r0 to r1 on both heads would have moving with mode n at 1 m/s, over that of 1 kg:
	// a cushion there damps mode n in proportion to it.
	double ring_motion(std::size_t n, double r0, double r1) const;

private:
	CircularMembrane struck, other;
	double length;
	std::vector<Mode> list;
};

// The same with the struck head's tension solved so that the lowest mode is at omega. tension_ratio: the other
// head's tension over the struck one's; a thin tight head is held where its waves stay slower than sound (250 m/s),
// beyond which the air's load has no steady value.
TwoHeads tuned_heads(double radius, double depth, double sigma_struck, double sigma_other, double tension_ratio,
                     double omega, const Air& air, double j_max, bool both = true);

// As a part: decay rate = radiation + eta w / 2
ModalModel modal_model(const TwoHeads& heads, double eta);

// Its sound, in closed form (each mode's Hankel transform): the far field of the heads, the drum's middle at the
// origin and the struck head facing +z. A point with z > 0 is on the struck head's side.
// close: microphones a hand's width from a head, where there is no way round: its whole pressure, and little of the
// other head's. (Still written as a far field, so give the distance the level should have.)
class HeadsRadiator : public acoustics::Radiator {
public:
	HeadsRadiator(TwoHeads heads, Air air = {}, bool close = false);
	void field(std::size_t n, double w, const Point& x, acoustics::Complex& p, std::array<acoustics::Complex, 3>& grad) const override;
	Point reference() const override { return {}; }
	std::size_t modes() const override { return heads.modes().size(); }
private:
	TwoHeads heads;
	Air air;
	bool close;
};

// Pitch drop. A deflected head is stretched; with E [J] the energy of its motion, half of it in the stretching, its
// tension rises by dT / T = E x (Y h) / (4 (1 - nu) T^2 pi a^2) (tension even over the head: Kirchhoff, Berger). Returns
// that factor [1/J]; the pitch goes up by sqrt(1 + factor E). Y, nu, density: the head's material (h = sigma / density).
double stretch_per_joule(const CircularMembrane& head, double Y, double nu, double density);

}