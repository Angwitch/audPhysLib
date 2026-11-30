/*
--------- Timoshenko Beam Normal Modes ----------------------------
 Reference: S. M. Han, H. Benaroya, T. Wei, "Dynamics of transversely vibrating beams
 using four engineering theories", J. Sound Vib. 225(5), 935-988 (1999).
 Numbers in [brackets] are that paper's equations and tables.

 Notation (dimensionless unless starred). u^2 below means upsilon^2.
  s        slenderness L* / k*,  s^2 = L*^2 A* / I*
  k        dimensionless radius of gyration = 1/s   (not the shear factor)
  k'       shear factor [Table 3]
  u^2      upsilon^2 = E* / (k'G*)  (= 2(1+v)/k' for isotropic, v = Poisson ratio) [81]
  w-bar    w* L* sqrt(rho* / E*)
  a, b     wave numbers; above the cutoff b = i ~b [75]

 Cutoff [76-79]
  w_c*     = sqrt(k'G*A* / (rho* I*)),   w-bar_c = s/u
  a_c      = (1/k) sqrt(k'GI + 1) = s sqrt(1 + 1/u^2)   (G, I dimensionless here),  b_c = ~b_c = 0

 Dispersion
  D        = sqrt( w-bar^4 (1-u^2)^2 + 4 w-bar^2 s^2 )
  a^2      = 1/2 ( w-bar^2 (1+u^2) + D)
  b^2      = 1/2 (-w-bar^2 (1+u^2) + D)          b^2 < 0 above the cutoff: ~b^2 = -b^2
  inverse  w-bar^2 = 2a^4 / (X + sqrt(X^2 - 4 u^2 a^4)),  X = a^2 (1+u^2) + s^2

 Wave-number relations [110, 111]
  (u^2 b^2 + a^2)(u^2 a^2 + b^2) / [(a^2 - b^2)(1+u^2)] = s^2
  (a^2 - u^2 ~b^2)(u^2 a^2 - ~b^2) / [(a^2 + ~b^2)(1+u^2)] = s^2

 Frequency recovery [115]
  w-bar^2 = (a^2 - b^2)/(1+u^2) below the cutoff,  (a^2 + ~b^2)/(1+u^2) above

 Frequency equations, a < a_c [Table 9]   (b, sinh/cosh)
  free-free
   (a^2-b^2)(a^2+b^2+u^2ab-ab)(a^2+b^2-u^2ab+ab) / [2ab(b^2+u^2a^2)(a^2+u^2b^2)] sin a sinh b - cos a cosh b + 1 = 0
  clamped-clamped
   (a^2-b^2)(u^2a^2+u^2b^2+u^2ab-ab)(u^2a^2+u^2b^2-u^2ab+ab) / [2ab(b^2+u^2a^2)(a^2+u^2b^2)] sin a sinh b - cos a cosh b + 1 = 0
  hinged-hinged
   sin a sinh b = 0
  clamped-free
   (a^2-b^2) sin a sinh b - ab(a^4 + a^4u^4 + 4u^2a^2b^2 + b^4u^4 + b^4) / [(b^2+u^2a^2)(a^2+u^2b^2)] cos a cosh b - 2ab = 0

 Frequency equations, a > a_c [Table 10]  (~b, sin/cos)
  free-free
   (a^2+~b^2)[(a^2-~b^2)^2 + (a~bu^2 - a~b)^2] / [2a~b(u^2a^2-~b^2)(a^2-u^2~b^2)] sin a sin ~b - cos a cos ~b + 1 = 0
  clamped-clamped
   (a^2+~b^2)[(u^2a^2-u^2~b^2)^2 + (u^2a~b - a~b)^2] / [2a~b(u^2a^2-~b^2)(a^2-u^2~b^2)] sin a sin ~b - cos a cos ~b + 1 = 0
  hinged-hinged
   sin a sin ~b = 0
  clamped-free
   (a^2+~b^2) sin a sin ~b - a~b(a^4 + a^4u^4 - 4u^2a^2~b^2 + ~b^4u^4 + ~b^4) / [(u^2a^2-~b^2)(a^2-u^2~b^2)] cos a cos ~b - 2a~b = 0

 Symmetry [Section 3.1, Table 4]: only FF, CC, HH, CF need solving.
  free-sliding  / free-hinged     = symmetric / antisymmetric modes of free-free
  clamped-sliding / clamped-hinged = symmetric / antisymmetric modes of clamped-clamped
  hinged-sliding                   = symmetric modes of hinged-hinged
  sliding-sliding                  = same frequencies as hinged-hinged
  The full beam has slenderness 2s and w-bar 2w (a halves). Rigid-body modes (a = 0) excluded.
  Modes are split by parity at the midpoint, not by index, because frequency curves can cross.

 Solution method (frequency scan at fixed s, u)
  1. Scan in a on a fine grid (uniform in a, so roots are evenly spaced), mapping each a to w-bar
     with the inverse dispersion. Below and above the cutoff are scanned separately.
  2. Each frequency equation is multiplied through by its own denominator (and divided by cosh b
     below the cutoff). This keeps the roots, removes the poles and avoids overflow.
  3. Refine each sign change with Brent's method.
  4. Mode shapes come from the null vector of the 4x4 boundary-condition matrix for the requested
     ends, built with the bounded basis sin, cos, e^{-bx}, e^{-b(1-x)} below the cutoff.
  5. Normalize so that  integral_0^1 (W^2 + Psi^2 / s^2) dx = 1   [129]
  6. Sort by frequency. Hinged-hinged has two modes per a_n (second branch above the cutoff).

 Phase 1: modal analysis (design time, double). Per mode: w_n, damping ratio, gain
          g_n = W_n(x_strike) W_n(x_pickup) from the normalized shapes.
 Phase 2: modal synthesis (runtime, float):
          y_n[k] = 2r cos(w_n T) y_n[k-1] - r^2 y_n[k-2] + g_n x[k],   r = exp(-zeta_n w_n T)

 FURTHER CONSIDERATIONS
  Undercut bars (marimba, xylophone, vibraphone) are not uniform: needs a 1-D Timoshenko FEM, maybe 3d modelling.
  Damping is not part of Timoshenko theory: supply zeta_n per mode or a loss factor (zeta = eta/2).
*/

#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <vector>
#include "input.hpp"
#include "tools.hpp"

// Although this is named bars, can also be used to modelling stiff strings. 
namespace audphys::bars{

enum class BoundaryConditions { Free, Clamped, Hinged, Sliding };

struct Dispersion {
	double a;      // oscillating wave number
	double b;      // b below the cutoff, ~b above it (always >= 0; `above` says which)
	bool above;    // true when a > a_c
};

class Bar {
public:
	
	Bar(double L_, double A_, double I_, double E_, double G_, double rho_, double kprime_)
		: L(L_), A(A_), I(I_), E(E_), G(G_), rho(rho_), kprime(kprime_) {}

	static Bar isotropic(double L, double A, double I, double E, double v, double rho, double kprime) {
		return Bar(L, A, I, E, E / (2.0 * (1.0 + v)), rho, kprime);
	} // For istropic materials (steel, aluminium, etc.) the shear modulus
     // is fixed by E and v.

	double get_length() const { return L; }
	double get_area() const { return A; }
	double get_inertia() const { return I; }
	double get_young_mod() const { return E; }
	double get_shear_mod() const { return G; }
	double get_rho() const { return rho; }
	double get_kprime() const { return kprime; }

	double get_s2() const { return L * L * A / I; }              // slenderness squared
	double get_upsilon2() const { return E / (kprime * G); }    // upsilon^2
	double get_wave_speed() const { return std::sqrt(E / rho); } // longitudinal wave speed c [m/s]

private:
	double L;      // Length [m]
	double A;      // Cross-sectional area [m^2]
	double I;      // Second moment of area [m^4]
	double E;      // Young's modulus [Pa]
	double G;      // Shear modulus [Pa]
	double rho;    // Volumetric density [kg/m^3]
	double kprime; // Shear factor [-]
};

// Shear factors k'
inline double kprime_circle(double v)          { return 6.0 * (1.0 + v) / (7.0 + 6.0 * v); }
inline double kprime_rectangle(double v)       { return 10.0 * (1.0 + v) / (12.0 + 11.0 * v); }
inline double kprime_thin_round_tube(double v) { return 2.0 * (1.0 + v) / (4.0 + 3.0 * v); }
inline double kprime_thin_square_tube(double v){ return 20.0 * (1.0 + v) / (48.0 + 39.0 * v); }
inline double kprime_hollow_circle(double v, double m) { // m = r_inner / r_outer
   const double q = (1.0 + m * m) * (1.0 + m * m);
   return 6.0 * (1.0 + v) * q / ((7.0 + 6.0 * v) * q + (20.0 + 12.0 * v) * m * m);
}

class Air {
public:
   Air(float rho_, float eta_) : rho(rho_), eta(eta_) {};
   float get_rho() const { return rho; };
   float get_eta() const { return eta; };
private:
   float rho = 1.2f;    // air density [kg/m^3]
   float eta = 1.5e-5f; // kinematic viscosity [m^2/s]
};

// Dispersion equations

Dispersion dispersion(double wbar, double s2, double u2);   // wave numbers at chart frequency wbar for s2 and upsilon2
double wbar_from_a(double a, double s2, double u2);         // inverse of the dispersion relation
Dispersion dispersion_at_a(double a, double s2, double u2); // dispersion evaluated at a known a
inline double critical_a(double s2, double u2) { return std::sqrt(s2 * (1.0+u2)/u2); } // s sqrt(1+1/u^2)
inline double critical_wbar(double s2, double u2) { return std::sqrt(s2/u2); }         // s / u

// Geometries and BC
enum class Base {FF,CC,HH,CF}; // four cases that need a frequency equation, rest are related to these 4
double freq_eq_below(Base base, double a, double b, double u2); // switch-case for the four freq eqs for a < ac
double freq_eq_above(Base base, double a, double b, double u2); // switch-case for the four freq eqs for ac > a
double freq_eq(Base base, double a, double s2, double u2); // freq eq as a function of the oscillating wave number a

// Basis functions at x in [0, 1]. Row = quantity (0: W, 1: W', 2: Psi, 3: Psi'), column = coefficient C1..C4.
// Below cutoff, sinh/cosh are replaced by e^{-bx}, e^{-b(1-x)}
using Mat4 = std::array<std::array<double,4>,4>;

Mat4 basis(double x, const Dispersion& d, double u2);
std::array<std::array<double, 4>,2> bc_rows(BoundaryConditions end, const Mat4& B);
Mat4 build_F(BoundaryConditions left, BoundaryConditions right, const Dispersion& d, double u2);

// Modal machinery
inline double det3(double m00, double m01, double m02, // 3x3 determinant
                   double m10, double m11, double m12,
                   double m20, double m21, double m22) {
   return m00 * (m11 * m22 - m12 * m21) - m01 * (m10 * m22 - m12 * m20) + m02 * (m10 * m21 - m11 * m20);
} 

// Determinant of the 3x3 minor of F with row r and column j removed.
inline double minor3(const Mat4& F, int r, int j) {
   int rows[3], cols[3];
   for (int i = 0, k = 0; i < 4; ++i) if (i != r) rows[k++] = i;
   for (int i = 0, k = 0; i < 4; ++i) if (i != j) cols[k++] = i;
   const auto& R0 = F[rows[0]]; const auto& R1 = F[rows[1]]; const auto& R2 = F[rows[2]];
   return det3(R0[cols[0]], R0[cols[1]], R0[cols[2]],
               R1[cols[0]], R1[cols[1]], R1[cols[2]],
               R2[cols[0]], R2[cols[1]], R2[cols[2]]);
}

inline double det4(const Mat4& F) {
   double d = 0.0;
   for (int j = 0; j < 4; ++j) d += ((j % 2) ? -1.0 : 1.0) * F[0][j] * minor3(F, 0, j);
   return d;
}

std::array<double,4> null_vector(const Mat4& F); // null vector of a near-singular 4x4 matrix from co factors of three of its rows. 
                                                 // The dropped row is chosen to give the largest vector, so no essential row is discarded
double residual(const Mat4& F, const std::array<double,4>& C); // Relative residual: max over rows of |row . C| / (max|row| max|C|); near zero at a true root
std::array<double,2> mode_eval(const std::array<double,4>& C, const Dispersion& d, double u2, double x); // W and Psi of a mode at x in [0,1]
std::vector<double> scan_roots(Base base, double s2, double u2, double wbar_max); // roots a of a base case frequency with wbar <= wbar_max
                                                                                  // (sign changes that are not true roots are dropped by their residual)



class BarModes {
public:
   // omega_max [rad/s]: every mode up to this angular frequency is found.
   BarModes(const Bar& bar_, BoundaryConditions left_, BoundaryConditions right_, double omega_max_);

   std::size_t count() const { return w.size(); }
   double omega(std::size_t n) const { return w[n]; }       // [rad/s]
   double wbar(std::size_t n) const { return w_bar[n]; }    // w L sqrt(rho/E)
   double get_a(std::size_t n) const { return a[n]; }
   double get_b(std::size_t n) const { return b[n]; }       // b below the cutoff, ~b above
   bool is_above(std::size_t n) const { return above[n]; }
   double get_residual(std::size_t n) const { return res[n]; }

   // Normalized mode shape at dimensionless position x = x*/L in [0, 1]: W = v/L, Psi = rotation [rad].
   double W(std::size_t n, double x) const   { return mode_eval(C[n], disp(n), u2, x)[0]; }
   double Psi(std::size_t n, double x) const { return mode_eval(C[n], disp(n), u2, x)[1]; }

   // Modal gain for a strike at x_strike and a pickup at x_pickup, both in metres from the left end.
   double gain(std::size_t n, double x_strike, double x_pickup) const {
      const double L = bar.get_length();
      return W(n, x_strike / L) * W(n, x_pickup / L);
   }

   double get_s2() const { return s2; }
   double get_upsilon2() const { return u2; }
   double get_wbar_c() const { return critical_wbar(s2, u2); }
   double get_a_c() const { return critical_a(s2, u2); }

private:
   Dispersion disp(std::size_t n) const { return {a[n], b[n], static_cast<bool>(above[n])}; }
   void add_mode(double wbar_n);

   Bar bar;
   BoundaryConditions left, right;
   double omega_max;
   double s2, u2, c;

   std::vector<double> a;     // switch to std::array for embedded
   std::vector<double> b;
   std::vector<char> above;
   std::vector<double> w_bar; // w * L * sqrt(rho/E)
   std::vector<double> w;     // [rad/s]
   std::vector<double> res;
   std::vector<std::array<double, 4>> C;
};

// ---- Phase 2: modal synthesis -----------------------------------------------------
//
// Each mode is a damped oscillator, pushed by the force F at the contact point x_c:
//     q_n'' + 2 zeta w_n q_n' + w_n^2 q_n = W_n(x_c) F(t) / m,     m = rho A L  (mass of the whole bar)
// The sound is the bar's displacement at the pickup x_p:
//     y = sum_n q_n W_n(x_p)   [m]
// Why m: with modes normalized so integral (W^2 + Psi^2/s^2) dx = 1, the "modal mass" of every mode
// works out to rho A L, the mass of the whole bar.
// Damping: loss factor eta, zeta = eta/2 for every mode. A mode's amplitude decays as e^(-zeta w_n t),
// so higher modes die out faster.
// Same recurrence as PlayString:  q[k+1] = 2R cos(w_d dt) q[k] - R^2 q[k-1] + b F,  R = e^(-zeta w_n dt)

class PlayBar {
public:
   // w_max [rad/s]: highest mode kept (also capped at the Nyquist limit pi/dt). x_listen in metres from the left end.
   PlayBar(const Bar& bar, BoundaryConditions left, BoundaryConditions right,
           double eta, float dt_, float x_listen, double w_max);

   std::size_t modes() const { return q.size(); }
   double frequency(std::size_t i) const { return m.omega(i); }   // [rad/s]
   double decay_time(std::size_t i) const { return tau[i]; }      // [s], amplitude falls by 1/e
   float timestep() const { return dt; }
   const BarModes& shapes() const { return m; }

   void set_contact(float x);                 // [m] from the left end
   float contact() const { return x_contact; }

   // Excitations add to whatever the bar is already doing (superposition).
   void strike(float x, float J);             // impulse J [N s] at x [m]
   void step(float F = 0.0f);                 // advance one sample with force F [N] at the contact point

   float output() const { return static_cast<float>(sum(phi_listen)); }  // displacement at the pickup [m]
   double contact_displacement() const { return sum(phi_contact); }

private:
   BarModes m;
   float dt;
   double L;                        // bar length [m]
   double mass;                     // rho A L [kg]
   float x_contact = -1.0f;         // < 0: no contact point yet
   std::vector<double> tau;         // decay time per mode [s]
   std::vector<double> q, q_prev;   // modal displacement now and one sample ago [m]
   std::vector<double> c1, c2, b;   // recurrence coefficients
   std::vector<double> kick;        // q[-1] per unit modal velocity, for strike()
   std::vector<double> phi_contact; // W_n at the contact point
   std::vector<double> phi_listen;  // W_n at the pickup

   double sum(const std::vector<double>& phi) const {
      double y = 0.0;
      for (std::size_t i = 0; i < q.size(); ++i) y += q[i] * phi[i];
      return y;
   }
};

// Free vibration for N samples.
inline std::vector<float> render(PlayBar& bar, std::size_t N) {
   std::vector<float> out(N);
   for (std::size_t k = 0; k < N; ++k) { bar.step(); out[k] = bar.output(); }
   return out;
}

}
