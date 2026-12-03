#pragma once
// ---- Special functions ------------------------------------------------------------------------
//
// The solutions of the wave equation in round geometries, needed across the library:
//   membranes  J_v (shapes), zeros of J_m (frequencies)
//   plates     J_v and I_v (bending waves have an oscillating and an evanescent part)
//   radiation  J_1 and the Struve function H_1 (impedance of a baffled piston)
//   cylinders  Y_v, K_v (outgoing / evanescent waves)
//
// Accuracy (checked against scipy.special by verification/verify_scipy.py): about 1e-12 relative,
// measured against the function's envelope where it oscillates.

#include <cstddef>
#include <vector>

namespace audphys::special {

// Bessel function of the first kind, J_v(x) = (x/2)^v sum_k (-x^2/4)^k / (k! Gamma(v+k+1)).
// Negative x needs integer v (NaN otherwise).
double bessel(double v, double x);
// Bessel function of the second kind (Neumann), Y_v(x) = (J_v(x) cos(v pi) - J_{-v}(x)) / sin(v pi),
// limit taken for integer v. Defined for x > 0: -inf at x = 0, NaN for x < 0.
double neumann(double v, double x);
// First `count` positive zeros of J_m, in increasing order
std::vector<double> bessel_zeros(std::size_t m, std::size_t count);

// Modified Bessel function of the first kind, I_v(x) = (x/2)^v sum_k (x^2/4)^k / (k! Gamma(v+k+1)).
// Grows like e^x: overflows past x ~ 700, so use the scaled form there.
double bessel_i(double v, double x);
double bessel_i_scaled(double v, double x);   // e^{-|x|} I_v(x)
// Modified Bessel function of the second kind (Macdonald), decays like e^-x. Defined for x > 0.
double bessel_k(double v, double x);
double bessel_k_scaled(double v, double x);   // e^{x} K_v(x)

// Struve function H_n of integer order n >= 0
double struve_h(int n, double x);

} // namespace audphys::special
