#include "check.hpp"
#include "audphys/special.hpp"
#include "audphys/tools.hpp"

#include <cmath>
#include <numbers>

using namespace audphys::special;
static const double PI = std::numbers::pi;

// Reference values from scipy.special
TEST(modified_bessel_values) {
	CHECK_NEAR(bessel_i(0.0, 1.0), 1.2660658777520084, 1e-13);
	CHECK_NEAR(bessel_i(1.0, 2.5), 2.5167162452887006, 1e-13);
	CHECK_NEAR(bessel_i(2.5, 0.7), 0.02258060601918936, 1e-13);
	CHECK_NEAR(bessel_i(-1.3, 2.0), 1.2079888436539497, 1e-13);  // negative non-integer order
	CHECK_NEAR(bessel_k(0.0, 1.0), 0.42102443824070834, 1e-13);
	CHECK_NEAR(bessel_k(1.0, 3.0), 0.040156431128194184, 1e-13);
	CHECK_NEAR(bessel_k(0.3, 15.0), 9.848118041138284e-08, 1e-13);
	// Scaled forms stay finite where e^x overflows
	CHECK_NEAR(bessel_i_scaled(0.0, 800.0), 0.014106945005869183, 1e-13);
	CHECK_NEAR(bessel_k_scaled(1.0, 800.0), 0.04433210911141211, 1e-13);
	CHECK(std::isinf(bessel_i(0.0, 800.0)));
}

TEST(modified_bessel_half_order_closed_forms) {
	// I_{1/2}(x) = sqrt(2/(pi x)) sinh x,  K_{1/2}(x) = sqrt(pi/(2x)) e^-x
	for (double x : { 0.05, 1.0, 1.99, 2.01, 7.5, 30.0 }) {
		CHECK_NEAR(bessel_i(0.5, x), std::sqrt(2.0 / (PI * x)) * std::sinh(x), 1e-13);
		CHECK_NEAR(bessel_k(0.5, x), std::sqrt(PI / (2.0 * x)) * std::exp(-x), 1e-13);
	}
}

TEST(modified_bessel_wronskian) {
	// I_v(x) K_{v+1}(x) + I_{v+1}(x) K_v(x) = 1/x holds exactly for every v, x. The scaled forms
	// satisfy it too, since e^-x and e^x cancel.
	for (double v : { 0.0, 0.25, 1.0, 3.7, 12.0 })
		for (double x : { 0.01, 0.9, 2.0, 2.5, 40.0, 900.0 }) {
			const double lhs = bessel_i_scaled(v, x) * bessel_k_scaled(v + 1, x)
			                 + bessel_i_scaled(v + 1, x) * bessel_k_scaled(v, x);
			CHECK_NEAR(lhs, 1.0 / x, 1e-12);
		}
}

TEST(modified_bessel_special_points) {
	CHECK(bessel_i(0.0, 0.0) == 1.0);
	CHECK(bessel_i(2.0, 0.0) == 0.0);
	CHECK(std::isinf(bessel_k(0.0, 0.0)));
	CHECK(std::isnan(bessel_k(0.0, -1.0)));
	CHECK_NEAR(bessel_i(3.0, -1.5), -bessel_i(3.0, 1.5), 1e-15);  // I_n(-x) = (-1)^n I_n(x)
}

TEST(struve_values) {
	CHECK_NEAR(struve_h(0, 1.0), 0.5686566270482881, 1e-13);      // series
	CHECK_NEAR(struve_h(1, 1.0), 0.19845733620194442, 1e-13);
	CHECK_NEAR(struve_h(1, 10.0), 0.8918324920945379, 1e-12);     // integral
	CHECK_NEAR(struve_h(0, 25.0), -0.10182482016001514, 1e-11);
	CHECK_NEAR(struve_h(3, 50.0), 106.38072657482773, 1e-12);
	CHECK_NEAR(struve_h(1, 100.0), 0.6163111032720133, 1e-12);    // asymptotic
	CHECK_NEAR(struve_h(1, -2.0), struve_h(1, 2.0), 1e-15);       // H_1 is even
	CHECK_NEAR(struve_h(0, -2.0), -struve_h(0, 2.0), 1e-15);      // H_0 is odd
}

TEST(struve_recurrence_across_regimes) {
	// H_{n-1}(x) + H_{n+1}(x) = (2n/x) H_n(x) + (x/2)^n / (sqrt(pi) Gamma(n + 3/2)), for every x.
	// Checked on both sides of each switch between series, integral and asymptotic form.
	for (int n : { 1, 2 })
		for (double x : { 0.5, 5.99, 6.01, 20.0, 39.0, 41.0, 49.0, 150.0 }) {
			const double lhs = struve_h(n - 1, x) + struve_h(n + 1, x);
			const double rhs = 2.0 * n / x * struve_h(n, x) + std::pow(0.5 * x, n) / (std::sqrt(PI) * std::tgamma(n + 1.5));
			CHECK_NEAR(lhs, rhs, 1e-11);
		}
}

TEST(gauss_legendre_exactness) {
	std::vector<double> x, w;
	for (std::size_t n : { 1, 2, 5, 20, 64 }) {
		gauss_legendre_nodes(n, x, w);
		double sw = 0.0;
		for (double wi : w) sw += wi;
		CHECK_NEAR(sw, 2.0, 1e-14);
		// exact for x^(2n-2) and x^(2n-1): int_{-1}^{1} x^(2n-2) dx = 2 / (2n - 1)
		const double p = 2.0 * n - 2.0;
		CHECK_NEAR(gauss_legendre([&](double t) { return std::pow(t, p); }, -1.0, 1.0, n), 2.0 / (p + 1.0), 1e-13);
		CHECK_ABS(gauss_legendre([&](double t) { return std::pow(t, p + 1.0); }, -1.0, 1.0, n), 0.0, 1e-14);
	}
	CHECK_NEAR(gauss_legendre([](double t) { return std::exp(t); }, 0.0, 1.0, 10), std::exp(1.0) - 1.0, 1e-15);
}
