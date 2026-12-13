#include "check.hpp"
#include "audphys/membranes.hpp"
#include "audphys/tools.hpp"

#include <cmath>
#include <numbers>

using namespace audphys::membranes;

// Reference values: Abramowitz & Stegun tables (also scipy.special)
TEST(bessel_first_kind_values) {
	CHECK_NEAR(bessel(0.0, 1.0), 0.7651976865579666, 1e-12);
	CHECK_NEAR(bessel(1.0, 2.5), 0.4970941024642741, 1e-12);
	CHECK_NEAR(bessel(5.0, 10.0), -0.2340615281867936, 1e-11);
	CHECK_NEAR(bessel(0.0, 40.0), 0.0073668905842372906, 1e-9);  // asymptotic branch (x > 25)
	CHECK_NEAR(bessel(4.0, 26.0), 0.1458725125620286, 1e-8);
	CHECK_NEAR(neumann(3.0, 60.0), -0.09482271816300825, 1e-9);
	CHECK_NEAR(bessel(1.0, -2.5), -0.4970941024642741, 1e-12);  // J_1 is odd
	CHECK_NEAR(bessel(-1.0, 2.5), -0.4970941024642741, 1e-12);  // J_{-n} = (-1)^n J_n
}

TEST(bessel_half_order_closed_forms) {
	// J_{1/2}(x) = sqrt(2/(pi x)) sin x,  Y_{1/2}(x) = -sqrt(2/(pi x)) cos x
	for (double x : { 0.3, 1.7, 4.0, 12.0 }) {
		const double s = std::sqrt(2.0 / (std::numbers::pi * x));
		CHECK_NEAR(bessel(0.5, x), s * std::sin(x), 1e-11);
		CHECK_NEAR(neumann(0.5, x), -s * std::cos(x), 1e-11);
	}
}

TEST(neumann_values) {
	CHECK_NEAR(neumann(0.0, 1.0), 0.08825696421567696, 1e-11);
	CHECK_NEAR(neumann(1.0, 3.0), 0.3246744247918000, 1e-11);
	CHECK_NEAR(neumann(2.0, 0.5), -5.441370837174266, 1e-11);
	CHECK_NEAR(neumann(-1.0, 3.0), -0.3246744247918000, 1e-11);  // Y_{-n} = (-1)^n Y_n
	// Y_{-5/2}(x) = J_{5/2}(x) exactly; roundoff in cos(2.5 pi) once made this wrong by 1e4 at small x
	CHECK_NEAR(neumann(-2.5, 0.01), bessel(2.5, 0.01), 1e-12);
	CHECK(std::isinf(neumann(0.0, 0.0)));
	CHECK(std::isnan(neumann(0.0, -1.0)));
}

TEST(bessel_zeros_known) {
	const auto j0 = bessel_zeros(0, 3);
	CHECK_NEAR(j0[0], 2.404825557695773, 1e-12);
	CHECK_NEAR(j0[1], 5.520078110286311, 1e-12);
	CHECK_NEAR(j0[2], 8.653727912911013, 1e-12);
	CHECK_NEAR(bessel_zeros(1, 1)[0], 3.831705970207512, 1e-12);
	CHECK_NEAR(bessel_zeros(2, 1)[0], 5.135622301840683, 1e-12);
}

TEST(circular_membrane_frequencies_and_degeneracy) {
	const CircularMembrane drum(0.3f, 2000.0f, 0.26f);
	const double c = std::sqrt(2000.0 / 0.26);
	CHECK_NEAR(drum.mode_frequencies(0, 1), 2.404825557695773 / 0.3 * c, 1e-6);
	CHECK(std::isnan(drum.mode_frequencies(0, 0)));
	CHECK(drum.degeneracy(0, 1) == 1);
	CHECK(drum.degeneracy(1, 1) == 2);
}

TEST(rectangular_membrane_frequency) {
	// w_11 of a square membrane = pi c sqrt(2) / L
	const RectangularMembrane m(0.5f, 0.5f, 100.0f, 0.1f);
	CHECK_NEAR(m.mode_frequencies(1, 1), std::numbers::pi * std::sqrt(1000.0) * std::sqrt(2.0) / 0.5, 1e-6);
	CHECK(std::isnan(RectangularMembrane(0.5f, 0.4f, 1.0f, 1.0f).mode_shape(1, 2, 0.1f, 0.1f, 0.0f, 0.5f)));
}

TEST(circular_membrane_modal_model) {
	// Frequencies j_mn c / a, both partners of every m >= 1 pair, and modal masses equal to
	// sigma * integral of phi^2 over the disc (checked by Gauss-Legendre in r and theta)
	const double a = 0.3, T = 2000.0, sigma = 0.26, c = std::sqrt(T / sigma);
	const CircularMembrane drum(a, T, sigma);
	const double w_max = 7.1 / a * c;  // j up to 7.1: (0,1) (1,1) (2,1) (0,2) (3,1) (1,2) -> 1 + 2+2+1+2+2 = 10 modes
	const auto m = modal_model(drum, w_max, 0.0);
	CHECK(m.count() == 10);
	for (std::size_t n = 0; n < m.count(); ++n) {
		const double integral = gauss_legendre([&](double r) {
			return r * gauss_legendre([&](double th) {
				const double s = m.shape(n, { r * std::cos(th), r * std::sin(th) });
				return s * s;
			}, 0.0, 2.0 * std::numbers::pi, 40);
		}, 0.0, a, 40);
		CHECK_NEAR(m.modal_mass(n), sigma * integral, 1e-10);
	}
	CHECK_NEAR(m.omega(0), 2.404825557695773 / a * c, 1e-12);
}

TEST(rectangular_membrane_modal_model) {
	const RectangularMembrane mem(0.5f, 0.4f, 100.0f, 0.1f);
	const auto m = modal_model(mem, mem.mode_frequencies(2, 2), 0.01);
	for (std::size_t n = 0; n < m.count(); ++n) {
		CHECK(m.omega(n) <= mem.mode_frequencies(2, 2) * (1 + 1e-6));
		CHECK_NEAR(m.modal_mass(n), 0.1 * 0.5 * 0.4 / 4.0, 1e-6);
		CHECK_NEAR(m.decay_rate(n), 0.005 * m.omega(n), 1e-12);
	}
	CHECK(m.shape(0, { -0.1, 0.2 }) == 0.0);  // off the membrane
}

TEST(membranes_reject_bad_input) {
	CHECK_THROWS(RectangularMembrane(0.0, 0.3, 100.0, 0.2));
	CHECK_THROWS(RectangularMembrane(0.3, 0.3, -100.0, 0.2));
	CHECK_THROWS(CircularMembrane(0.3, 100.0, 0.0));
	CHECK_THROWS(CircularMembrane(-0.3, 100.0, 0.2));
}

TEST(square_membrane_degenerate_shape_accepts_rounded_sides) {
	const RectangularMembrane sq(0.3, 3 * 0.1, 100.0, 0.2);
	CHECK(std::isfinite(sq.mode_shape(1, 2, 0.1, 0.2, 0.0, 0.6)));
	CHECK(std::isnan(RectangularMembrane(0.3, 0.31, 100.0, 0.2).mode_shape(1, 2, 0.1, 0.2, 0.0, 0.6)));
}

TEST(air_loaded_light_membrane_keeps_every_mode) {
	const double PI = std::numbers::pi, a = 0.32;
	const CircularMembrane head(a, 2000.0, 0.02);
	const audphys::Air air;
	const double kettle = 1.2 * PI * a * a * a;
	for (double fmax : { 150.0, 500.0, 1000.0 }) {
		const double wmax = 2 * PI * fmax;
		const auto modes = air_loaded_modes(head, air, wmax, 1e-3, kettle, 2);
		std::size_t below = 0;
		for (const auto& md : air_loaded_modes(head, air, 3 * wmax, 1e-3, kettle, 2)) if (md.omega <= wmax) ++below;
		CHECK(below > 0);
		CHECK(modes.size() == below);
		for (const auto& md : modes) CHECK(md.omega <= wmax);
	}
}
