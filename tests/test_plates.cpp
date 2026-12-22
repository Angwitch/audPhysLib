#include "check.hpp"
#include "audphys/plates.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <tuple>
#include <vector>

using namespace audphys;
using namespace audphys::plates;
static const double PI = std::numbers::pi;

static const Plate steel(7700.0, 0.28, 19.5e10, 0.002);

static std::vector<double> sorted_lambdas(const CircularPlate& p, double lmax) {
	std::vector<double> all;
	for (std::size_t m = 0; m < 8; ++m) for (double l : p.lambdas(m, lmax)) all.push_back(l);
	std::sort(all.begin(), all.end());
	return all;
}

TEST(plate_longitudinal_speed) {
	CHECK_NEAR(steel.long_wave_speed(), std::sqrt(19.5e10 / (7700.0 * (1.0 - 0.28 * 0.28))), 1e-14);
}

TEST(plate_frequency_matches_bending_stiffness) {
	const double k = 50.0;
	CHECK_NEAR(steel.frequency(k), k * k * std::sqrt(steel.bending_stiffness() / (7700.0 * 0.002)), 1e-12);
	CHECK_NEAR(steel.bending_wave_speed(steel.frequency(k)), steel.frequency(k) / k, 1e-12);
}

// Leissa, "Vibration of Plates" (NASA SP-160), Table 2.1 and its companions, lambda = k a
TEST(circular_plate_clamped_matches_leissa) {
	const auto l = sorted_lambdas(CircularPlate(steel, 0.1, BoundaryCondition::Clamped), 7.5);
	const double leissa[] = { 3.196, 4.611, 5.906, 6.306, 7.144 };
	for (int i = 0; i < 5; ++i) CHECK_NEAR(l[std::size_t(i)], leissa[i], 2e-4);
	// Kinsler's f01 = 0.4694 c_p h / a^2
	const CircularPlate p(steel, 0.1);
	CHECK_NEAR(p.frequency(0, 1), 2 * PI * 0.4694 * steel.long_wave_speed() * 0.002 / 0.01, 2e-4);
}

TEST(circular_plate_simply_supported_matches_leissa) {
	// Leissa's simply supported values are for Poisson's ratio ~1/3 (at 0.3 the fundamental is 1% lower)
	const Plate p3(7850.0, 1.0 / 3.0, 2e11, 0.002);
	const auto l = sorted_lambdas(CircularPlate(p3, 0.1, BoundaryCondition::SimplySupported), 6.0);
	const double leissa_l2[] = { 4.977, 13.94, 25.65, 29.76 };
	for (int i = 0; i < 4; ++i) CHECK_NEAR(l[std::size_t(i)] * l[std::size_t(i)], leissa_l2[i], 2e-3);
}

TEST(circular_plate_free_close_to_leissa) {
	// Leissa's free-plate table (Poisson 0.33) is quoted to 3-4 figures and differs from the exact roots of
	// its own frequency equation by up to 0.4%; verification/verify_scipy.py checks the roots
	// independently and by the Rayleigh quotient.
	const Plate p33(7850.0, 0.33, 2e11, 0.002);
	const auto l = sorted_lambdas(CircularPlate(p33, 0.1, BoundaryCondition::Free), 4.8);
	const double leissa[] = { 2.29, 3.01, 3.50, 4.53, 4.65 };
	for (int i = 0; i < 5; ++i) CHECK_NEAR(l[std::size_t(i)], leissa[i], 4e-3);
}

TEST(circular_plate_shapes_meet_their_edge) {
	const double a = 0.1, h = 1e-6;
	for (auto bc : { BoundaryCondition::Clamped, BoundaryCondition::SimplySupported }) {
		const CircularPlate p(steel, a, bc);
		for (std::size_t m : { 0, 1, 3 }) {
			const double l = p.lambda(m, 2);
			CHECK_ABS(p.radial_shape(m, l, a), 0.0, 1e-9);                       // W(a) = 0
			if (bc == BoundaryCondition::Clamped)
				CHECK_ABS((p.radial_shape(m, l, a + h) - p.radial_shape(m, l, a - h)) / (2 * h) * a, 0.0, 1e-6);  // W'(a) = 0 (central difference)
		}
	}
}

TEST(clamped_plate_modes_sum_to_its_greens_function) {
	// sum_n phi_n(p) phi_n(q) / (m_n w_n^2) must converge to the static compliance; this ties the mode
	// shapes, modal masses and frequencies to an independent closed form (and Kinsler's / Timoshenko's
	// centre deflection a^2 / 16 pi D)
	const double a = 0.1;
	const CircularPlate p(steel, a, BoundaryCondition::Clamped);
	const double D = steel.bending_stiffness();
	const auto model = modal_model(p, p.frequency(0, 1) * 600.0, 0.0);
	CHECK_NEAR(model.static_compliance({}, {}), a * a / (16.0 * PI * D), 1e-12);
	for (auto [px, qx, qy] : { std::tuple{ 0.0, 0.0, 0.0 }, std::tuple{ 0.03, 0.05, 0.02 }, std::tuple{ 0.07, -0.02, 0.06 } }) {
		const Point P{ px, 0.0 }, Q{ qx, qy };
		double sum = 0.0;
		for (std::size_t n = 0; n < model.count(); ++n)
			sum += model.shape(n, P) * model.shape(n, Q) / (model.modal_mass(n) * model.omega(n) * model.omega(n));
		CHECK_NEAR(sum, model.static_compliance(P, Q), 3e-3);
	}
}

TEST(rectangular_plate) {
	// Simply supported square plate, centre point load: deflection 0.01160 P a^2 / D (Timoshenko &
	// Woinowsky-Krieger, Table 23)
	const double a = 0.3;
	const RectangularPlate sq(steel, a, a);
	const double D = steel.bending_stiffness();
	CHECK_NEAR(sq.frequency(1, 1), 2.0 * PI * PI / (a * a) * std::sqrt(D / (7700.0 * 0.002)), 1e-12);
	const auto model = modal_model(sq, sq.frequency(5, 5), 0.0);
	const Point c{ a / 2, a / 2 };
	CHECK_NEAR(model.static_compliance(c, c), 0.01160 * a * a / D, 1e-3);
	CHECK_NEAR(model.modal_mass(0), 7700.0 * 0.002 * a * a / 4.0, 1e-12);
}

TEST(chladni_law) {
	CHECK_NEAR(chladni(10.0, 2.0, 2, 1), 160.0, 1e-14);
}

TEST(elliptical_plate_reduces_to_circle) {
	const double a = 0.1;
	const double ellipse = EllipticalPlate(steel, a, a).frequency();
	CHECK_NEAR(ellipse, 2.0 * PI * 0.4694 * steel.long_wave_speed() * 0.002 / (a * a), 0.015);
	CHECK(EllipticalPlate(steel, a, 0.5 * a).frequency() > ellipse);
}

TEST(simply_supported_plate_modes_sum_to_its_greens_function) {
	const double a = 0.1, nu = steel.get_poisson(), D = steel.bending_stiffness();
	const CircularPlate p(steel, a, BoundaryCondition::SimplySupported);
	const auto model = modal_model(p, p.frequency(0, 1) * 600.0, 0.0);
	CHECK(model.has_static_compliance());
	CHECK_NEAR(model.static_compliance({}, {}), a * a / (16.0 * PI * D) * (3.0 + nu) / (1.0 + nu), 1e-12);
	CHECK_NEAR(model.static_compliance({ 0.03, 0.01 }, { -0.05, 0.04 }), model.static_compliance({ -0.05, 0.04 }, { 0.03, 0.01 }), 1e-12);
	for (auto [px, qx, qy] : { std::tuple{ 0.0, 0.0, 0.0 }, std::tuple{ 0.03, 0.05, 0.02 }, std::tuple{ 0.07, -0.02, 0.06 }, std::tuple{ 0.09, 0.088, 0.01 } }) {
		const Point P{ px, 0.0 }, Q{ qx, qy };
		double sum = 0.0;
		for (std::size_t n = 0; n < model.count(); ++n)
			sum += model.shape(n, P) * model.shape(n, Q) / (model.modal_mass(n) * model.omega(n) * model.omega(n));
		CHECK_NEAR(sum, model.static_compliance(P, Q), 3e-3);
	}
}

TEST(rectangular_plate_static_compliance_matches_double_series) {
	const double lx = 0.5, ly = 0.2;
	const RectangularPlate pl(steel, lx, ly);
	const auto model = modal_model(pl, pl.frequency(2, 2), 0.0);
	const double mm = 7700.0 * 0.002 * lx * ly / 4.0;
	for (auto [px, py, qx, qy] : { std::tuple{ 0.2, 0.3, 0.7, 0.6 }, std::tuple{ 0.33, 0.33, 0.33, 0.34 }, std::tuple{ 0.02, 0.5, 0.98, 0.5 } }) {
		const Point P{ px * lx, py * ly }, Q{ qx * lx, qy * ly };
		const int N = 1500;
		std::vector<double> sx(N + 1), sy(N + 1);
		for (int k = 1; k <= N; ++k) {
			sx[std::size_t(k)] = std::sin(k * PI * P.x / lx) * std::sin(k * PI * Q.x / lx);
			sy[std::size_t(k)] = std::sin(k * PI * P.y / ly) * std::sin(k * PI * Q.y / ly);
		}
		double ref = 0.0;
		for (int m = 1; m <= N; ++m)
			for (int n = 1; n <= N; ++n) {
				const double w = pl.frequency(std::size_t(m), std::size_t(n));
				ref += sx[std::size_t(m)] * sy[std::size_t(n)] / (mm * w * w);
			}
		CHECK_NEAR(model.static_compliance(P, Q), ref, 1e-5);
	}
}

// The scaling rules against plates worked out from scratch
TEST(plate_scaling) {
	const Plate a(420.0, 0.3, 12e9, 0.0025), b(370.0, 0.3, 7.7e9, 0.003);
	const RectangularPlate pa(a, 0.4, 0.3), pb(b, 0.4, 0.3);
	CHECK_NEAR(pb.frequency(2, 1) / pa.frequency(2, 1), frequency_ratio(a, b), 1e-12);
	const auto ma = modal_model(pa, pa.frequency(3, 3), 0.0), mb = modal_model(pb, pb.frequency(3, 3), 0.0);
	CHECK_NEAR(mb.modal_mass(0) / ma.modal_mass(0), mass_ratio(a, b), 1e-12);
	const Point p{ 0.1, 0.1 }, q{ 0.25, 0.2 };
	CHECK_NEAR(mb.static_compliance(p, q) / ma.static_compliance(p, q), compliance_ratio(a, b), 1e-9);
}
