#include "check.hpp"
#include "audphys/bars.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <vector>

using namespace audphys::bars;

// A very slender bar (s = 1e4) behaves like an Euler-Bernoulli beam, whose chart frequencies are
//     wbar_n = (beta_n L)^2 / s
// with beta_n L the classical eigenvalues (Han, Benaroya & Wei 1999, Table 5).
static constexpr double S2 = 1e8;
static Bar slender_bar() {
	const double L = 1.0, A = 1e-4, I = A * L * L / S2;
	return Bar::isotropic(L, A, I, 2e11, 0.3, 7850.0, kprime_rectangle(0.3));
}
static double omega_for_wbar(const Bar& b, double wbar) { return wbar * b.get_wave_speed() / b.get_length(); }

static void check_euler_bernoulli(BoundaryConditions l, BoundaryConditions r, std::initializer_list<double> betaL) {
	const Bar b = slender_bar();
	const double s = std::sqrt(S2);
	const double top = *(betaL.end() - 1);
	const BarModes m(b, l, r, omega_for_wbar(b, 1.05 * top * top / s));
	CHECK(m.count() >= betaL.size());
	std::size_t i = 0;
	for (double bl : betaL) {
		if (i < m.count()) {
			CHECK_NEAR(m.wbar(i) * s, bl * bl, 1e-3);
			CHECK(m.get_residual(i) < 1e-6);
		}
		++i;
	}
}

TEST(bar_free_free_euler_bernoulli_limit) {
	check_euler_bernoulli(BoundaryConditions::Free, BoundaryConditions::Free, { 4.730040745, 7.853204624, 10.99560784 });
}

TEST(bar_clamped_free_euler_bernoulli_limit) {
	check_euler_bernoulli(BoundaryConditions::Clamped, BoundaryConditions::Free, { 1.875104069, 4.694091133, 7.854757438 });
}

TEST(bar_hinged_hinged_euler_bernoulli_limit) {
	const double pi = std::numbers::pi;
	check_euler_bernoulli(BoundaryConditions::Hinged, BoundaryConditions::Hinged, { pi, 2 * pi, 3 * pi });
}

TEST(bar_symmetry_reduction_free_sliding) {
	// Free-sliding = symmetric modes of a free-free beam twice as long: beta L = 2.365020, 5.497804
	check_euler_bernoulli(BoundaryConditions::Free, BoundaryConditions::Sliding, { 2.365020372, 5.497803919 });
}

TEST(bar_dispersion_inverse_is_consistent) {
	const double s2 = 400.0, u2 = 3.2;
	for (double wbar : { 0.5, 5.0, 25.0, 60.0 }) {  // below and above the cutoff s/u ~ 11.2
		const Dispersion d = dispersion(wbar, s2, u2);
		CHECK_NEAR(wbar_from_a(d.a, s2, u2), wbar, 1e-12);
	}
}

TEST(bar_modes_are_normalized) {
	const Bar b = slender_bar();
	const BarModes m(b, BoundaryConditions::Free, BoundaryConditions::Free, omega_for_wbar(b, 1e-2));
	for (std::size_t n = 0; n < m.count(); ++n) {
		const double norm = simpson([&](double x) {
			const double W = m.W(n, x), P = m.Psi(n, x);
			return W * W + P * P / S2;
		}, 0.0, 1.0, std::size_t(400));
		CHECK_NEAR(norm, 1.0, 1e-8);
	}
}

TEST(bar_hinged_hinged_has_shear_mode_at_cutoff) {
	// Found by the scipy FEM comparison: a thick hinged-hinged bar has a mode exactly at the cutoff,
	// W = 0 and Psi constant. s = 10 puts the cutoff below the 4th bending mode.
	const double L = 0.1, t = 0.1 / 10 * std::sqrt(12.0), w = 0.02;
	const Bar b = Bar::isotropic(L, w * t, w * t * t * t / 12, 2e11, 0.3, 7850.0, kprime_rectangle(0.3));
	const BarModes m(b, BoundaryConditions::Hinged, BoundaryConditions::Hinged, 4e5);
	std::size_t found = 0;
	for (std::size_t n = 0; n < m.count(); ++n) {
		if (!m.is_shear_only(n)) continue;
		++found;
		CHECK_NEAR(m.wbar(n), m.get_wbar_c(), 1e-14);
		CHECK(m.W(n, 0.3) == 0.0);
		CHECK_NEAR(m.Psi(n, 0.3), std::sqrt(m.get_s2()), 1e-14);
	}
	CHECK(found == 1);
	// Sliding-sliding shares hinged-hinged's frequencies but cannot have it (Psi = 0 at the ends)
	const BarModes ss(b, BoundaryConditions::Sliding, BoundaryConditions::Sliding, 4e5);
	for (std::size_t n = 0; n < ss.count(); ++n) CHECK(!ss.is_shear_only(n));
}

TEST(bar_static_compliance) {
	// Cantilever, tip load: L^3 / 3EI (bending) + L / k'GA (shear)
	const double L = 0.1, w = 0.02, t = 0.01;
	const Bar b = Bar::isotropic(L, w * t, w * t * t * t / 12, 2e11, 0.3, 7850.0, kprime_rectangle(0.3));
	const double EI = b.get_young_mod() * b.get_inertia(), kGA = b.get_kprime() * b.get_shear_mod() * b.get_area();
	CHECK_NEAR(static_compliance(b, BoundaryConditions::Clamped, BoundaryConditions::Free, L, L), L * L * L / (3 * EI) + L / kGA, 1e-12);
	// Simply supported, centre load: L^3 / 48EI + L / 4k'GA
	CHECK_NEAR(static_compliance(b, BoundaryConditions::Hinged, BoundaryConditions::Hinged, L / 2, L / 2), L * L * L / (48 * EI) + L / (4 * kGA), 1e-12);
	// Reciprocity: G(x, xi) = G(xi, x)
	CHECK_NEAR(static_compliance(b, BoundaryConditions::Clamped, BoundaryConditions::Hinged, 0.03, 0.07),
	           static_compliance(b, BoundaryConditions::Clamped, BoundaryConditions::Hinged, 0.07, 0.03), 1e-12);
	CHECK_THROWS(static_compliance(b, BoundaryConditions::Free, BoundaryConditions::Free, 0.03, 0.07));
}

TEST(bar_modes_sum_to_static_compliance) {
	// The modal sum must converge to the statics: ties W normalization, modal mass rho A L and the
	// frequencies to an independent calculation, thick bar (s = 10) included
	for (double t : { 0.002, 0.1 / 10 * std::sqrt(12.0) }) {
		const double L = 0.1, w = 0.02;
		const Bar b = Bar::isotropic(L, w * t, w * t * t * t / 12, 2e11, 0.3, 7850.0, kprime_rectangle(0.3));
		for (auto [l, r] : { std::pair{ BoundaryConditions::Clamped, BoundaryConditions::Free },
		                     std::pair{ BoundaryConditions::Hinged, BoundaryConditions::Hinged },
		                     std::pair{ BoundaryConditions::Clamped, BoundaryConditions::Sliding } }) {
			const BarModes modes(b, l, r, 2e4 * b.get_wave_speed() / L);
			const auto m = modal_model(modes, 0.0);
			CHECK(m.has_static_compliance());
			double sum = 0.0;
			for (std::size_t n = 0; n < m.count(); ++n)
				sum += m.shape(n, { 0.03 }) * m.shape(n, { 0.08 }) / (m.modal_mass(n) * m.omega(n) * m.omega(n));
			CHECK_NEAR(sum, m.static_compliance({ 0.03 }, { 0.08 }), 2e-3);
		}
	}
	const auto ff = modal_model(BarModes(slender_bar(), BoundaryConditions::Free, BoundaryConditions::Free, 1e5), 0.0);
	CHECK(!ff.has_static_compliance());
}

static Bar thick_bar(double s) {
	const double L = 0.1, w = 0.02, t = L / s * std::sqrt(12.0);
	return Bar::isotropic(L, w * t, w * t * t * t / 12, 2e11, 0.3, 7850.0, kprime_rectangle(0.3));
}

TEST(bar_rejects_bad_input) {
	CHECK_THROWS(Bar(0.0, 1e-4, 1e-10, 2e11, 8e10, 7850.0, 0.85));
	CHECK_THROWS(Bar(1.0, 1e-4, -1e-10, 2e11, 8e10, 7850.0, 0.85));
	CHECK_THROWS(Bar(1.0, 1e-4, 1e-10, 2e11, 8e10, 7850.0, 0.0));
	CHECK_THROWS(Bar::isotropic(1.0, 1e-4, 1e-10, 2e11, 0.5, 7850.0, 0.85));
	CHECK_THROWS(Bar::isotropic(1.0, 1e-4, 1e-10, 2e11, -1.0, 7850.0, 0.85));
}

TEST(bar_hinged_hinged_thick_matches_exact_spectrum) {
	const double pi = std::numbers::pi, wbar_max = 60.0;
	for (double s : { 10.0, 21.7, 24.0, 28.9 }) {
		const Bar b = thick_bar(s);
		const double s2 = b.get_s2(), u2 = b.get_upsilon2();
		std::vector<double> expected;
		for (int n = 1; n < 200; ++n) {
			const double wb = wbar_from_a(n * pi, s2, u2);
			if (wb <= wbar_max) expected.push_back(wb);
		}
		const double wc = critical_wbar(s2, u2);
		if (wc <= wbar_max) expected.push_back(wc);
		for (int n = 1; n < 200; ++n) {
			auto f = [&](double wb) { const Dispersion d = dispersion(wb, s2, u2); return (d.above ? d.b : -d.b) - n * pi; };
			const double lo = wc * (1.0 + 1e-12);
			if (f(lo) > 0.0 || f(wbar_max) < 0.0) continue;
			expected.push_back(brent(f, lo, wbar_max, 1e-13, std::size_t(200)));
		}
		std::sort(expected.begin(), expected.end());
		const BarModes m(b, BoundaryConditions::Hinged, BoundaryConditions::Hinged, wbar_max * b.get_wave_speed() / b.get_length());
		CHECK(m.count() == expected.size());
		for (std::size_t n = 0; n < std::min(m.count(), expected.size()); ++n) CHECK_NEAR(m.wbar(n), expected[n], 1e-9);
	}
}

TEST(bar_close_mode_pairs_are_found) {
	using BC = BoundaryConditions;
	const double s = 4.8, wbar_max = 60.0;
	const Bar b = thick_bar(s);
	const double s2 = b.get_s2(), u2 = b.get_upsilon2();
	for (auto [base, end] : { std::pair{ Base::FF, BC::Free }, std::pair{ Base::CC, BC::Clamped } }) {
		auto f = [&](double a) { return freq_eq(base, a, s2, u2); };
		const double a_max = dispersion(wbar_max, s2, u2).a, a_c = critical_a(s2, u2);
		std::size_t reference = 0;
		for (auto [lo, hi] : { std::pair{ 1e-3, std::min(a_max, a_c * (1 - 1e-9)) }, std::pair{ a_c * (1 + 1e-9), a_max } }) {
			if (hi <= lo) continue;
			for (const auto& [x0, x1] : bracket_finder(f, lo, hi, int(std::ceil((hi - lo) / 1e-4)))) {
				const double r = (x0 == x1) ? x0 : brent(f, x0, x1, 1e-13, std::size_t(200));
				const Mat4 F = build_F(end, end, dispersion_at_a(r, s2, u2), u2);
				if (residual(F, null_vector(F)) < 1e-6) ++reference;
			}
		}
		const BarModes m(b, end, end, wbar_max * b.get_wave_speed() / b.get_length());
		CHECK(reference == 52);
		CHECK(m.count() == reference);
	}
}

// A bar of another wood, scaled by same_pitch_scale, keeps every frequency
TEST(bars_same_pitch_scale) {
	using namespace audphys;
	const double nu = 0.3, k = bars::same_pitch_scale(2e10, 1050.0, 1.17e10, 745.0);
	auto make = [&](double E, double rho, double s) {
		const double b = 0.05 * s, h = 0.02 * s;
		return bars::BarModes(bars::Bar::isotropic(0.3 * s, b * h, b * h * h * h / 12.0, E, nu, rho, 5.0 / 6.0), bars::BoundaryConditions::Free, bars::BoundaryConditions::Free, 6e4);
	};
	const auto a = make(2e10, 1050.0, 1.0), b = make(1.17e10, 745.0, k);
	CHECK(a.count() >= 3 && k < 1.0);
	for (std::size_t n = 0; n < 3; ++n) CHECK_NEAR(b.omega(n), a.omega(n), 1e-9);
}
