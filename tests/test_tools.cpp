#include "check.hpp"
#include "audphys/tools.hpp"

#include <cmath>
#include <limits>
#include <numbers>
#include <vector>

// Simpson's rule is exact for polynomials up to degree 3
TEST(simpson_exact_for_cubics) {
	auto f = [](double x) { return 4.0 * x * x * x - 3.0 * x * x + 2.0 * x - 1.0; };
	// integral over [0, 2] = x^4 - x^3 + x^2 - x  at 2  = 16 - 8 + 4 - 2 = 10
	CHECK_NEAR(simpson(f, 0.0, 2.0, std::size_t(1)), 10.0, 1e-14);
	CHECK_NEAR(simpson(f, 0.0, 2.0, std::size_t(7)), 10.0, 1e-14);
}

TEST(simpson_converges_for_smooth_functions) {
	auto f = [](double x) { return std::sin(x); };
	CHECK_NEAR(simpson(f, 0.0, std::numbers::pi, std::size_t(100)), 2.0, 1e-8);
}

TEST(brent_finds_known_roots) {
	auto f = [](double x) { return std::cos(x); };
	CHECK_NEAR(brent(f, 1.0, 2.0, 1e-14, std::size_t(100)), std::numbers::pi / 2.0, 1e-13);
	auto g = [](double x) { return x * x * x - 2.0; };
	CHECK_NEAR(brent(g, 0.0, 2.0, 1e-14, std::size_t(100)), std::cbrt(2.0), 1e-13);
	CHECK_THROWS(brent(g, 2.0, 3.0, 1e-14, std::size_t(100)));  // no sign change
}

TEST(bracket_finder_brackets_every_root) {
	auto f = [](double x) { return std::sin(x); };
	const auto br = bracket_finder(f, 0.5, 10.0, 100);  // roots pi, 2pi, 3pi
	CHECK(br.size() == 3);
	for (std::size_t i = 0; i < br.size(); ++i) {
		const double root = (i + 1) * std::numbers::pi;
		CHECK(br[i].first <= root && root <= br[i].second);
	}
}

// Values so small that their product underflows to 0: the signs, not the product, decide
TEST(brent_and_brackets_with_tiny_values) {
	auto g = [](double x) { return 1e-170 * (x - 1.2345); };
	CHECK_NEAR(brent(g, 0.0, 3.0, 1e-14, std::size_t(200)), 1.2345, 1e-13);
	auto never = [](double x) { return 1e-170 * ((x - 1) * (x - 1) + 0.5); };  // positive everywhere
	CHECK_THROWS(brent(never, 0.0, 3.0, 1e-12, std::size_t(200)));
	CHECK(bracket_finder([](double x) { return 1e-170 * std::sin(x); }, 0.5, 10.0, 100).size() == 3);
}

TEST(tools_reject_bad_input) {
	auto nan_at_end = [](double x) { return x > 2.5 ? std::numeric_limits<double>::quiet_NaN() : x - 1.0; };
	CHECK_THROWS(brent(nan_at_end, 0.0, 3.0, 1e-12, std::size_t(100)));
	CHECK_THROWS(bracket_finder([](double x) { return x; }, -1.0, 1.0, 0));
	CHECK_THROWS(simpson([](double x) { return x; }, 0.0, 1.0, std::size_t(0)));
}

TEST(gauss_legendre_nodes_converge) {
	// weights sum to 2, nodes symmetric, and exact for x^(2n - 2) on [-1, 1]
	for (std::size_t n : { 1, 2, 7, 64, 256 }) {
		std::vector<double> x, w;
		gauss_legendre_nodes(n, x, w);
		double s = 0, m = 0;
		for (std::size_t i = 0; i < n; ++i) { s += w[i]; m += w[i] * std::pow(x[i], double(2 * n - 2)); }
		CHECK_NEAR(s, 2.0, 1e-13);
		CHECK_NEAR(m, 2.0 / double(2 * n - 1), 1e-12);
		CHECK_ABS(x[0] + x[n - 1], 0.0, 1e-15);
	}
}

TEST(gauss_legendre_rules_are_kept) {
	// the same rule object comes back on every call, with the same nodes as a fresh computation
	const auto a = gauss_legendre_rule(37), b = gauss_legendre_rule(37);
	CHECK(a.get() == b.get());
	std::vector<double> x, w;
	gauss_legendre_compute(37, x, w);
	CHECK(a->x == x && a->w == w);
	gauss_legendre_nodes(37, x, w);
	CHECK(a->x == x && a->w == w);
	const auto big = gauss_legendre_rule(5000);  // large rules are computed, not kept
	CHECK(big->x.size() == 5000 && big.get() != gauss_legendre_rule(5000).get());
	// an integrand that itself integrates: the outer rule stays valid
	const double I = gauss_legendre([](double y) { return gauss_legendre([y](double t) { return t * y; }, 0.0, 1.0, 9); }, 0.0, 2.0, 11);
	CHECK_NEAR(I, 1.0, 1e-14);  // int_0^2 y/2 dy
}
