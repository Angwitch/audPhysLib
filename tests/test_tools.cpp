#include "check.hpp"
#include "audphys/tools.hpp"

#include <cmath>
#include <numbers>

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
