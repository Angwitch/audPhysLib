// Tests for bars: each check is a number predicted on paper before the code ran.
// Build and run:  g++ -std=c++20 -O2 -Iinclude test_bars.cpp bars.cpp -o test_bars && ./test_bars
#include <cstdio>
#include <string>
#include "include/bars.hpp"

using namespace audphys::bars;
using BC = BoundaryConditions;

static int failures = 0;
static void check(bool ok, const std::string& what) {
	std::printf("%s  %s\n", ok ? "PASS" : "FAIL", what.c_str());
	if (!ok) ++failures;
}
static bool near(double x, double y, double rel) { return std::abs(x - y) <= rel * std::abs(y); }

// Steel bar with a rectangular cross-section, width w and thickness h. Slenderness s = sqrt(12) L / h.
static Bar steel(double L, double w, double h) {
	const double nu = 0.3;
	return Bar::isotropic(L, w * h, w * h * h * h / 12.0, 200e9, nu, 7850.0, kprime_rectangle(nu));
}
static Bar steel_with_s(double s) { return steel(1.0, 0.01, std::sqrt(12.0) / s); }

// omega [rad/s] that reaches chart frequency wbar on this bar
static double omega_for_wbar(const Bar& bar, double wbar) { return wbar * bar.get_wave_speed() / bar.get_length(); }

int main() {
	const double PI = std::numbers::pi;

	// ---- 1. Euler-Bernoulli answer key: roots of cos x cosh x = +-1 ------------------------
	std::puts("\n-- Euler-Bernoulli roots (the answer key) --");
	auto ff = [](double x) { return std::cos(x) * std::cosh(x) - 1.0; };
	auto cf = [](double x) { return std::cos(x) * std::cosh(x) + 1.0; };
	const double ff1 = brent(ff, 4.0, 5.0, 1e-12, std::size_t(100));
	const double ff2 = brent(ff, 7.5, 8.5, 1e-12, std::size_t(100));
	const double ff3 = brent(ff, 10.5, 11.5, 1e-12, std::size_t(100));
	const double cf1 = brent(cf, 1.5, 2.5, 1e-12, std::size_t(100));
	const double cf2 = brent(cf, 4.5, 5.0, 1e-12, std::size_t(100));
	check(near(ff1, 4.7300, 1e-4) && near(ff2, 7.8532, 1e-4) && near(ff3, 10.9956, 1e-4), "free-free  beta L = 4.730, 7.853, 10.996");
	check(near(cf1, 1.8751, 1e-4) && near(cf2, 4.6941, 1e-4), "clamped-free beta L = 1.875, 4.694");
	check(near(ff2 * ff2 / (ff1 * ff1), 2.756, 1e-3) && near(ff3 * ff3 / (ff1 * ff1), 5.404, 1e-3), "free-free ratios 1 : 2.756 : 5.404");

	// ---- 2. Dispersion identities ------------------------------------------------------------
	std::puts("\n-- Dispersion --");
	{
		const double s2 = 50.0 * 50.0, u2 = 3.06;
		const double wb = 0.8;
		const Dispersion d = dispersion(wb, s2, u2);
		check(!d.above && near(d.a * d.a - d.b * d.b, wb * wb * (1 + u2), 1e-12), "[115] a^2 - b^2 = wbar^2 (1+u^2) below the cutoff");
		check(near(wbar_from_a(d.a, s2, u2), wb, 1e-12), "round trip wbar -> a -> wbar (below cutoff)");
		const double wc = critical_wbar(s2, u2);
		const Dispersion up = dispersion(1.5 * wc, s2, u2);
		check(up.above && near(up.a * up.a + up.b * up.b, std::pow(1.5 * wc, 2) * (1 + u2), 1e-12), "[115] a^2 + ~b^2 = wbar^2 (1+u^2) above the cutoff");
		check(near(wbar_from_a(up.a, s2, u2), 1.5 * wc, 1e-12), "round trip wbar -> a -> wbar (above cutoff)");
		const Dispersion at = dispersion_at_a(critical_a(s2, u2), s2, u2);
		check(near(wbar_from_a(at.a, s2, u2), wc, 1e-9) && at.b < 1e-4 * at.a, "at a = a_c: wbar = s/u and b = 0");
		// Slender limit: a and b both approach beta L = sqrt(wbar s)
		const double s = 1e4;
		const Dispersion sl = dispersion(ff1 * ff1 / s, s * s, u2);
		check(near(sl.a, ff1, 1e-3) && near(sl.b, ff1, 1e-3), "slender bar: a ~ b ~ beta L (Euler-Bernoulli limit)");
	}

	// ---- 3. Table equations agree with det(boundary matrix) ---------------------------------
	std::puts("\n-- Table 9/10 equations vs determinant of the 4x4 boundary matrix (stubby bar, s = 8) --");
	{
		const double s2 = 64.0, u2 = 3.06;
		const struct { Base base; BC l, r; const char* name; } cases[] = {
			{Base::FF, BC::Free, BC::Free, "FF"}, {Base::CC, BC::Clamped, BC::Clamped, "CC"},
			{Base::HH, BC::Hinged, BC::Hinged, "HH"}, {Base::CF, BC::Clamped, BC::Free, "CF"} };
		for (const auto& cs : cases) {
			const auto roots = scan_roots(cs.base, s2, u2, 3.0 * critical_wbar(s2, u2));
			int above = 0; double worst = 0.0;
			for (double r : roots) {
				const Dispersion d = dispersion_at_a(r, s2, u2);
				const Mat4 F = build_F(cs.l, cs.r, d, u2);
				// det relative to the product of row sizes: ~0 at a true root
				double scale = 1.0;
				for (const auto& row : F) { double m = 0; for (double v : row) m = std::max(m, std::abs(v)); scale *= m; }
				worst = std::max(worst, std::abs(det4(F)) / scale);
				above += d.above;
			}
			check(roots.size() > 3 && above > 0 && worst < 1e-8,
			      std::string(cs.name) + ": " + std::to_string(roots.size()) + " roots (" + std::to_string(above) +
			      " above cutoff), all make det F = 0");
		}
	}

	// ---- 4. Slender bar = Euler-Bernoulli, for all ten end combinations ----------------------
	std::puts("\n-- Slender bar (s = 1000) matches Euler-Bernoulli: wbar_n = (beta_n L)^2 / s --");
	{
		const double s = 1000.0;
		const Bar bar = steel_with_s(s);
		const double om = omega_for_wbar(bar, 16.0 * 16.0 / s);
		const struct { BC l, r; std::vector<double> bl; const char* name; } cases[] = {
			{BC::Free,    BC::Free,    {ff1, ff2, ff3},                "free-free"},
			{BC::Clamped, BC::Clamped, {ff1, ff2, ff3},                "clamped-clamped (same beta L as free-free)"},
			{BC::Hinged,  BC::Hinged,  {PI, 2 * PI, 3 * PI},           "hinged-hinged (n pi)"},
			{BC::Clamped, BC::Free,    {cf1, cf2},                     "clamped-free"},
			{BC::Free,    BC::Clamped, {cf1, cf2},                     "free-clamped (order of ends does not matter)"},
			{BC::Sliding, BC::Sliding, {PI, 2 * PI, 3 * PI},           "sliding-sliding (same as hinged-hinged)"},
			{BC::Free,    BC::Sliding, {ff1 / 2, ff3 / 2},             "free-sliding (symmetric half of free-free)"},
			{BC::Free,    BC::Hinged,  {ff2 / 2},                      "free-hinged (antisymmetric half of free-free)"},
			{BC::Clamped, BC::Sliding, {ff1 / 2, ff3 / 2},             "clamped-sliding (symmetric half of clamped-clamped)"},
			{BC::Clamped, BC::Hinged,  {ff2 / 2},                      "clamped-hinged (beta L = 3.927)"},
			{BC::Hinged,  BC::Sliding, {PI / 2, 3 * PI / 2},           "hinged-sliding (pi/2, 3pi/2)"} };
		for (const auto& cs : cases) {
			const BarModes modes(bar, cs.l, cs.r, om);
			bool ok = modes.count() >= cs.bl.size();
			for (std::size_t n = 0; ok && n < cs.bl.size(); ++n)
				ok = near(modes.wbar(n), cs.bl[n] * cs.bl[n] / s, 1e-3);
			check(ok, cs.name);
		}
	}

	// ---- 5. What Timoshenko adds ------------------------------------------------------------
	std::puts("\n-- Timoshenko sits below Euler-Bernoulli; gap grows with mode number and stubbiness --");
	{
		auto gap = [&](double s, std::size_t n) {
			const Bar bar = steel_with_s(s);
			const BarModes m(bar, BC::Free, BC::Free, omega_for_wbar(bar, 12.0 * 12.0 / s));
			const double eb[] = {ff1, ff2, ff3};
			return 1.0 - m.wbar(n) / (eb[n] * eb[n] / s);  // fraction below Euler-Bernoulli
		};
		const double g1 = gap(30, 0), g2 = gap(30, 1), g3 = gap(30, 2);
		std::printf("      s = 30: modes 1-3 are %.1f%%, %.1f%%, %.1f%% below Euler-Bernoulli\n", 100 * g1, 100 * g2, 100 * g3);
		check(g1 > 0 && g2 > g1 && g3 > g2, "gap grows with mode number (s = 30)");
		check(gap(15, 0) > gap(30, 0) && gap(30, 0) > gap(100, 0), "gap grows as the bar gets stubbier (s = 100 -> 30 -> 15)");
	}

	// ---- 6. Scaling predictions -------------------------------------------------------------
	std::puts("\n-- Scaling --");
	{
		const Bar base = steel(0.5, 0.02, 0.004);
		auto w1 = [](const Bar& b) { return BarModes(b, BC::Free, BC::Free, 1e5).omega(0); };
		check(near(w1(steel(1.0, 0.02, 0.004)) / w1(base), 0.25, 2e-3), "double the length -> frequency x 1/4");
		check(near(w1(steel(0.5, 0.02, 0.008)) / w1(base), 2.0, 2e-3), "double the thickness -> frequency x 2");
		check(near(w1(steel(0.5, 0.04, 0.004)) / w1(base), 1.0, 1e-9), "double the width -> no change");
	}

	// ---- 7. Mode shapes ----------------------------------------------------------------------
	std::puts("\n-- Mode shapes (stubby bar, s = 10, modes past the cutoff included) --");
	{
		const Bar bar = steel_with_s(10.0);
		const double s2 = bar.get_s2();
		for (auto [l, r, name] : { std::tuple{BC::Free, BC::Free, "free-free"}, std::tuple{BC::Clamped, BC::Free, "clamped-free"},
		                           std::tuple{BC::Clamped, BC::Hinged, "clamped-hinged"} }) {
			const BarModes m(bar, l, r, omega_for_wbar(bar, 2.0 * critical_wbar(s2, bar.get_upsilon2())));
			double worst_res = 0, worst_norm = 0, worst_orth = 0, worst_ode = 0;
			bool any_above = false;
			for (std::size_t i = 0; i < m.count(); ++i) {
				worst_res = std::max(worst_res, m.get_residual(i));
				any_above |= m.is_above(i);
				for (std::size_t j = i; j < m.count(); ++j) {
					const double ip = simpson([&](double x) { return m.W(i, x) * m.W(j, x) + m.Psi(i, x) * m.Psi(j, x) / s2; },
					                          0.0, 1.0, std::size_t(400));
					if (i == j) worst_norm = std::max(worst_norm, std::abs(ip - 1.0));
					else        worst_orth = std::max(worst_orth, std::abs(ip));
				}
				// Shear equation checked by finite differences: W'' - Psi' + u^2 wbar^2 W = 0
				const double h = 1e-4, x = 0.37, wb = m.wbar(i);
				const double Wpp = (m.W(i, x + h) - 2 * m.W(i, x) + m.W(i, x - h)) / (h * h);
				const double Pp  = (m.Psi(i, x + h) - m.Psi(i, x - h)) / (2 * h);
				const double lhs = Wpp - Pp + bar.get_upsilon2() * wb * wb * m.W(i, x);
				worst_ode = std::max(worst_ode, std::abs(lhs) / (std::abs(Wpp) + std::abs(Pp) + 1.0));
			}
			check(m.count() > 3 && any_above, std::string(name) + ": " + std::to_string(m.count()) + " modes found, some above the cutoff");
			check(worst_res < 1e-6, std::string(name) + ": boundary conditions satisfied (residual < 1e-6)");
			check(worst_norm < 1e-6, std::string(name) + ": each mode normalized, integral (W^2 + Psi^2/s^2) = 1");
			check(worst_orth < 1e-6, std::string(name) + ": different modes are orthogonal");
			check(worst_ode < 1e-4, std::string(name) + ": shapes satisfy the shear equation");
		}
	}

	// ---- 8. Phase 2: modal synthesis --------------------------------------------------------
	std::puts("\n-- Synthesis (glockenspiel-sized steel bar, free-free, 48 kHz) --");
	{
		const Bar bar = steel(0.2, 0.025, 0.006);
		const float dt = 1.0f / 48000.0f, L = 0.2f;
		const double eta = 2e-4;
		const double mass = bar.get_rho() * bar.get_area() * bar.get_length();

		// (a) One mode alone must be exactly a damped sine: y = v W(xs) W(xp) e^(-at) sin(wd t) / wd
		const BarModes probe(bar, BC::Free, BC::Free, 1e6);
		PlayBar one(bar, BC::Free, BC::Free, eta, dt, 0.0f, 0.5 * (probe.omega(0) + probe.omega(1)));
		const float J = 1e-3f, xs = 0.3f * L;
		one.strike(xs, J);
		const auto out = render(one, 4800);
		const double w = one.frequency(0), zeta = eta / 2, a = zeta * w, wd = w * std::sqrt(1 - zeta * zeta);
		const double amp = (J / mass) * one.shapes().W(0, 0.3) * one.shapes().W(0, 0.0) / wd;
		double worst = 0.0;
		for (std::size_t k = 0; k < out.size(); ++k) {
			const double t = (k + 1) * double(dt);
			worst = std::max(worst, std::abs(out[k] - amp * std::exp(-a * t) * std::sin(wd * t)));
		}
		check(one.modes() == 1 && worst < 1e-5 * std::abs(amp), "one mode: recurrence reproduces the exact damped sine");

		// (b) Higher modes die faster, in proportion to frequency
		PlayBar full(bar, BC::Free, BC::Free, eta, dt, 0.0f, 1e9);
		check(full.modes() >= 3 && near(full.decay_time(1) / full.decay_time(0), full.frequency(0) / full.frequency(1), 1e-9),
		      "decay time ratio tau_2/tau_1 = w_1/w_2");

		// (c) Nothing above Nyquist
		check(full.frequency(full.modes() - 1) < std::numbers::pi / dt, "all modes below Nyquist (pi/dt) for w_max = 1e9");

		// (d) Hitting the middle cannot excite antisymmetric modes (mode 2 has a node at the centre)
		const BarModes& sh = full.shapes();
		check(std::abs(sh.W(1, 0.5)) < 1e-6 * std::abs(sh.W(0, 0.5)), "centre strike: mode 2 not excited (node at x = L/2)");

		// (e) A one-sample force F = J/dt is the same as a strike J
		PlayBar hit(bar, BC::Free, BC::Free, eta, dt, 0.0f, 1e9), push(bar, BC::Free, BC::Free, eta, dt, 0.0f, 1e9);
		hit.strike(xs, J);
		push.set_contact(xs);
		const auto h = render(hit, 2000);
		push.step(J / dt);
		std::vector<float> p(2000); p[0] = push.output();
		for (std::size_t k = 1; k < p.size(); ++k) { push.step(); p[k] = push.output(); }
		double diff = 0.0, peak = 0.0;
		for (std::size_t k = 0; k < h.size(); ++k) { diff = std::max(diff, double(std::abs(h[k] - p[k]))); peak = std::max(peak, double(std::abs(h[k]))); }
		check(diff < 1e-5 * peak, "force J/dt for one sample = strike J");

		// (f) Superposition: two strikes of J = one strike of 2J
		PlayBar twice(bar, BC::Free, BC::Free, eta, dt, 0.0f, 1e9), dbl(bar, BC::Free, BC::Free, eta, dt, 0.0f, 1e9);
		twice.strike(xs, J); twice.strike(xs, J); dbl.strike(xs, 2 * J);
		const auto t2 = render(twice, 2000), d2 = render(dbl, 2000);
		double sd = 0.0;
		for (std::size_t k = 0; k < t2.size(); ++k) sd = std::max(sd, double(std::abs(t2[k] - d2[k])));
		check(sd < 1e-6 * peak, "two strikes of J = one strike of 2J");
	}

	std::printf("\n%s: %d failure(s)\n", failures ? "FAILED" : "ALL PASSED", failures);
	return failures ? 1 : 0;
}