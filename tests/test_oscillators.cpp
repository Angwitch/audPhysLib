#include "check.hpp"
#include "audphys/oscillators.hpp"

#include <cmath>
#include <numbers>

using namespace audphys::oscillators;

// The strongest test of a solution: plug it back into the equation of motion.
//     m x'' + R x' + K x - F cos(w t) should be ~0 at every t
// and the initial conditions should hold. Checked for every regime below.
static void check_solves_ode(const Oscillator& o, double x0, double v0, Drive d) {
	const WaveMotion wm(o, x0, v0, d);
	CHECK_ABS(wm.displacement(0.0), x0, 1e-12);
	CHECK_ABS(wm.velocity(0.0), v0, 1e-10);
	const double scale = o.get_K() * (std::abs(x0) + std::abs(v0) + 1.0) + std::abs(d.F);
	for (double t : { 0.0, 0.013, 0.1, 0.37, 1.0, 2.5 }) {
		const double lhs = o.get_mass() * wm.acceleration(t) + o.get_R() * wm.velocity(t)
		                 + o.get_K() * wm.displacement(t);
		CHECK_ABS((lhs - d.F * std::cos(d.w * t)) / scale, 0.0, 1e-10);
	}
}

TEST(oscillator_undamped_is_cosine) {
	const Oscillator o(0.5, 200.0);  // w0 = 20
	const WaveMotion wm(o, 0.01, 0.0);
	CHECK(wm.regime() == WaveMotion::Regime::Underdamped);
	CHECK_NEAR(wm.displacement(0.3), 0.01 * std::cos(20.0 * 0.3), 1e-12);
	CHECK_NEAR(wm.get_A(), 0.01, 1e-12);
	CHECK(std::isinf(o.quality_factor()));
}

TEST(oscillator_every_regime_solves_equation) {
	const double m = 0.5, K = 200.0;           // w0 = 20, critical R = 2 m w0 = 20
	check_solves_ode(Oscillator(m, K, 0.0),  0.01, 0.3, {});
	check_solves_ode(Oscillator(m, K, 2.0),  0.01, 0.3, {});   // underdamped
	check_solves_ode(Oscillator(m, K, 20.0), 0.01, 0.3, {});   // critical
	check_solves_ode(Oscillator(m, K, 60.0), 0.01, 0.3, {});   // overdamped
	check_solves_ode(Oscillator(m, K, 2.0),  0.01, 0.3, { 3.0, 13.0 });   // driven, damped
	check_solves_ode(Oscillator(m, K, 60.0), 0.0, 0.0,  { 3.0, 25.0 });   // driven, overdamped
	check_solves_ode(Oscillator(m, K, 0.0),  0.0, 0.1,  { 3.0, 20.0 });   // undamped resonance
}

TEST(oscillator_regimes_classified) {
	CHECK(WaveMotion(Oscillator(0.5, 200.0, 2.0), 1, 0).regime() == WaveMotion::Regime::Underdamped);
	CHECK(WaveMotion(Oscillator(0.5, 200.0, 20.0), 1, 0).regime() == WaveMotion::Regime::Critical);
	CHECK(WaveMotion(Oscillator(0.5, 200.0, 60.0), 1, 0).regime() == WaveMotion::Regime::Overdamped);
}

TEST(oscillator_steady_state_and_q) {
	const Oscillator o(0.5, 200.0, 2.0);
	CHECK_NEAR(o.quality_factor(), 20.0 / (2.0 * 2.0), 1e-12);         // Q = w0 / 2 alpha, alpha = 2
	const WaveMotion wm(o, 0.0, 0.0, { 3.0, 20.0 });                      // at resonance Zm = R
	CHECK_NEAR(wm.steady_amplitude(), 3.0 / (20.0 * 2.0), 1e-12);         // F / (w R)
	CHECK_ABS(wm.steady_phase(), 0.0, 1e-12);
	// After the transient dies out only the steady part remains
	const double t = 40.0;  // e^(-2*40) ~ 1e-35
	CHECK_ABS(wm.displacement(t) - wm.steady_amplitude() * std::sin(20.0 * t), 0.0, 1e-12);
}

TEST(helmholtz_frequency) {
	// w0 = c sqrt(S / (L V))
	const double S = 1e-3, L = 0.05, V = 2e-3, c = 343.0;
	const Oscillator h = Oscillator::helmholtz(S, L, V, audphys::Air(1.21, 1.5e-5, c));
	CHECK_NEAR(h.natural_frequency(), c * std::sqrt(S / (L * V)), 1e-12);
}

TEST(oscillator_rejects_bad_input) {
	CHECK_THROWS(Oscillator(0.0, 1.0));
	CHECK_THROWS(Oscillator(1.0, -1.0));
	CHECK_THROWS(Oscillator(1.0, 1.0, -0.5));
}

// Code review row 7: an undamped oscillator driven at its own frequency, where that frequency is
// rounded (sqrt(2) here), so the impedance comes out ~1e-16 rather than exactly 0. It must still be
// treated as resonance: the old exact test gave a steady amplitude near 1e16 that cancelled the free part.
TEST(oscillator_undamped_resonance_with_rounded_frequency) {
	const Oscillator o(1.0, 2.0);  // w0 = sqrt(2), not exact in floating point
	const WaveMotion wm(o, 0.0, 0.1, { 3.0, o.natural_frequency() });
	CHECK(std::isinf(wm.steady_amplitude()));  // recognised as resonance
	check_solves_ode(o, 0.0, 0.1, { 3.0, o.natural_frequency() });
}

// Code review row 10: period() is only defined while the free part rings
TEST(oscillator_period_only_when_underdamped) {
	const WaveMotion under(Oscillator(0.5, 200.0, 2.0), 1.0, 0.0);
	CHECK_NEAR(under.period(), 2.0 * std::numbers::pi / under.damped_frequency(), 1e-12);
	CHECK_THROWS(WaveMotion(Oscillator(0.5, 200.0, 20.0), 1.0, 0.0).period());  // critical
	CHECK_THROWS(WaveMotion(Oscillator(0.5, 200.0, 60.0), 1.0, 0.0).period());  // overdamped
}
