#include "check.hpp"
#include "audphys/bars.hpp"
#include "audphys/modal.hpp"
#include "audphys/oscillators.hpp"
#include "audphys/strings.hpp"

#include <cmath>
#include <numbers>

using namespace audphys;
static const double PI = std::numbers::pi;

// The bank's exact stepping against the closed-form oscillator solution (verified against scipy in
// Step 2): light, critical and heavy damping, started with both a displacement and a velocity.
TEST(modal_bank_matches_exact_oscillator_every_regime) {
	const double m = 0.5, K = 200.0, dt = 1.0 / 48000.0;    // w0 = 20, critical R = 20
	for (double R : { 0.0, 2.0, 20.0, 60.0 }) {
		const oscillators::Oscillator o(m, K, R);
		ModalBank b(oscillators::modal_model(o), dt);
		const std::size_t p = b.add_point({});
		b.pluck(p, 0.01);            // x0 = 0.01
		b.apply_impulse(p, m * 0.3); // v0 = 0.3
		const oscillators::WaveMotion exact(o, 0.01, 0.3);
		for (int k = 1; k <= 48000; ++k) {
			b.step();
			if (k % 4800 == 0) {
				CHECK_ABS(b.displacement(p), exact.displacement(k * dt), 1e-12);
				CHECK_ABS(b.velocity(p), exact.velocity(k * dt), 1e-10);
			}
		}
	}
}

TEST(modal_bank_constant_force_reaches_static_deflection) {
	const oscillators::Oscillator o(0.5, 200.0, 5.0);
	ModalBank b(oscillators::modal_model(o), 1.0 / 1000.0);
	const std::size_t p = b.add_point({});
	for (int k = 0; k < 20000; ++k) { b.apply_force(p, 3.0); b.step(); }
	CHECK_NEAR(b.displacement(p), 3.0 / 200.0, 1e-12);  // F / K
	CHECK_ABS(b.velocity(p), 0.0, 1e-12);
}

TEST(modal_bank_energy) {
	// Undamped: energy constant. Damped: equal to the exact oscillator's 1/2 m v^2 + 1/2 K x^2 at every instant.
	for (double R : { 0.0, 1.0, 20.0 }) {
		const oscillators::Oscillator o(0.5, 200.0, R);
		ModalBank b(oscillators::modal_model(o), 1.0 / 48000.0);
		const std::size_t p = b.add_point({});
		b.pluck(p, 0.01);
		const oscillators::WaveMotion exact(o, 0.01, 0.0);
		CHECK_NEAR(b.energy(), 0.5 * 200.0 * 0.01 * 0.01, 1e-12);
		for (int k = 1; k <= 96000; ++k) {
			b.step();
			if (k % 9600 == 0) {
				const double t = k / 48000.0, x = exact.displacement(t), v = exact.velocity(t);
				CHECK_NEAR(b.energy(), 0.25 * v * v + 100.0 * x * x, 1e-9);
			}
		}
	}
}

TEST(string_pluck_is_a_triangle) {
	// The general pluck (static shape under a point force) of a fixed-fixed string is the triangle
	const strings::String s(0.65, 5e-4, 70.0, 1.5e-4, { 2e11, 2e7 });
	ModalBank b(strings::modal_model(s, strings::Air(), 2.0 * PI * 40000.0), 1.0 / 48000.0);
	const double x0 = 0.2, h = 1e-3;
	b.pluck(b.add_point({ x0 }), h);
	for (double x : { 0.05, 0.1, 0.3, 0.5, 0.6 }) {
		const double tri = x < x0 ? h * x / x0 : h * (0.65 - x) / (0.65 - x0);
		CHECK_ABS(b.displacement(b.add_point({ x })), tri, 5e-3 * h);  // truncated Fourier series
	}
}

TEST(string_end_conditions) {
	const strings::String s(0.5, 1e-3, 100.0, 2e-4, { 2e11, 2e7 });
	const double c = s.wavespeed(), L = 0.5;
	using strings::End;
	const auto fx = strings::modal_model(s, strings::Air(), 1e5, End::Fixed, End::Free);
	const auto ff = strings::modal_model(s, strings::Air(), 1e5, End::Free, End::Free);
	const auto xx = strings::modal_model(s, strings::Air(), 1e5);
	for (std::size_t n = 0; n < 5; ++n) {
		CHECK_NEAR(fx.omega(n), c * (n + 0.5) * PI / L, 1e-12);
		CHECK_NEAR(ff.omega(n), c * (n + 1.0) * PI / L, 1e-12);
		CHECK_NEAR(xx.omega(n), c * (n + 1.0) * PI / L, 1e-6);  // rigid supports: no shift
		CHECK_NEAR(fx.modal_mass(n), 1e-3 * L / 2, 1e-12);
	}
	CHECK_ABS(fx.shape(0, { 0.0 }), 0.0, 1e-15);   // fixed at x = 0
	CHECK_NEAR(fx.shape(0, { L }), 1.0, 1e-15);    // free end moves
}

TEST(bar_modal_model_mass_and_shapes) {
	using namespace bars;
	const Bar bar = Bar::isotropic(0.0764, 4e-5, 1.333e-11, 206e9, 0.29, 7850.0, kprime_rectangle(0.29));
	const BarModes modes(bar, BoundaryConditions::Free, BoundaryConditions::Free, 2.0 * PI * 20000.0);
	const auto m = modal_model(modes, 2e-4);
	CHECK(m.count() == modes.count());
	for (std::size_t n = 0; n < m.count(); ++n) {
		CHECK_NEAR(m.modal_mass(n), 7850.0 * 4e-5 * 0.0764, 1e-12);
		CHECK_NEAR(m.decay_rate(n), 1e-4 * modes.omega(n), 1e-12);
		CHECK_NEAR(m.shape(n, { 0.3 * 0.0764 }), modes.W(n, 0.3), 1e-12);
	}
}

// A mode whose frequency is raised slowly keeps its energy-to-frequency ratio (the adiabatic invariant of
// an oscillator): doubling the frequency over many periods doubles the energy. Scaled back, the bank's
// period returns to the model's.
TEST(modal_bank_frequency_glide_is_adiabatic) {
	const double w0 = 2 * PI * 200.0, fs = 48000.0;
	ModalModel m({ w0 }, { 0.0 }, { 0.01 }, [](std::size_t, const Point&) { return 1.0; });
	ModalBank b(m, 1.0 / fs);
	const auto p = b.add_point({});
	b.apply_impulse(p, 1e-3);
	b.step();
	const double E0 = b.energy();
	const int glide = int(2.0 * fs);  // 2 s, 400-800 periods
	for (int k = 0; k < glide; ++k) {
		b.set_frequency_scale(1.0 + double(k + 1) / glide);
		b.step();
	}
	CHECK_NEAR(b.energy() / E0, 2.0, 2e-3);
	CHECK_NEAR(b.frequency_scale(), 2.0, 1e-12);
	// period at scale 2: count upward zero crossings over 0.5 s
	int up = 0;
	double last = b.displacement(p);
	for (int k = 0; k < int(0.5 * fs); ++k) {
		b.step();
		const double y = b.displacement(p);
		if (last < 0.0 && y >= 0.0) ++up;
		last = y;
	}
	CHECK(std::abs(up - 200) <= 1);  // 400 Hz for 0.5 s
}

// Extreme heavy damping (a·h = 1000): the old code made cosh overflow (inf × 0 = NaN).
// The motion must stay finite and must not grow.
TEST(modal_bank_extreme_damping_stays_finite) {
	const double dt = 1.0 / 48000.0, a = 1000.0 / dt;   // a·h = 1000
	ModalModel m({ 2 * PI * 100.0 }, { a }, { 0.01 }, [](std::size_t, const Point&) { return 1.0; });
	ModalBank b(m, dt);
	const auto p = b.add_point({});
	b.pluck(p, 0.01);
	for (int k = 0; k < 100; ++k) {
		b.step();
		CHECK(std::isfinite(b.displacement(p)));
		CHECK(std::isfinite(b.velocity(p)));
		CHECK(std::abs(b.displacement(p)) <= 0.01);
	}
}
TEST(modal_bank_rejects_changes_after_predict) {
	ModalModel m({ 2 * PI * 200.0 }, { 0.0 }, { 0.01 }, [](std::size_t, const Point&) { return 1.0; });
	ModalBank b(m, 1.0 / 48000.0);
	const auto p = b.add_point({});
	b.predict();
	CHECK_THROWS(b.apply_force(p, 1.0));
	CHECK_THROWS(b.apply_impulse(p, 1.0));
	CHECK_THROWS(b.pluck(p, 0.001));
	b.commit();
	b.apply_force(p, 1.0);  // allowed again once the step is committed
	b.step();
}

// A mode that has died away becomes exactly zero, not ever smaller subnormal numbers (which are very slow)
TEST(modal_silence_is_zero) {
	ModalBank b(ModalModel({ 1000.0 }, { 900.0 }, { 1.0 }, [](std::size_t, const Point&) { return 1.0; }), 1.0 / 48000.0);
	b.apply_impulse(b.add_point({}), 1.0);
	for (int k = 0; k < 4800; ++k) b.step();
	CHECK(b.modal_displacement(0) != 0.0);  // e^-90: tiny, still there
	for (int k = 0; k < 48000; ++k) b.step();
	CHECK(b.modal_displacement(0) == 0.0 && b.modal_velocity(0) == 0.0);
}

// Turning modes keeps them orthonormal: sums of products over all modes do not change
TEST(modal_uneven_turns) {
	std::vector<double> w, a, b;
	for (int n = 0; n < 40; ++n) { w.push_back(1000.0 + 7.0 * n * n); a.push_back(std::sin(1.3 * n)); b.push_back(std::cos(0.7 * n)); }
	auto dot = [](const std::vector<double>& x, const std::vector<double>& y) { double s = 0.0; for (std::size_t n = 0; n < x.size(); ++n) s += x[n] * y[n]; return s; };
	const double aa = dot(a, a), ab = dot(a, b);
	auto c = a, d = b;
	for (const ModeTurn& t : uneven_turns(w, 0.01)) { CHECK(t.i < t.j); t.apply(c[t.i], c[t.j]); t.apply(d[t.i], d[t.j]); }
	CHECK_NEAR(dot(c, c), aa, 1e-12);
	CHECK_NEAR(dot(c, d), ab, 1e-11);
	double moved = 0.0;
	for (std::size_t n = 0; n < a.size(); ++n) moved = std::max(moved, std::abs(c[n] - a[n]));
	CHECK(moved > 1e-2);
	for (const ModeTurn& t : uneven_turns(w, 0.0)) CHECK(t.s == 0.0);
}
