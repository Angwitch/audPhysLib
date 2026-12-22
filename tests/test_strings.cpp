#include "check.hpp"
#include "audphys/instrument.hpp"
#include "audphys/strings.hpp"

#include <cmath>
#include <numbers>

using namespace audphys;
using namespace audphys::strings;

// A steel guitar string: 0.65 m, 72 N, radius 0.2 mm
static String steel_string() {
	const double r = 2e-4;
	const double mu = 7800.0 * std::numbers::pi * r * r;
	return String(0.65, mu, 72.0, r, { 2e11, 2e8 });
}

TEST(string_rigid_ends_are_harmonic) {
	const String s = steel_string();
	for (std::size_t n = 1; n <= 5; ++n)
		CHECK_NEAR(mode_frequency(s, n), n * std::numbers::pi * s.wavespeed() / s.get_length(), 1e-12);
}

TEST(string_internal_loss) {
	// tau = (2 / w) Re E / Im E
	const String s = steel_string();
	CHECK_NEAR(tau_internal(s, 1000.0), 2.0 / 1000.0 * 1000.0, 1e-12);
}

TEST(string_pluck_decays) {
	Instrument inst(48000.0);
	const auto p = inst.add_part(modal_model(steel_string(), Air(), 2.0 * std::numbers::pi * 5000.0));
	CHECK(inst.part(p).modes() > 10);
	inst.pluck(inst.at(p, { 0.15 }), 1e-3);
	CHECK_NEAR(inst.part(p).displacement(inst.at(p, { 0.15 }).point), 1e-3, 1e-9);  // exact for the general pluck
	inst.add_pickup(inst.at(p, { 0.1 }));
	double early = 0.0, late = 0.0;
	for (int k = 0; k < 48000; ++k) {
		inst.step();
		const double y = std::fabs(inst.output());
		if (k < 2400) early = std::max(early, y);
		if (k >= 45600) late = std::max(late, y);
	}
	CHECK(std::isfinite(late));
	CHECK(late < early);  // energy is lost to air and internal friction
}

TEST(stiff_string_inharmonicity) {
	// Chaigne & Askenfelt's C4 string: 0.62 m, 3.93 g, 670 N, radius 0.5 mm, E = 2.02e11
	const String c4(0.62, 3.93e-3 / 0.62, 670.0, 5e-4, { 2.02e11, 2.02e7 });
	const double B = inharmonicity(c4, 5e-4);
	CHECK_NEAR(B, std::pow(std::numbers::pi, 3) * 2.02e11 * std::pow(5e-4, 4) / (4.0 * 670.0 * 0.62 * 0.62), 1e-12);
	CHECK(B > 3e-4 && B < 5e-4);  // typical of a mid-range piano string
	const auto m = stiff_modal_model(c4, 5e-4, Air(), 2 * std::numbers::pi * 8000);
	for (std::size_t n = 1; n <= 20; ++n)
		CHECK_NEAR(m.omega(n - 1), n * c4.fundamental() * std::sqrt(1.0 + B * n * n), 1e-13);
}

TEST(stiff_string_modes_sum_to_its_greens_function) {
	const String c4(0.62, 3.93e-3 / 0.62, 670.0, 5e-4, { 2.02e11, 2.02e7 });
	const auto m = stiff_modal_model(c4, 5e-4, Air(), 2 * std::numbers::pi * 6.4e6);  // ~1100 modes
	for (auto [x, xi] : { std::pair{ 0.3, 0.3 }, std::pair{ 0.0744, 0.0744 }, std::pair{ 0.1, 0.5 }, std::pair{ 0.6, 0.61 } }) {
		double sum = 0.0;
		for (std::size_t n = 0; n < m.count(); ++n)
			sum += m.shape(n, { x }) * m.shape(n, { xi }) / (m.modal_mass(n) * m.omega(n) * m.omega(n));
		// the left-out tail falls as 1 / N^3 (measured: 8x smaller per doubling of N)
		CHECK_NEAR(sum, m.static_compliance({ x }, { xi }), 1e-6);
	}
	// Bending makes it a little stiffer than the flexible string
	const auto flexible = modal_model(c4, Air(), 1e4);
	CHECK(m.static_compliance({ 0.3 }, { 0.3 }) < flexible.static_compliance({ 0.3 }, { 0.3 }));
}

TEST(flexible_string_modes_sum_to_its_greens_function) {
	const String s(0.65, 5e-4, 70.0, 2e-4, { 2e11, 2e7 });
	for (auto [l, r] : { std::pair{ End::Fixed, End::Fixed }, std::pair{ End::Fixed, End::Free }, std::pair{ End::Free, End::Fixed } }) {
		const auto m = modal_model(s, Air(), 2 * std::numbers::pi * 2e6, l, r);
		double sum = 0.0;
		for (std::size_t n = 0; n < m.count(); ++n)
			sum += m.shape(n, { 0.2 }) * m.shape(n, { 0.5 }) / (m.modal_mass(n) * m.omega(n) * m.omega(n));
		CHECK_NEAR(sum, m.static_compliance({ 0.2 }, { 0.5 }), 1e-4);
	}
}

// The mass chosen for a pitch gives a string whose own modes say so
TEST(string_mass_for_pitch) {
	const double w = 2 * std::numbers::pi * 110.0;
	CHECK_NEAR(String(0.65, mass_for_pitch(0.65, 70.0, w), 70.0, 4e-4, { 5e9, 0.0 }).fundamental(), w, 1e-13);
	const double mu = solid_wire_mass_for_pitch(0.3, 700.0, 4.0 * w, 2e11, 7850.0), r = std::sqrt(mu / (7850.0 * std::numbers::pi));
	const auto m = stiff_modal_model(String(0.3, mu, 700.0, r, { 2e11, 1.0 }), r, Air(), 6.0 * w);
	CHECK_NEAR(m.omega(0), 4.0 * w, 1e-9);
	CHECK(mu > mass_for_pitch(0.3, 700.0, 4.0 * w));
}

// A string whose end rests on a spring K: tan(kL) = -T k / K. On a rigid support, the fixed string's own pitch.
TEST(string_frequency_on_support) {
	const double L = 0.65, T = 70.0, mu = 4e-3, c = std::sqrt(T / mu);
	CHECK_NEAR(frequency_on_support(L, T, mu, [](double) { return 0.0; }), std::numbers::pi * c / L, 1e-14);
	const double K = 5e4, k = frequency_on_support(L, T, mu, [K](double) { return 1.0 / K; }) / c;
	CHECK_NEAR(std::tan(k * L), -T * k / K, 1e-9);
	CHECK(k < std::numbers::pi / L);
	// the same joint made of parts: string free at x = 0, held there by the spring
	Instrument ins(48000.0);
	const auto s = ins.add_part(modal_model(String(L, mu, T, 4e-4, { 5e9, 0.0 }), Air(), 2 * std::numbers::pi * 8000.0, End::Free, End::Fixed));
	CHECK_NEAR(1.0 / ins.part(s).model().static_compliance({}, {}), T / L, 1e-9);
}
