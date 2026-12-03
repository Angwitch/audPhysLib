// D'Addario EJ16 (light, 12-53) phosphor bronze set on a 25.5" scale acoustic guitar.
//
// Measured / published specifications (D'Addario EJ16 tension chart, 25.5" scale, standard tuning):
//   string   gauge [in]   tension [lb]   note
//   PL012    .012         23.36          E4
//   PL016    .016         23.31          B3
//   PB024    .024         30.03          G3
//   PB032    .032         29.93          D3
//   PB042    .042         28.93          A2
//   PB053    .053         24.95          E2
// Cross-check: D'Addario lists PL012's unit weight as 0.00003190 lb/in. The linear density
// implied by its tension and pitch, mu = T / (2 L f)^2, must agree (printed below).
//
// Assumed, not measured: rigid nut and bridge, loss factor Im E / Re E = 2e-4 for plain steel and
// 1e-3 for wound strings, pluck 12 cm from the bridge, 2 mm deep. The bridge is at x = 0.
//
// Writes guitar_E4_PL012.wav (one open high-E string) and guitar_E_major_strum.wav.

#include "audphys/audphys.hpp"
#include "common.hpp"

#include <cmath>
#include <cstdio>
#include <numbers>
#include <vector>

using namespace audphys;
using namespace audphys::strings;

namespace {

constexpr double LB_TO_N = 4.4482216152605;
constexpr double INCH = 0.0254;
constexpr double RATE = 48000.0;
constexpr double SCALE = 25.5 * INCH;  // nut to bridge [m]
const double W_MAX = 2.0 * std::numbers::pi * 12000.0;

struct GuitarString { const char* name; double gauge_in; double tension_lb; double f_open; bool wound; };

const GuitarString EJ16[6] = {
	{ "PB053 E2", 0.053, 24.95, 82.4069, true },
	{ "PB042 A2", 0.042, 28.93, 110.000, true },
	{ "PB032 D3", 0.032, 29.93, 146.832, true },
	{ "PB024 G3", 0.024, 30.03, 195.998, true },
	{ "PL016 B3", 0.016, 23.31, 246.942, false },
	{ "PL012 E4", 0.012, 23.36, 329.628, false },
};

// Linear density from the published tension and the pitch it produces on the open string
double mu_of(const GuitarString& g) {
	return g.tension_lb * LB_TO_N / std::pow(2.0 * SCALE * g.f_open, 2.0);
}

// A string stopped at `fret`: shorter by 2^(-fret/12), same tension and density
String make_string(const GuitarString& g, int fret) {
	const double L = SCALE * std::pow(2.0, -fret / 12.0);
	const double loss = g.wound ? 1e-3 : 2e-4;
	return String(L, mu_of(g), g.tension_lb * LB_TO_N, g.gauge_in * INCH / 2.0, { 2e11, 2e11 * loss });
}

} // namespace

int main() {
	const double x_pluck = 0.12, depth = 2e-3, x_listen = 0.02;  // from the bridge, x = 0

	// ---- Data check ------------------------------------------------------------------
	const double uw_PL012 = 0.00003190 * 0.45359237 / INCH;  // lb/in -> kg/m
	std::printf("PL012 linear density: from tension %.4e kg/m, D'Addario unit weight %.4e kg/m (%.2f%% apart)\n\n",
	            mu_of(EJ16[5]), uw_PL012, 100.0 * (mu_of(EJ16[5]) / uw_PL012 - 1.0));

	std::printf("%-9s %10s %12s %12s %9s\n", "string", "mu [kg/m]", "f1 model[Hz]", "f1 open[Hz]", "tau1 [s]");
	for (const auto& g : EJ16) {
		const ModalModel m = modal_model(make_string(g, 0), Air(), W_MAX);
		std::printf("%-9s %10.3e %12.3f %12.3f %9.2f\n", g.name, mu_of(g), m.omega(0) / (2 * std::numbers::pi),
		            g.f_open, m.decay_time(0));
	}

	// ---- One open high-E string -------------------------------------------------------
	{
		Instrument guitar(RATE);
		const auto s = guitar.add_part(modal_model(make_string(EJ16[5], 0), Air(), W_MAX));
		guitar.add_pickup(guitar.at(s, { x_listen }));
		guitar.pluck(guitar.at(s, { x_pluck }), depth);
		auto y = guitar.render(std::size_t(3.0 * RATE));
		normalize(y);
		write_mono_wav("guitar_E4_PL012.wav", int(RATE), 24, y[0]);
	}

	// ---- E major chord, strummed low to high, 15 ms apart --------------------------------
	const int frets[6] = { 0, 2, 2, 1, 0, 0 };  // E2 B2 E3 G#3 B3 E4
	Instrument guitar(RATE);
	std::vector<Site> pluck_at;
	for (int i = 0; i < 6; ++i) {
		const auto s = guitar.add_part(modal_model(make_string(EJ16[i], frets[i]), Air(), W_MAX));
		pluck_at.push_back(guitar.at(s, { x_pluck }));
		guitar.add_pickup(guitar.at(s, { x_listen }));  // all six into channel 0
	}
	const std::size_t N = std::size_t(4.0 * RATE), gap = std::size_t(0.015 * RATE);
	std::vector<float> mix(N);
	for (std::size_t k = 0; k < N; ++k) {
		for (std::size_t i = 0; i < 6; ++i)
			if (k == i * gap) guitar.pluck(pluck_at[i], depth);
		guitar.step();
		mix[k] = float(guitar.output());
	}
	normalize(mix);
	write_mono_wav("guitar_E_major_strum.wav", int(RATE), 24, mix);
	std::printf("\nwrote guitar_E4_PL012.wav, guitar_E_major_strum.wav\n");
}
