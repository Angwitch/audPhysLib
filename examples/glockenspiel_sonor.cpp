// Sonor children's glockenspiel (item 27802001), modelled bar by bar as free-free Timoshenko beams.
//
// Measured / published specifications (Sonor data sheet):
//   sound bars: steel, 20 mm wide, 2 mm thick
//   bar lengths [mm]: c3 99, d3 93.7, e3 88.2, f3 86, f#3 83.2, g3 81, a3 76.4, b-flat3 74.3,
//                     b3 72.3, c4 70.2, d4 66.2, e4 62.4, f4 60.6
//   Sonor names c1 as middle C, so c3 = C6 (1046.5 Hz at A = 440).
//
// Assumed, not measured: carbon steel E = 206 GPa, rho = 7850 kg/m^3, Poisson 0.29; loss factor
// 2e-4; hard mallet with a 0.15 ms half-sine contact, struck 42% along the bar (just off centre, as
// players do, so the 2.74x overtone sounds too); pickup 25% along the bar.
//
// Prints each bar's predicted pitch against its nominal note, then writes
//   glockenspiel_A6_single.wav     one strike of the a3 bar
//   glockenspiel_twinkle.wav       "Twinkle, Twinkle, Little Star" (traditional, 1761)

#include "audphys/audphys.hpp"
#include "common.hpp"

#include <cmath>
#include <cstdio>
#include <numbers>
#include <vector>

using namespace audphys;
using namespace audphys::bars;

namespace {

constexpr double E = 206e9, RHO = 7850.0, NU = 0.29, WIDTH = 0.020, THICK = 0.002, ETA = 2e-4;
constexpr double RATE = 48000.0, CONTACT = 0.15e-3, IMPULSE = 1e-3;
const double W_MAX = 2.0 * std::numbers::pi * 20000.0;

struct SonorBar { const char* name; double length_mm; int semitones_from_A4; };
const SonorBar BARS[] = {
	{ "c3 (C6)", 99.0, 15 }, { "d3 (D6)", 93.7, 17 }, { "e3 (E6)", 88.2, 19 }, { "f3 (F6)", 86.0, 20 },
	{ "f#3 (F#6)", 83.2, 21 }, { "g3 (G6)", 81.0, 22 }, { "a3 (A6)", 76.4, 24 }, { "bb3 (Bb6)", 74.3, 25 },
	{ "b3 (B6)", 72.3, 26 }, { "c4 (C7)", 70.2, 27 }, { "d4 (D7)", 66.2, 29 }, { "e4 (E7)", 62.4, 31 },
	{ "f4 (F7)", 60.6, 32 },
};

Bar make_bar(double length_mm) {
	const double A = WIDTH * THICK, I = WIDTH * THICK * THICK * THICK / 12.0;
	return Bar::isotropic(length_mm * 1e-3, A, I, E, NU, RHO, kprime_rectangle(NU));
}

ModalModel bar_part(double length_mm) {
	return modal_model(make_bar(length_mm), BoundaryConditions::Free, BoundaryConditions::Free, W_MAX, ETA);
}

} // namespace

int main() {
	// ---- Predicted pitch of every bar -------------------------------------------------
	std::printf("%-10s %8s %11s %11s %9s %14s\n", "bar", "L [mm]", "model [Hz]", "nominal[Hz]", "cents", "f2/f1, f3/f1");
	double cents_sum = 0.0;
	for (const auto& b : BARS) {
		const BarModes m(make_bar(b.length_mm), BoundaryConditions::Free, BoundaryConditions::Free,
		                 2.0 * std::numbers::pi * 30000.0);
		const double f1 = m.omega(0) / (2 * std::numbers::pi);
		const double nominal = 440.0 * std::pow(2.0, b.semitones_from_A4 / 12.0);
		const double cents = 1200.0 * std::log2(f1 / nominal);
		cents_sum += cents;
		std::printf("%-10s %8.1f %11.1f %11.1f %+9.1f %7.3f %6.3f\n", b.name, b.length_mm, f1, nominal, cents,
		            m.omega(1) / m.omega(0), m.omega(2) / m.omega(0));
	}
	std::printf("mean offset %+.1f cents (a uniform offset means E/rho of Sonor's steel differs from the assumed value;\n"
	            "the spread around it is what the bar model itself gets right or wrong)\n\n", cents_sum / 13.0);

	// ---- One bar ----------------------------------------------------------------------
	{
		Instrument glock(RATE);
		const double L = 76.4e-3;
		const auto bar = glock.add_part(bar_part(76.4));
		glock.add<Mallet>(glock.at(bar, { 0.42 * L }), 0.0, IMPULSE, CONTACT);
		glock.add_pickup(glock.at(bar, { 0.25 * L }));
		auto y = glock.render(std::size_t(3.0 * RATE));
		normalize(y);
		write_mono_wav("glockenspiel_A6_single.wav", int(RATE), 24, y[0]);
	}

	// ---- Melody: one part per bar, so a bar keeps ringing while others are struck --------
	// (note index into BARS, beats); 1 beat = 0.4 s
	const std::pair<int, int> tune[] = {
		{ 0, 1 }, { 0, 1 }, { 5, 1 }, { 5, 1 }, { 6, 1 }, { 6, 1 }, { 5, 2 },
		{ 3, 1 }, { 3, 1 }, { 2, 1 }, { 2, 1 }, { 1, 1 }, { 1, 1 }, { 0, 2 },
	};
	Instrument glock(RATE);
	std::vector<Site> strike_at(std::size(BARS));
	std::vector<bool> used(std::size(BARS), false);
	for (const auto& [note, beats] : tune) used[std::size_t(note)] = true;
	for (std::size_t i = 0; i < std::size(BARS); ++i) {
		if (!used[i]) continue;  // only build the bars the tune needs
		const double L = BARS[i].length_mm * 1e-3;
		const auto bar = glock.add_part(bar_part(BARS[i].length_mm));
		strike_at[i] = glock.at(bar, { 0.42 * L });
		glock.add_pickup(glock.at(bar, { 0.25 * L }));
	}
	double t = 0.05;
	for (const auto& [note, beats] : tune) {
		glock.add<Mallet>(strike_at[std::size_t(note)], t, IMPULSE, CONTACT);
		t += 0.4 * beats;
	}
	auto mix = glock.render(std::size_t((t + 2.5) * RATE));
	normalize(mix);
	write_mono_wav("glockenspiel_twinkle.wav", int(RATE), 24, mix[0]);
	std::printf("wrote glockenspiel_A6_single.wav, glockenspiel_twinkle.wav\n");
}
