// Sympathetic resonance through a shared bridge -- an instrument assembled from parts.
//
// Three D'Addario PL012 strings (see guitar_ej16.cpp) share one bridge. Each string is Fixed at the
// nut and Free at the bridge end, and the free ends are joined rigidly to the bridge, a one-mode part
// standing in for the bridge and top plate:
//
//      nut |========== string A (E4, plucked) ==========|
//      nut |========== string B (E4, untouched) ========|== bridge (mass-spring-damper)
//      nut |========== string C (F4, untouched) ========|
//
// Plucking A shakes the bridge, and the bridge drives B and C. B shares A's pitch, so every push
// arrives in step and B builds up; C is a semitone off, so the pushes drift in and out of step
// and it stays almost still. Nothing about this is programmed: it follows from the connections.
//
// Assumed, not measured: bridge as 50 g on a spring, resonant at 180 Hz with Q = 15.
//
// Writes sympathetic_strings.wav (stereo: left = string A, right = string B, both near the bridge).

#include "audphys/audphys.hpp"
#include "common.hpp"

#include <cmath>
#include <cstdio>
#include <numbers>

using namespace audphys;
using namespace audphys::strings;

int main() {
	const double RATE = 48000.0, PI = std::numbers::pi;
	const double L = 25.5 * 0.0254, T = 23.36 * 4.4482216152605;
	const double mu = T / std::pow(2.0 * L * 329.628, 2.0);           // PL012 tuned to E4
	const double L_F4 = L * std::pow(2.0, -1.0 / 12.0);                // stopped one fret higher: F4
	const double w_max = 2 * PI * 8000.0;

	Instrument guitar(RATE);
	auto string_part = [&](double length) {
		return guitar.add_part(modal_model(String(length, mu, T, 0.006 * 0.0254, { 2e11, 4e7 }), Air(), w_max,
		                                   End::Free, End::Fixed));  // x = 0 at the bridge
	};
	const auto A = string_part(L), B = string_part(L), C = string_part(L_F4);
	const double mb = 0.05, wb = 2 * PI * 180.0;
	const auto bridge = guitar.add_part(oscillators::modal_model(oscillators::Oscillator(mb, mb * wb * wb, mb * wb / 15.0)));
	const Site at_bridge = guitar.at(bridge, {});
	for (auto s : { A, B, C }) guitar.connect(guitar.at(s, { 0.0 }), at_bridge);

	guitar.add_pickup(guitar.at(A, { 0.02 }), Measure::Displacement, 1.0, 0);
	guitar.add_pickup(guitar.at(B, { 0.02 }), Measure::Displacement, 1.0, 1);
	guitar.pluck(guitar.at(A, { 0.12 }), 2e-3);

	const double E0 = guitar.part(A).energy();
	auto out = guitar.render(std::size_t(4.0 * RATE));
	std::printf("after 4 s, energy relative to the pluck:\n");
	std::printf("  string A (plucked)          %.2e\n", guitar.part(A).energy() / E0);
	std::printf("  string B (same pitch)       %.2e\n", guitar.part(B).energy() / E0);
	std::printf("  string C (a semitone off)   %.2e   (B / C = %.0f)\n", guitar.part(C).energy() / E0,
	            guitar.part(B).energy() / guitar.part(C).energy());

	normalize(out);
	write_stereo_wav("sympathetic_strings.wav", int(RATE), 24, out[0], out[1]);
	std::printf("wrote sympathetic_strings.wav (left: plucked string, right: the untouched string at the same pitch)\n");
}
