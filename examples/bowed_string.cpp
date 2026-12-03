// A bowed violin A string: the same string part as everywhere else, driven by a Bow exciter.
//
// String: 32.5 cm, tuned to A4 = 440 Hz, linear density 0.6 g/m (tension follows: 49 N).
// Bow: one tenth of the way from the bridge, speed and force rising together over 0.1 s, held, then lifted at
// 2.5 s so the string rings out. Bow force 0.08 N, mid-way through this string's playable range:
// a force scan gives one slip per period (Helmholtz motion) from about 0.04 N to 0.15 N, and several
// below 0.02 N or above 0.3 N -- Schelleng's minimum and maximum bow force.
//
// What you hear is the force the string puts on the bridge, T dy/dx at x = 0, estimated from the
// displacement 2 mm from the bridge.
//
// Assumed, not measured: string loss factor 2e-4, friction mu_static 0.8, mu_dynamic 0.3.
//
// Writes bowed_string_A4.wav

#include "audphys/audphys.hpp"
#include "common.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numbers>

using namespace audphys;
using namespace audphys::strings;

int main() {
	const double RATE = 48000.0, PI = std::numbers::pi;
	const double L = 0.325, f0 = 440.0, mu = 6e-4, T = mu * std::pow(2.0 * L * f0, 2.0);
	const String str(L, mu, T, 3.5e-4, { 2e11, 4e7 });

	Instrument violin(RATE);
	const auto s = violin.add_part(modal_model(str, Air(), 2 * PI * 15000.0));  // x = 0 at the bridge
	auto& bow = violin.add<Bow>(violin.at(s, { 0.1 * L }), 0.0, 0.08, 0.8, 0.3, 0.1, 0.0, 2.5);
	const double dx = 0.002;
	violin.add_pickup(violin.at(s, { dx }), Measure::Displacement, T / dx);  // bridge force [N]

	const std::size_t N = std::size_t(3.5 * RATE);
	std::vector<float> y(N);
	int slips = 0;
	bool was = true;
	for (std::size_t k = 0; k < N; ++k) {
		const double t = double(k) / RATE;
		// Speed and force rise together over 0.1 s. Ramping speed alone at full force starts with far
		// too much force for the speed, and the string locks into slipping several times a period
		// (that state is stable too): a clean attack keeps force and speed in proportion.
		const double ramp = std::min(1.0, t / 0.1);
		bow.set_speed(0.15 * ramp);
		bow.set_force(0.08 * ramp);
		violin.step();
		y[k] = float(violin.output());
		if (t > 1.0 && t < 2.0 && !bow.sticking() && was) ++slips;
		was = bow.sticking();
	}
	std::printf("tension %.1f N; between 1 s and 2 s the bow slipped %d times (%.1f per period of %.0f Hz)\n",
	            T, slips, slips / f0, f0);
	normalize(y);
	write_mono_wav("bowed_string_A4.wav", int(RATE), 24, y);
	std::printf("wrote bowed_string_A4.wav\n");
}
