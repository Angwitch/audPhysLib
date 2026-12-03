// Middle C of a grand piano, from measured string, damping and hammer data.
//
// Chaigne & Askenfelt, "Numerical simulations of piano strings" (J. Acoust. Soc. Am. 95, 1994), C4,
// as tabulated in later work built on it:
//   string: 0.62 m, 3.93 g, tension 670 N, plain steel radius 0.5 mm, E = 2.02e11 Pa
//   damping: decay rate b1 + b3 w^2 per partial, b1 = 0.5 1/s, b3 = 6.25e-9 s
//   hammer:  2.97 g, felt F = K d^p with K = 4.5e9 N/m^2.5 and p = 2.5, striking 0.12 L from the agraffe
// Hinged ends; the bridge is at x = L. No soundboard yet, so what you hear is the force the string
// puts on the bridge, T dy/dx at x = L, estimated from the displacement 5 mm from the bridge.
//
// Played at three hammer speeds (0.5, 2 and 4 m/s: soft, medium, loud). The felt stiffens as it is
// squashed, so a faster hammer meets a stiffer felt, stays in contact for less time and gives a brighter
// tone -- measured on real pianos by Askenfelt and Jansson (KTH), and printed below from the simulation.
//
// Writes piano_C4_dynamics.wav (the three notes in turn)

#include "audphys/audphys.hpp"
#include "common.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <vector>

using namespace audphys;
using namespace audphys::strings;

int main() {
	const double RATE = 48000.0, PI = std::numbers::pi;
	const double L = 0.62, mu = 3.93e-3 / L, T = 670.0, r = 5e-4, E = 2.02e11;
	const double b1 = 0.5, b3 = 6.25e-9;
	const String c4(L, mu, T, r, { E, 1.0 });  // Im E is a placeholder: the losses are set from b1, b3 below

	ModalModel model = stiff_modal_model(c4, r, Air(), 2 * PI * 12000.0);
	for (std::size_t n = 0; n < model.count(); ++n) model.set_decay_rate(n, b1 + b3 * model.omega(n) * model.omega(n));

	const double B = inharmonicity(c4, r), f1 = model.omega(0) / (2 * PI);
	std::printf("f1 = %.2f Hz (C4 is 261.63 Hz), inharmonicity B = %.2e, %zu partials below 12 kHz\n", f1, B, model.count());
	std::printf("partial 10 is %.1f cents sharp of 10 f1; partial 20, %.1f cents\n\n",
	            1200 * std::log2(model.omega(9) / (10 * model.omega(0))), 1200 * std::log2(model.omega(19) / (20 * model.omega(0))));

	std::printf("hammer speed   contact time   peak force   spectral centroid (first 0.5 s)\n");
	std::vector<float> all;
	for (double speed : { 0.5, 2.0, 4.0 }) {
		Instrument piano(RATE);
		const auto s = piano.add_part(model);
		auto& hammer = piano.add<Hammer>(piano.at(s, { 0.12 * L }), 2.97e-3, 4.5e9, 2.5, speed);
		const double dx = 0.005;
		piano.add_pickup(piano.at(s, { L - dx }), Measure::Displacement, T / dx);  // bridge force [N]
		const std::size_t N = std::size_t(2.5 * RATE);
		std::vector<float> y(N);
		double contact = 0.0, peak = 0.0;
		for (std::size_t k = 0; k < N; ++k) {
			piano.step();
			y[k] = float(piano.output());
			if (piano.exciters() > 0 && hammer.contact_force() > 0.0) {
				contact += 1.0 / RATE;
				peak = std::max(peak, hammer.contact_force());
			}
		}
		// Brightness: amplitude-weighted mean frequency of the first half second
		const std::size_t M = std::size_t(0.5 * RATE);
		std::vector<double> seg(y.begin(), y.begin() + std::ptrdiff_t(M));
		const auto win = fourier::window(fourier::Window::Hann, M);
		for (std::size_t k = 0; k < M; ++k) seg[k] *= win[k];
		const auto Y = fourier::rfft(seg);
		double num = 0.0, den = 0.0;
		for (std::size_t k = 0; k < Y.size(); ++k) { num += std::abs(Y[k]) * k * RATE / M; den += std::abs(Y[k]); }
		std::printf("  %4.1f m/s       %5.2f ms       %6.1f N     %6.0f Hz\n", speed, 1e3 * contact, peak, num / den);
		all.insert(all.end(), y.begin(), y.end());
	}
	normalize(all);
	write_mono_wav("piano_C4_dynamics.wav", int(RATE), 24, all);
	std::printf("\nwrote piano_C4_dynamics.wav (soft, medium, loud; each 2.5 s)\n");
}
