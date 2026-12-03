// Designing a marimba bar: the library as a tuning tool.
//
// A plain wooden bar's overtones sit at 2.76 and 5.40 times its fundamental (thin free-free beam; about
// 2.6 and 4.7 for a bar as thick as this one, where shear matters), which
// sounds clangy. Marimba makers carve an arch under the middle of the bar: thinning the middle lowers the
// fundamental much more than the overtones, and at the right depth the first overtone lands on exactly
// 4 times the fundamental (two octaves). This program finds that depth, then the length that puts the
// fundamental on A3 = 220 Hz, using a finite-element beam (fem::Beam) inside two root searches.
//
// Mallet: hard, 0.6 ms contact. Bar: Honduras rosewood, 60 mm wide, 22 mm thick; density 1050 kg/m^3, E 20 GPa along the grain,
// G 1.5 GPa (approximate published values for Dalbergia stevensonii). Arch: parabolic, 50% of the length
// wide, centred. Supports on cords at the nodes of the fundamental (soft springs, 2 kN/m each).
//
// Writes marimba_bar.wav: the plain bar, then the tuned bar, each struck with a soft mallet.

#include "audphys/audphys.hpp"
#include "common.hpp"

#include <cmath>
#include <cstdio>
#include <numbers>

using namespace audphys;

namespace {
const double PI = std::numbers::pi, RHO = 1050.0, E = 2.0e10, G = 1.5e9, WIDTH = 0.06, THICK = 0.022;

fem::Beam bar(double L, double depth) {
	fem::Beam b;
	b.length = L;
	b.E = E;
	b.G = G;
	b.density = RHO;
	b.section = [L, depth](double x) {
		const double u = (x - 0.5 * L) / (0.25 * L);  // -1 .. 1 across the arch
		const double t = std::abs(u) < 1.0 ? THICK - depth * (1.0 - u * u) : THICK;
		return fem::Section::rectangle(WIDTH, t);
	};
	return b;
}
ModalModel modes(double L, double depth, double fmax = 3000.0) { return fem::modal_model(bar(L, depth), 2 * PI * fmax, 0.0); }
}

int main() {
	// 1. arch depth giving f2 / f1 = 4 (for a trial length; the ratio barely depends on length here)
	const double L0 = 0.40;
	auto ratio = [&](double d) { const auto m = modes(L0, d); return m.omega(1) / m.omega(0); };
	std::printf("plain bar: overtone ratios %.3f, %.3f\n", ratio(0.0), [&] { const auto m = modes(L0, 0.0); return m.omega(2) / m.omega(0); }());
	double depth = brent([&](double d) { return ratio(d) - 4.0; }, 0.0, 0.8 * THICK, 1e-7, std::size_t(100));
	// 2. length for 220 Hz, then the depth again at that length (two rounds settle both)
	double L = L0;
	for (int round = 0; round < 3; ++round) {
		L = brent([&](double l) { return modes(l, depth).omega(0) / (2 * PI) - 220.0; }, 0.2, 0.6, 1e-8, std::size_t(100));
		depth = brent([&](double d) { const auto m = modes(L, d); return m.omega(1) / m.omega(0) - 4.0; }, 0.0, 0.8 * THICK, 1e-8, std::size_t(100));
	}
	const auto tuned = modes(L, depth);
	std::printf("tuned bar: length %.1f mm, arch depth %.2f mm (thickness left %.2f mm)\n", 1e3 * L, 1e3 * depth, 1e3 * (THICK - depth));
	std::printf("  modes [Hz]: %.2f %.2f %.2f   ratios 1 : %.3f : %.3f\n", tuned.omega(0) / (2 * PI), tuned.omega(1) / (2 * PI),
	            tuned.omega(2) / (2 * PI), tuned.omega(1) / tuned.omega(0), tuned.omega(2) / tuned.omega(0));
	std::printf("  (marimba makers also tune the third mode, near 10x, with a second carving; one arch leaves it at %.2fx)\n",
	            tuned.omega(2) / tuned.omega(0));

	// Same length uncarved, for comparison
	const auto plain = modes(L, 0.0);
	std::printf("same length uncarved: %.1f Hz, ratios 1 : %.3f : %.3f\n", plain.omega(0) / (2 * PI), plain.omega(1) / plain.omega(0),
	            plain.omega(2) / plain.omega(0));

	// Render both, hung on cords at the fundamental's nodes (about 22.4% from each end), struck a little off centre
	const double RATE = 48000.0;
	std::vector<float> out;
	for (double d : { 0.0, depth }) {
		auto b = bar(L, d);
		const double node = 0.224 * L;
		b.supports = { { { node, 0, 0 }, 2000.0 }, { { L - node, 0, 0 }, 2000.0 } };
		// wood loses more at high frequency: loss factor 0.008 (rosewood, approximate)
		const auto m = fem::modal_model(b, 2 * PI * 8000.0, 0.008);
		Instrument ins(RATE);
		const auto p = ins.add_part(m);
		ins.add<Mallet>(ins.at(p, { 0.33 * L, 0, 0 }), 0.0, 0.02, 0.6e-3);  // a little off centre: the middle is a node of mode 2
		ins.add_pickup(ins.at(p, { 0.02 * L, 0, 0 }), Measure::Velocity);  // near the end: every mode moves there
		auto y = ins.render(std::size_t(2.0 * RATE));
		// The bar also bounces on its cords (~14 Hz), far below hearing but large in velocity: remove it
		// with a fourth-order high-pass at 60 Hz (two Butterworth sections; the ear would not hear it either)
		const double wc = std::tan(PI * 60.0 / RATE), k = 1.0 / (1.0 + std::sqrt(2.0) * wc + wc * wc);
		for (int section = 0; section < 2; ++section) {
			double x1 = 0, x2 = 0, y1 = 0, y2 = 0;
			for (float& s : y[0]) {
				const double x0 = s, y0 = k * (x0 - 2 * x1 + x2) - k * (2 * (wc * wc - 1)) * y1 - k * (1 - std::sqrt(2.0) * wc + wc * wc) * y2;
				x2 = x1; x1 = x0; y2 = y1; y1 = y0;
				s = float(y0);
			}
		}
		out.insert(out.end(), y[0].begin(), y[0].end());
	}
	normalize(out);
	if (!write_mono_wav("marimba_bar.wav", int(RATE), 24, out)) return 1;
	std::printf("wrote marimba_bar.wav (plain bar, then tuned bar)\n");
}
