// Strike a steel glockenspiel-sized bar and write 3 seconds of it to bar.wav.
// Build and run:  g++ -std=c++20 -O2 -Iinclude demo_bar.cpp bars.cpp export.cpp -o demo_bar && ./demo_bar
#include <cstdio>
#include "include/bars.hpp"
#include "include/export.hpp"

using namespace audphys::bars;
using BC = BoundaryConditions;

int main() {
	// Steel bar 20 cm x 2.5 cm x 6 mm, resting on its nodes (free-free)
	const double L = 0.20, w = 0.025, h = 0.006, nu = 0.3;
	const Bar bar = Bar::isotropic(L, w * h, w * h * h * h / 12.0, 200e9, nu, 7850.0, kprime_rectangle(nu));

	const int   sr  = 48000;
	const float dt  = 1.0f / sr;
	const double eta = 2e-4;  // loss factor: smaller rings longer

	PlayBar glock(bar, BC::Free, BC::Free, eta, static_cast<float>(dt), 0.0f, 1e9);  // pickup at the end
	for (std::size_t i = 0; i < glock.modes(); ++i)
		std::printf("mode %zu: %8.1f Hz, rings %.2f s (ratio to mode 1: %.3f)\n", i + 1,
		            glock.frequency(i) / (2 * std::numbers::pi), glock.decay_time(i),
		            glock.frequency(i) / glock.frequency(0));

	glock.strike(0.3f * L, 1e-3f);  // off-centre so both symmetric and antisymmetric modes ring
	std::vector<float> out = render(glock, 3 * sr);

	float peak = 0.0f;
	for (float s : out) peak = std::max(peak, std::abs(s));
	for (float& s : out) s *= 0.9f / peak;  // displacement is in metres; scale to audio range

	const bool ok = audphys::write_mono_wav("bar.wav", sr, 16, out);
	std::puts(ok ? "wrote bar.wav" : "could not write bar.wav");
	return ok ? 0 : 1;
}