// The library analysing its own sound: strike one Sonor glockenspiel bar (see glockenspiel_sonor.cpp),
// then find the strongest partials with the library's FFT and compare them to the bar's modes.
//
// Steps: Hann window -> zero-pad to 8x length (finer bins) -> rFFT -> maxima over +-W bins in dB ->
// parabolic interpolation through each maximum and its two neighbours for a sub-bin frequency.

#include "audphys/audphys.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <vector>

using namespace audphys;

int main() {
	const double rate = 48000.0, L = 0.0764, w = 0.020, t = 0.002;
	const bars::Bar bar = bars::Bar::isotropic(L, w * t, w * t * t * t / 12, 206e9, 0.29, 7850.0, bars::kprime_rectangle(0.29));
	const ModalModel model = bars::modal_model(bar, bars::BoundaryConditions::Free, bars::BoundaryConditions::Free,
	                                           2.0 * std::numbers::pi * 20000.0, 2e-4);
	Instrument glock(rate);
	const auto b = glock.add_part(model);
	glock.add<Mallet>(glock.at(b, { 0.42 * L }), 0.0, 1e-3, 0.15e-3);
	glock.add_pickup(glock.at(b, { 0.25 * L }));

	const std::size_t n = std::size_t(rate);  // one second
	const auto out = glock.render(n);
	std::vector<double> y(out[0].begin(), out[0].end());

	const auto win = fourier::window(fourier::Window::Hann, n);
	for (std::size_t k = 0; k < n; ++k) y[k] *= win[k];
	y.resize(8 * n, 0.0);
	const auto Y = fourier::rfft(y);
	std::vector<double> dB(Y.size());
	double top = 0.0;
	for (const auto& v : Y) top = std::max(top, std::abs(v));
	for (std::size_t k = 0; k < Y.size(); ++k) dB[k] = 20.0 * std::log10(std::abs(Y[k]) / top + 1e-300);

	// A peak must be the highest point within +-W bins. Zero-padding draws the Hann window's main lobe
	// (4 bins wide, so 32 padded bins) in fine detail, and its skirt is full of small local maxima
	// that are not partials; W = 64 padded bins steps over them.
	const std::size_t W = 64;
	auto is_peak = [&](std::size_t k) {
		const std::size_t lo = k > W ? k - W : 0, hi = std::min(dB.size() - 1, k + W);
		for (std::size_t j = lo; j <= hi; ++j) if (dB[j] > dB[k]) return false;
		return dB[k] > -80.0;
	};
	std::printf("partials above -80 dB        mode frequencies from the model\n");
	std::size_t shown = 0;
	for (std::size_t k = 1; k + 1 < dB.size() && shown < 4; ++k) {
		if (is_peak(k)) {
			const double a = dB[k - 1], c0 = dB[k], c = dB[k + 1];
			const double kk = double(k) + 0.5 * (a - c) / (a - 2.0 * c0 + c);
			const double f = kk * rate / double(y.size());
			const double f_model = model.omega(shown) / (2.0 * std::numbers::pi);
			std::printf("  %9.2f Hz  %6.1f dB          mode %zu: %9.2f Hz  (%+.3f cents)\n", f, c0, shown + 1, f_model,
			            1200.0 * std::log2(f / f_model));
			++shown;
		}
	}
}
