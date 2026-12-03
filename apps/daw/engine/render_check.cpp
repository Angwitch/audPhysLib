// Native check of the DAW instruments: renders low, middle and high notes of each, measures the pitch
// actually present (FFT peak near the note) and the level, and writes one demo WAV per instrument.
#include "instruments.hpp"
#include "audphys/audphys.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <string>

using namespace audphys;

static double pitch_near(const std::vector<float>& y, double f0, double from, double len) {
	const std::size_t a = std::size_t(from * daw::RATE), n = std::min(y.size() - a, std::size_t(len * daw::RATE));
	std::vector<double> x(n);
	const auto w = fourier::window(fourier::Window::Hann, n);
	for (std::size_t k = 0; k < n; ++k) x[k] = y[a + k] * w[k];
	std::size_t N = 1;
	while (N < 8 * n) N *= 2;
	x.resize(N, 0.0);
	const auto X = fourier::rfft(x);
	const double df = daw::RATE / double(N);
	std::size_t best = 0;
	double bv = -1;
	for (std::size_t k = std::size_t(f0 * 0.97 / df); k <= std::size_t(f0 * 1.03 / df); ++k)
		if (std::abs(X[k]) > bv) { bv = std::abs(X[k]); best = k; }
	const double l = std::abs(X[best - 1]), c = std::abs(X[best]), r = std::abs(X[best + 1]);
	return (double(best) + 0.5 * (l - r) / (l - 2 * c + r)) * df;
}

int main(int argc, char** argv) {
	const std::string only = argc > 1 ? argv[1] : "";
	if (only == "tune-guitar") {  // open strings, for the tuning table
		for (int n : { 40, 45, 50, 55, 59, 64 }) {
			const auto s = daw::render(1, n, 0.8, 0.5, nullptr);
			const double f0 = 440.0 * std::pow(2.0, (n - 69) / 12.0), fp = pitch_near(s.left, f0, 0.05, 1.0);
			std::printf("%d %+.2f\n", n, 1200 * std::log2(fp / f0));
		}
		return 0;
	}
	const auto& cat = daw::catalogue();
	for (std::size_t i = 0; i < cat.size(); ++i) {
		const auto& info = cat[i];
		if (!only.empty() && only != info.id) continue;
		std::printf("%s (%d-%d)\n", info.name, info.lowest, info.highest);
		std::vector<float> demoL, demoR;
		const int span = info.highest - info.lowest;
		for (int n : { info.lowest, info.lowest + span / 3, info.lowest + 2 * span / 3, info.highest }) {
			const auto t0 = std::chrono::steady_clock::now();
			const auto s = daw::render(int(i), n, 0.8, info.sustained ? 1.5 : 0.5, nullptr);
			const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
			float peak = 0;
			for (std::size_t k = 0; k < s.left.size(); ++k) peak = std::max(peak, std::max(std::fabs(s.left[k]), std::fabs(s.right[k])));
			const double f0 = 440.0 * std::pow(2.0, (n - 69) / 12.0);
			const double fp = pitch_near(s.left, f0, info.sustained ? 0.5 : 0.05, info.sustained ? 0.9 : 0.6);
			std::printf("  note %3d  %7.2f Hz  found %8.2f Hz (%+6.1f cents)  peak %.3f  %5.0f ms for %.1f s  modes %zu\n", n, f0, fp,
			            1200 * std::log2(fp / f0), peak, ms, s.left.size() / daw::RATE, daw::modes(int(i), n, nullptr).size());
			demoL.insert(demoL.end(), s.left.begin(), s.left.end());
			demoR.insert(demoR.end(), s.right.begin(), s.right.end());
		}
		write_stereo_wav(std::string("daw_") + info.id + ".wav", int(daw::RATE), 24, demoL, demoR);
	}
}
