#include "audphys/signal.hpp"
#include "audphys/fourier.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace audphys::signal {

namespace { const double PI = std::numbers::pi; }

double note_omega(double n, double a4) { return a4 * std::pow(2.0, (n - 69.0) / 12.0); }
double cents(double from, double to) { return 1200.0 * std::log2(to / from); }

double peak_omega(const std::vector<float>& y, double sample_rate, double near, std::size_t from, std::size_t count, double tolerance) {
	if (!(sample_rate > 0.0) || !(near > 0.0) || !(tolerance > 0.0 && tolerance < 1.0)) throw std::invalid_argument("signal::peak_omega: need sample_rate, near > 0 and 0 < tolerance < 1");
	if (from >= y.size() || count < 2) throw std::invalid_argument("signal::peak_omega: nothing to measure there");
	const std::size_t n = std::min(y.size() - from, count);
	std::vector<double> x(n);
	const auto w = fourier::window(fourier::Window::Hann, n);
	for (std::size_t k = 0; k < n; ++k) x[k] = y[from + k] * w[k];
	std::size_t N = 1;
	while (N < 8 * n) N *= 2;
	x.resize(N, 0.0);
	const auto X = fourier::rfft(x);
	const double step = 2.0 * PI * sample_rate / double(N);
	const std::size_t lo = std::max<std::size_t>(1, std::size_t(near * (1.0 - tolerance) / step)), hi = std::min(X.size() - 2, std::size_t(near * (1.0 + tolerance) / step));
	if (lo > hi) throw std::invalid_argument("signal::peak_omega: `near` is outside the spectrum");
	std::size_t best = lo;
	for (std::size_t k = lo; k <= hi; ++k) if (std::abs(X[k]) > std::abs(X[best])) best = k;
	const double l = std::abs(X[best - 1]), c = std::abs(X[best]), r = std::abs(X[best + 1]), bend = l - 2.0 * c + r;
	return (double(best) + (bend != 0.0 ? 0.5 * (l - r) / bend : 0.0)) * step;
}

double crossing_omega(const std::vector<float>& y, double sample_rate, std::size_t from, std::size_t to) {
	to = std::min(to, y.size());
	if (from >= to) return 0.0;
	double mean = 0.0;
	for (std::size_t k = from; k < to; ++k) mean += y[k] / double(to - from);
	double first = -1.0, last = -1.0;
	int periods = 0;
	for (std::size_t k = from + 1; k < to; ++k)
		if (y[k - 1] < mean && y[k] >= mean) {
			const double t = double(k - 1) + (mean - y[k - 1]) / (y[k] - y[k - 1]);  // between the two samples
			if (first < 0.0) first = t; else ++periods;
			last = t;
		}
	return periods > 0 ? 2.0 * PI * periods * sample_rate / (last - first) : 0.0;
}

void highpass(std::vector<float>& y, double sample_rate, double w) {
	if (!(w > 0.0) || !(w < PI * sample_rate)) throw std::invalid_argument("signal::highpass: need 0 < w < pi sample_rate");
	const double wc = std::tan(0.5 * w / sample_rate), k = 1.0 / (1.0 + std::sqrt(2.0) * wc + wc * wc);
	for (int section = 0; section < 2; ++section) {
		double x1 = 0, x2 = 0, y1 = 0, y2 = 0;
		for (float& s : y) {
			const double x0 = s, y0 = k * (x0 - 2 * x1 + x2) - k * 2 * (wc * wc - 1) * y1 - k * (1 - std::sqrt(2.0) * wc + wc * wc) * y2;
			x2 = x1; x1 = x0; y2 = y1; y1 = y0;
			s = float(y0);
		}
	}
}

void fade(std::vector<float>& y, double sample_rate, std::size_t from, double tau) {
	if (!(tau > 0.0)) throw std::invalid_argument("signal::fade: need tau > 0");
	for (std::size_t k = from; k < y.size(); ++k) y[k] *= float(std::exp(-double(k - from) / (tau * sample_rate)));
}

} // namespace audphys::signal
