#include "check.hpp"
#include "audphys/fourier.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <random>

using namespace audphys::fourier;
static const double PI = std::numbers::pi;

static std::vector<Complex> random_signal(std::size_t n, unsigned seed) {
	std::mt19937 gen(seed);
	std::normal_distribution<double> g;
	std::vector<Complex> x(n);
	for (auto& v : x) v = { g(gen), g(gen) };
	return x;
}

static double max_diff(const std::vector<Complex>& a, const std::vector<Complex>& b) {
	double m = 0.0;
	for (std::size_t i = 0; i < a.size(); ++i) m = std::max(m, std::abs(a[i] - b[i]));
	return m;
}

TEST(fft_matches_dft_every_length) {
	// Powers of two use radix-2; everything else (primes included) goes through Bluestein
	for (std::size_t n = 1; n <= 70; ++n) {
		const auto x = random_signal(n, unsigned(n));
		CHECK_ABS(max_diff(fft(x), dft(x)) / std::sqrt(double(n)), 0.0, 1e-13);
	}
	for (std::size_t n : { 128, 257, 1000, 1024 }) {
		const auto x = random_signal(n, 7);
		CHECK_ABS(max_diff(fft(x), dft(x)) / std::sqrt(double(n)), 0.0, 1e-12);
	}
}

TEST(fft_inverse_round_trip) {
	for (std::size_t n : { 1, 2, 3, 16, 97, 4096, 48000 }) {
		const auto x = random_signal(n, 3);
		CHECK_ABS(max_diff(ifft(fft(x)), x), 0.0, 1e-12);
	}
}

TEST(fft_parseval) {
	// Energy is the same in time and frequency: sum |x|^2 = (1/N) sum |X|^2
	const auto x = random_signal(1500, 11);
	const auto X = fft(x);
	double et = 0.0, ef = 0.0;
	for (const auto& v : x) et += std::norm(v);
	for (const auto& v : X) ef += std::norm(v);
	CHECK_NEAR(ef / 1500.0, et, 1e-12);
}

TEST(fft_pure_tone_lands_in_its_bin) {
	// cos(2 pi 5 n / N) has all its energy in bins 5 and N-5, each with magnitude N/2
	const std::size_t N = 48;
	std::vector<Complex> x(N);
	for (std::size_t n = 0; n < N; ++n) x[n] = std::cos(2.0 * PI * 5.0 * double(n) / double(N));
	const auto X = fft(x);
	for (std::size_t k = 0; k < N; ++k) {
		const double expected = (k == 5 || k == N - 5) ? N / 2.0 : 0.0;
		CHECK_ABS(std::abs(X[k]), expected, 1e-12);
	}
	CHECK_NEAR(bin_omega(5, N, 48000.0), 2.0 * PI * 5000.0, 1e-15);
}

TEST(rfft_matches_complex_fft) {
	for (std::size_t n : { 1, 2, 7, 8, 30, 31, 1024, 1001 }) {
		const auto z = random_signal(n, 5);
		std::vector<double> x(n);
		std::vector<Complex> xc(n);
		for (std::size_t i = 0; i < n; ++i) xc[i] = x[i] = z[i].real();
		const auto R = rfft(x), F = fft(xc);
		CHECK(R.size() == n / 2 + 1);
		double m = 0.0;
		for (std::size_t k = 0; k < R.size(); ++k) m = std::max(m, std::abs(R[k] - F[k]));
		CHECK_ABS(m / std::sqrt(double(n)), 0.0, 1e-13);
		const auto back = irfft(R, n);
		double e = 0.0;
		for (std::size_t i = 0; i < n; ++i) e = std::max(e, std::abs(back[i] - x[i]));
		CHECK_ABS(e, 0.0, 1e-12);
	}
}

TEST(convolution_matches_direct_sum) {
	const std::vector<double> a = { 1.0, -2.0, 3.5, 0.25, 4.0 }, b = { 0.5, 1.5, -1.0 };
	const auto c = convolve(a, b);
	CHECK(c.size() == a.size() + b.size() - 1);
	for (std::size_t n = 0; n < c.size(); ++n) {
		double s = 0.0;
		for (std::size_t m = 0; m < a.size(); ++m)
			if (n >= m && n - m < b.size()) s += a[m] * b[n - m];
		CHECK_ABS(c[n], s, 1e-13);
	}
}

TEST(windows_match_numpy_scipy) {
	const auto sym = window(Window::Hann, 5, false);       // numpy.hanning(5)
	const double np5[] = { 0.0, 0.5, 1.0, 0.5, 0.0 };
	for (int i = 0; i < 5; ++i) CHECK_ABS(sym[i], np5[i], 1e-15);
	const auto per = window(Window::Hann, 8, true);        // scipy.signal.get_window('hann', 8)
	CHECK_ABS(per[1], 0.14644660940672624, 1e-15);
	CHECK_ABS(per[4], 1.0, 1e-15);
	// Periodic Hann windows shifted by half their length add to a constant (overlap-add works)
	for (std::size_t i = 0; i < 4; ++i) CHECK_ABS(per[i] + per[i + 4], 1.0, 1e-15);
	const auto bl = window(Window::Blackman, 9, false);
	CHECK_ABS(bl[0], 0.0, 1e-15);
	CHECK_ABS(bl[4], 1.0, 1e-15);
}

// A tone at bin k of a long odd-length (Bluestein) transform is one spike of height N at k.
// Lengths above 65536 overflowed j * j where size_t is 32 bits (WebAssembly).
TEST(fft_long_odd_length_single_tone) {
	const std::size_t n = 70001, k = 12345;
	std::vector<Complex> x(n);
	for (std::size_t j = 0; j < n; ++j) x[j] = std::polar(1.0, 2.0 * PI * double((std::uint64_t(k) * j) % n) / double(n));
	const auto X = fft(x);
	double worst = 0.0;
	for (std::size_t m = 0; m < n; ++m) if (m != k) worst = std::max(worst, std::abs(X[m]));
	CHECK_NEAR(X[k].real(), double(n), 1e-9);
	CHECK_ABS(worst / double(n), 0.0, 1e-9);
}
