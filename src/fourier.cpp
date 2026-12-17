#include "audphys/fourier.hpp"

#include <cmath>
#include <cstdint>
#include <numbers>
#include <stdexcept>

namespace audphys::fourier {

namespace {

constexpr double PI = std::numbers::pi;

bool is_power_of_two(std::size_t n) { return n != 0 && (n & (n - 1)) == 0; }

std::size_t next_power_of_two(std::size_t n) {
	std::size_t p = 1;
	while (p < n) p <<= 1;
	return p;
}

// Radix-2 Cooley-Tukey, in place, n a power of two. Forward transform only; the inverse is
// obtained by conjugation (see fft_inplace).
void radix2(std::vector<Complex>& x) {
	const std::size_t n = x.size();
	if (n <= 1) return;

	// Bit-reversed order: j is i with its log2(n) bits reversed. Build j incrementally by
	// "adding one from the left": flip the leading 1s to 0, then the first 0 to 1.
	for (std::size_t i = 1, j = 0; i < n; ++i) {
		std::size_t bit = n >> 1;
		for (; j & bit; bit >>= 1) j ^= bit;
		j ^= bit;
		if (i < j) std::swap(x[i], x[j]);
	}

	// Twiddle factors W^j = e^{-2 pi i j / n}, each computed directly from cos and sin. Building
	// them by repeated multiplication would be cheaper but lets rounding error grow with n.
	std::vector<Complex> tw(n / 2);
	for (std::size_t j = 0; j < n / 2; ++j) tw[j] = std::polar(1.0, -2.0 * PI * double(j) / double(n));

	// Each level merges pairs of length-half blocks into blocks of length len:
	//     a, b  ->  a + W b,  a - W b       (the "butterfly")
	// A block of length len uses every (n / len)-th twiddle of the full table.
	for (std::size_t len = 2; len <= n; len <<= 1) {
		const std::size_t half = len / 2, stride = n / len;
		for (std::size_t start = 0; start < n; start += len) {
			for (std::size_t k = 0; k < half; ++k) {
				const Complex a = x[start + k];
				const Complex b = x[start + k + half] * tw[k * stride];
				x[start + k] = a + b;
				x[start + k + half] = a - b;
			}
		}
	}
}

// Bluestein's algorithm: a DFT of any length n as a convolution done with power-of-two FFTs.
//     k n = (k^2 + n^2 - (k-n)^2) / 2
//     X_k = c_k^* sum_n (x_n c_n^*) c_{k-n},      c_m = e^{i pi m^2 / n}
// so X = c^* (convolution of a = x c^* with c). Convolution = multiplication of spectra.
void bluestein(std::vector<Complex>& x) {
	const std::size_t n = x.size();
	const std::size_t m = next_power_of_two(2 * n - 1);

	// c_j = e^{i pi j^2 / n}. j^2 is taken mod 2n first: e^{i pi j^2/n} has period 2n in j^2, and
	// for large j the product pi * j^2 / n would lose all its digits in double precision.
	// In 64 bits: where std::size_t is 32 bits (WebAssembly), j * j overflows from j = 65536.
	std::vector<Complex> c(n);
	for (std::size_t j = 0; j < n; ++j) {
		const std::size_t j2 = std::size_t((std::uint64_t(j) * j) % (2 * std::uint64_t(n)));
		c[j] = std::polar(1.0, PI * double(j2) / double(n));
	}

	std::vector<Complex> a(m, 0.0), b(m, 0.0);
	for (std::size_t j = 0; j < n; ++j) a[j] = x[j] * std::conj(c[j]);
	// b holds c_j for j = -(n-1) .. n-1, negative indices wrapped to the end (circular convolution)
	b[0] = c[0];
	for (std::size_t j = 1; j < n; ++j) b[j] = b[m - j] = c[j];

	radix2(a);
	radix2(b);
	for (std::size_t j = 0; j < m; ++j) a[j] *= b[j];
	// inverse power-of-two FFT by conjugation: ifft(y) = conj(fft(conj(y))) / m
	for (auto& v : a) v = std::conj(v);
	radix2(a);
	for (std::size_t k = 0; k < n; ++k) x[k] = std::conj(c[k]) * std::conj(a[k]) / double(m);
}

} // namespace

std::vector<Complex> dft(const std::vector<Complex>& x, bool inverse) {
	const std::size_t n = x.size();
	const double sign = inverse ? 1.0 : -1.0;
	std::vector<Complex> X(n, 0.0);
	for (std::size_t k = 0; k < n; ++k) {
		Complex s = 0.0;
		for (std::size_t j = 0; j < n; ++j) {
			const std::size_t kj = std::size_t((std::uint64_t(k) * j) % n);  // e^{2 pi i k j / n} depends only on k j mod n (64-bit: no overflow)
			s += x[j] * std::polar(1.0, sign * 2.0 * PI * double(kj) / double(n));
		}
		X[k] = inverse ? s / double(n) : s;
	}
	return X;
}

void fft_inplace(std::vector<Complex>& x, bool inverse) {
	const std::size_t n = x.size();
	if (n <= 1) return;
	// The inverse transform is the forward one run on conjugated data:
	//     (1/n) sum X_k e^{+i..} = conj( sum conj(X_k) e^{-i..} ) / n
	if (inverse) for (auto& v : x) v = std::conj(v);
	if (is_power_of_two(n)) radix2(x);
	else bluestein(x);
	if (inverse) for (auto& v : x) v = std::conj(v) / double(n);
}

std::vector<Complex> fft(std::vector<Complex> x) { fft_inplace(x, false); return x; }
std::vector<Complex> ifft(std::vector<Complex> X) { fft_inplace(X, true); return X; }

// For even n, a real signal of length n is packed into a complex one of length n/2,
//     z_j = x_{2j} + i x_{2j+1},
// transformed once, and untangled: with Z the FFT of z,
//     E_k = (Z_k + conj(Z_{n/2-k})) / 2           (spectrum of the even samples)
//     O_k = (Z_k - conj(Z_{n/2-k})) / (2i)        (spectrum of the odd samples)
//     X_k = E_k + e^{-2 pi i k / n} O_k            (one radix-2 step, as in fft above)
// That halves the work compared with transforming the real signal as complex data.
std::vector<Complex> rfft(const std::vector<double>& x) {
	const std::size_t n = x.size();
	if (n == 0) return {};
	if (n % 2 != 0) {  // odd length: no packing trick, transform as complex data
		std::vector<Complex> z(x.begin(), x.end());
		fft_inplace(z);
		z.resize(n / 2 + 1);
		return z;
	}
	const std::size_t h = n / 2;
	std::vector<Complex> z(h);
	for (std::size_t j = 0; j < h; ++j) z[j] = { x[2 * j], x[2 * j + 1] };
	fft_inplace(z);
	std::vector<Complex> X(h + 1);
	for (std::size_t k = 0; k <= h; ++k) {
		const Complex zk = z[k % h], zr = std::conj(z[(h - k) % h]);
		const Complex E = 0.5 * (zk + zr);
		const Complex O = Complex(0.0, -0.5) * (zk - zr);
		X[k] = E + std::polar(1.0, -2.0 * PI * double(k) / double(n)) * O;
	}
	return X;
}

std::vector<double> irfft(const std::vector<Complex>& X, std::size_t n) {
	if (X.size() != n / 2 + 1) throw std::invalid_argument("irfft: X must have n/2 + 1 bins");
	// Rebuild the full Hermitian spectrum and invert it. (A packed inverse exists too, but the
	// inverse is used far less often than the forward transform in this library.)
	std::vector<Complex> full(n);
	for (std::size_t k = 0; k < n; ++k) full[k] = (k <= n / 2) ? X[k] : std::conj(X[n - k]);
	fft_inplace(full, true);
	std::vector<double> x(n);
	for (std::size_t j = 0; j < n; ++j) x[j] = full[j].real();
	return x;
}

std::vector<double> window(Window type, std::size_t n, bool periodic) {
	std::vector<double> w(n, 1.0);
	if (n <= 1 || type == Window::Rectangular) return w;
	// Periodic windows are one sample of a length-(n+1) symmetric window, dropped at the end, so
	// that shifted copies add up flat; symmetric windows end exactly at zero on both sides.
	const double d = periodic ? double(n) : double(n - 1);
	for (std::size_t j = 0; j < n; ++j) {
		const double t = 2.0 * PI * double(j) / d;
		switch (type) {
		case Window::Hann:     w[j] = 0.5 - 0.5 * std::cos(t); break;
		case Window::Hamming:  w[j] = 0.54 - 0.46 * std::cos(t); break;
		case Window::Blackman: w[j] = 0.42 - 0.5 * std::cos(t) + 0.08 * std::cos(2.0 * t); break;
		case Window::Rectangular: break;
		}
	}
	return w;
}

std::vector<double> convolve(const std::vector<double>& a, const std::vector<double>& b) {
	if (a.empty() || b.empty()) return {};
	const std::size_t len = a.size() + b.size() - 1;
	const std::size_t m = next_power_of_two(len);  // zero padding turns circular into linear convolution
	std::vector<double> pa(a), pb(b);
	pa.resize(m, 0.0);
	pb.resize(m, 0.0);
	auto A = rfft(pa);
	const auto B = rfft(pb);
	for (std::size_t k = 0; k < A.size(); ++k) A[k] *= B[k];
	auto out = irfft(A, m);
	out.resize(len);
	return out;
}

double bin_omega(std::size_t k, std::size_t n, double sample_rate) {
	return 2.0 * PI * double(k) * sample_rate / double(n);
}

} // namespace audphys::fourier
