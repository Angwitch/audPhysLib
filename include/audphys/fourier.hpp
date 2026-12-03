#pragma once
// ---- Discrete Fourier transform ------------------------------------------------------------------
//
// A signal of N samples x_0 .. x_{N-1} is a sum of N complex sinusoids. The DFT finds how much of
// each there is:
//
//     X_k = sum_{n=0}^{N-1} x_n e^{-2 pi i k n / N},          k = 0 .. N-1        (forward)
//     x_n = (1/N) sum_{k=0}^{N-1} X_k e^{+2 pi i k n / N}                          (inverse)
//
// Bin k is the frequency k / N cycles per sample, i.e. w_k = 2 pi k f_s / N [rad/s] at sample rate
// f_s. Bins above N/2 are the negative frequencies (k - N); for a real signal they mirror the
// positive ones: X_{N-k} = conj(X_k).
//
// Written straight from the definition the DFT costs N^2 multiplications. The fast Fourier
// transform (FFT) gets the same numbers in about N log2 N -- for one second of audio (N = 48000)
// that is ~2.3e9 operations reduced to ~7.5e5. How, in three ideas:
//
// 1. Split in half (Cooley-Tukey, radix 2). For even N, separate even and odd samples:
//        X_k = E_k + W^k O_k,        X_{k+N/2} = E_k - W^k O_k,        W = e^{-2 pi i / N}
//    where E and O are the DFTs (length N/2) of the even and odd samples. One transform of length
//    N becomes two of length N/2 plus N/2 "butterflies". Repeating until length 1 gives log2 N
//    levels of N/2 butterflies each.
// 2. Do it in place. Unrolling the recursion, the samples must first be put in bit-reversed order
//    (sample 6 = 110b goes to slot 011b = 3); then each level combines neighbouring blocks.
// 3. Any length (Bluestein). Writing k n = (k^2 + n^2 - (k - n)^2) / 2 turns the DFT into a
//    convolution with the "chirp" e^{i pi m^2 / N}. A convolution can be done with power-of-two FFTs
//    of length >= 2N - 1, so every N costs O(N log N), primes included.
//
// Conventions follow numpy.fft: the forward transform is unscaled, the inverse divides by N.

#include <complex>
#include <cstddef>
#include <vector>

namespace audphys::fourier {

using Complex = std::complex<double>;

// Straight from the definition, O(N^2). The reference the fast versions are tested against.
std::vector<Complex> dft(const std::vector<Complex>& x, bool inverse = false);

// Fast transform of any length, in place. O(N log N).
void fft_inplace(std::vector<Complex>& x, bool inverse = false);
std::vector<Complex> fft(std::vector<Complex> x);   // forward, returns a copy
std::vector<Complex> ifft(std::vector<Complex> X);  // inverse (includes the 1/N)

// Real input: returns only bins 0 .. N/2 (the rest are their complex conjugates).
std::vector<Complex> rfft(const std::vector<double>& x);
// Inverse of rfft. n is the original length (needed to tell even from odd N).
std::vector<double> irfft(const std::vector<Complex>& X, std::size_t n);

// Window functions taper a block of signal to zero at its ends, so that cutting it out of a
// longer sound does not smear energy across the whole spectrum ("leakage").
// periodic = true is the form for spectral analysis (numpy/scipy's default for fftbins);
// periodic = false is symmetric, the form for filter design.
enum class Window { Rectangular, Hann, Hamming, Blackman };
std::vector<double> window(Window type, std::size_t n, bool periodic = true);

// Linear convolution (a * b)_n = sum_m a_m b_{n-m}, length a.size() + b.size() - 1, via FFT
std::vector<double> convolve(const std::vector<double>& a, const std::vector<double>& b);

// Angular frequency of bin k for an N-point transform at sample_rate [Hz]: 2 pi k f_s / N [rad/s]
double bin_omega(std::size_t k, std::size_t n, double sample_rate);

} // namespace audphys::fourier
