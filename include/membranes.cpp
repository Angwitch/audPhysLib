#include "membranes.hpp"
#include "export.hpp"
#include "tools.hpp"
/*
BESSEL FUNCTION OF THE FIRST AND SECOND KIND ("https://www.boost.org/doc/libs/latest/libs/math/doc/html/math_toolkit/bessel/bessel_first.html")
When x is negative, the order v must be an integer or the result is a domain error. IF the order is an integer then the function is odd for 
odd order and even for even orders, so we reflect to x > 0.
When the ordre v is negative then the refelction formulae can be used to move to v > 0:
	J_{-v}(z) = cos(vpi)J_v(z)-sin(vpi)Y_v(z)
	Y_{-v}(z) = sin(vpi)J_v(z)+cos(vpi)Y_v(z)
If order is an integer, these formulae reduce to
	J_{-n} = (-1)^n J_n
	Y_{-n} = (-1)^n Y_n

M_v(x) is the modulus and theta_v(x) is the phase
	M_v(x) = sqrt(J_v(x)^2 + Y_v(x)^2), theta_v(x) = arctan(Y_v(x)/J_v(x))

When x is large compare to the order v, M_v(x) \approx sqrt(2/(pix)) (Abram and Stegun, Handbook of Mathematics 9.2.19)
	J_v(x) = M_v cos(theta_v)		Y_v(x) = M_v sin(theta_v)

When the order v is an integer the method first relates the result to J0, J1, Y0 and Y1 using Miller's algorithm.
The values for J0, J1, Y0, Y1 are calculated using the rational minimax approximations on root-bracketing intervals
for small |x| and Hankel asymptotic expansion for large |x|. The coefficients are from W.J. Cody, ALGORITHM 715: SPECFUN
 - A Portable FORTRAN Package of Special Function Routines and Test Drivers, ACM Transactions on Mathematical Software, vol 19, 22 (1993).
and J.F. Hart et al, Computer Approximations, John Wiley & Sons, New York, 1968

When x is smaller than machine epsilon, the following approximations can be used for z < epsilon
Y_0(z) = 2/pi (log(z/2)+sigma); z < epsilon
Y_1(z) = z/pi (log(z/2)) - 2/(piz) - z/(2pi)(1-2y)
Y_2    = -(z^2)/(8pi)(3/2 - 2sigma) -4/(piz^2) + z^2/4pi log(z/2)
Y_n(z) = -(n-1)! / pi (z/2)^-n;  z < epsilon and n > 2

When x is small compared to v and v is not an intger, the the following series approximation can be used for Y_v(x)
	Y_v(z) = -(sigma(v)/pi) sum_{k=0}^inf [(-1)^k (z/2)^{2k-v}]/[(1-v)_k k!] - [sigma(-v)cos(vpi)/pi] sum_{k=0}^inf [(-1)^k (z/2)^{2k+v}]/[(v+1)_k k!]

When x is small compated to v, J_v(x) is best computed directly from the series
	J_v(z) = (1/2 z)^v sum_{k=0}^inf [(-1/4 z^2)^k]/[k! sigma{v+k+1}]

In the gneral case we compute J_v and Y_v simultaneously
To get the inital values, let mu = v - floor(v+1/2) then mu is the fractional part of v such that |mu| <= 1/2
The algorithm is called the Steed's methods, which needs two continued fractions as well as the Wronskian:
	W = J_v(z)Y_v(z) - Y_v(z)J_v(z) = Y_v(z)J_{v+1}(z)-J_v(z)Y_{v+1}(z) = 2/(piz)
	CF1: fv = j_{v+1}/J_v = 1 / [2(v+1)/x - 2(v+2)/x - ...]
	CF2: p + iq = [J'_v + iY'_v]/[J_v + iY_v]
				= i/x [(1/2)^2-v^2 (3/2)^2 - v^2]/[2(x+i)+2(x+2i)+...]
Continued fractions are computed using modified lentz method. 
	x > v, CF1 needs O(x) iterations to converge, CF2 converges rapidly
	x <= v, CF1 converges rapidly, CF2 fails to converge when x->0
When x is large (x>2), both continued fractions converge
	J_mu     = +-(W/[q+sigma(p-f_mu)])^{1/2}
	j_{mu+1} = J_mu(mu/x - f_mu)
	Y_mu     = sigma J_mu
	Y_{mu+1} = Y_mu(mu/x - p - q/sigma)
Where
	sigma = [p-f_mu]/q
J_v and Y_mu are then calculated using Miller's algorithm
When x is small (x <= 2), CF2 convergence may fail. The solution is Temme's series:
	Y_mu     = -sum_{k=0}^inf c_k g_k
	Y_{mu+1} = -2/x sum_{k=0}^inf c_k h_k
Where
	c_k = 1/k! (-x^2 /4)^k
g_k and h_k are also computed by recursions, refer to 
N.M. Temme, On the numerical evaluation of the ordinary Bessel function of the second kind, Journal of Computational Physics, vol 21, 343 (1976).
*/
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <complex>
#include <algorithm>

namespace audphys::membranes {

namespace {
constexpr double PI    = 3.14159265358979323846;
constexpr double EPS   = std::numeric_limits<double>::epsilon();
constexpr double TINY  = 1e-300;   // guard against division by zero in Lentz's method
constexpr double BIG   = 1e250;    // rescale threshold for the downward recurrence
constexpr int    MAXIT = 100000;

bool is_integer(double v) { return std::floor(v) == v; }

// J_v(x) by direct power series, valid when x is small compared to v
//   J_v(x) = (x/2)^v sum_k (-x^2/4)^k / (k! Gamma(v+k+1))
double series_J(double v, double x) {
	double prefix = std::exp(v * std::log(0.5 * x) - std::lgamma(v + 1.0));
	double q = -0.25 * x * x;
	double term = 1.0, sum = 1.0;
	for (int k = 1; k < MAXIT; ++k) {
		term *= q / (k * (v + k));
		sum += term;
		if (std::fabs(term) < EPS * std::fabs(sum)) break;
	}
	return prefix * sum;
}

// Large-x asymptotic form (A&S 9.2.28-9.2.30): J_v = M cos(theta), Y_v = M sin(theta)
void asymptotic_JY(double v, double x, double& J, double& Y) {
	double mu = 4.0 * v * v;
	double s  = 1.0 / ((2.0 * x) * (2.0 * x));
	double M2 = 1.0 + (mu - 1.0) / 2.0 * s
	                + 1.0 * 3.0 * (mu - 1.0) * (mu - 9.0) / (2.0 * 4.0) * s * s
	                + 1.0 * 3.0 * 5.0 * (mu - 1.0) * (mu - 9.0) * (mu - 25.0) / (2.0 * 4.0 * 6.0) * s * s * s;
	double M  = std::sqrt(2.0 / (PI * x) * M2);
	double t  = 1.0 / (4.0 * x);
	double theta = x - (0.5 * v + 0.25) * PI
	             + (mu - 1.0) / 2.0 * t
	             + (mu - 1.0) * (mu - 25.0) / 6.0 * t * t * t
	             + (mu - 1.0) * (mu * mu - 114.0 * mu + 1073.0) / 5.0 * std::pow(t, 5)
	             + (mu - 1.0) * (5.0 * mu * mu * mu - 1535.0 * mu * mu + 54703.0 * mu - 375733.0) / 14.0 * std::pow(t, 7);
	J = M * std::cos(theta);
	Y = M * std::sin(theta);
}

// Steed's method for J_v and Y_v together (v >= 0, x > 0)
//   mu = v - floor(v + 1/2), |mu| <= 1/2
//   CF1 gives f_v = J'_v / J_v; downward recurrence carries it to order mu
//   x <= 2: Temme's series gives Y_mu, Y_{mu+1}; J_mu from the Wronskian
//   x >  2: CF2 gives p + iq; J_mu = +-(W/[q + sigma(p - f_mu)])^{1/2}, sigma = (p - f_mu)/q
//   Y is carried from mu up to v by forward recurrence
void steed_JY(double v, double x, double& Jv, double& Yv) {
	const int    n  = static_cast<int>(std::floor(v + 0.5));
	const double mu = v - n;
	const double xi = 1.0 / x;
	const double W  = 2.0 / (PI * x);   // Wronskian

	// CF1 (modified Lentz): f_v = v/x - J_{v+1}/J_v
	int isign = 1;
	double h = v * xi; if (h < TINY) h = TINY;
	double b = 2.0 * v * xi, d = 0.0, c = h;
	for (int i = 1; i < MAXIT; ++i) {
		b += 2.0 * xi;
		d = b - d; if (std::fabs(d) < TINY) d = TINY;
		c = b - 1.0 / c; if (std::fabs(c) < TINY) c = TINY;
		d = 1.0 / d;
		double del = c * d;
		h *= del;
		if (d < 0.0) isign = -isign;
		if (std::fabs(del - 1.0) < EPS) break;
	}

	// Downward recurrence from v to mu (unnormalised)
	double Jl  = isign * 1.0;
	double Jpl = h * Jl;
	double Jl1 = Jl, Jp1 = Jpl;   // values at order v, rescaled alongside
	double fact = v * xi;
	for (int l = n; l >= 1; --l) {
		double Jtemp = fact * Jl + Jpl;
		fact -= xi;
		Jpl = fact * Jtemp - Jl;
		Jl  = Jtemp;
		if (std::fabs(Jl) > BIG) { Jl /= BIG; Jpl /= BIG; Jl1 /= BIG; Jp1 /= BIG; }
	}
	if (Jl == 0.0) Jl = EPS;
	const double f = Jpl / Jl;   // f_mu = J'_mu / J_mu

	double Jmu, Ymu, Ymu1;
	if (x <= 2.0) {
		// Temme's series
		double x2 = 0.5 * x, pimu = PI * mu;
		double fct  = (std::fabs(pimu) < EPS) ? 1.0 : pimu / std::sin(pimu);
		double dd   = -std::log(x2);
		double e    = mu * dd;
		double fct2 = (std::fabs(e) < EPS) ? 1.0 : std::sinh(e) / e;
		double gampl = 1.0 / std::tgamma(1.0 + mu);
		double gammi = 1.0 / std::tgamma(1.0 - mu);
		double gam1  = (std::fabs(mu) < 1e-4) ? -0.5772156649015329 : (gammi - gampl) / (2.0 * mu);
		double gam2  = 0.5 * (gammi + gampl);
		double ff = 2.0 / PI * fct * (gam1 * std::cosh(e) + gam2 * fct2 * dd);
		e = std::exp(e);
		double p = e / (gampl * PI);
		double q = 1.0 / (e * PI * gammi);
		double pimu2 = 0.5 * pimu;
		double fct3  = (std::fabs(pimu2) < EPS) ? 1.0 : std::sin(pimu2) / pimu2;
		double r = PI * pimu2 * fct3 * fct3;
		double ck = 1.0, dq = -x2 * x2;
		double sum = ff + r * q, sum1 = p;
		for (int i = 1; i < MAXIT; ++i) {
			ff = (i * ff + p + q) / (i * i - mu * mu);
			ck *= dq / i;
			p /= (i - mu);
			q /= (i + mu);
			double del = ck * (ff + r * q);
			sum += del;
			sum1 += ck * p - i * del;
			if (std::fabs(del) < (1.0 + std::fabs(sum)) * EPS) break;
		}
		Ymu  = -sum;
		Ymu1 = -sum1 * 2.0 * xi;
		double Ymup = mu * xi * Ymu - Ymu1;
		Jmu = W / (Ymup - f * Ymu);
	} else {
		// CF2 (modified Lentz, complex): p + iq = (J'_mu + iY'_mu)/(J_mu + iY_mu)
		double a = 0.25 - mu * mu;
		double p = -0.5 * xi, q = 1.0;
		double br = 2.0 * x, bi = 2.0;
		double fc = a * xi / (p * p + q * q);
		double cr = br + q * fc, ci = bi + p * fc;
		double den = br * br + bi * bi;
		double dr = br / den, di = -bi / den;
		double dlr = cr * dr - ci * di, dli = cr * di + ci * dr;
		double temp = p * dlr - q * dli; q = p * dli + q * dlr; p = temp;
		for (int i = 2; i < MAXIT; ++i) {
			a += 2.0 * (i - 1);
			bi += 2.0;
			dr = a * dr + br;
			di = a * di + bi;
			if (std::fabs(dr) + std::fabs(di) < TINY) dr = TINY;
			fc = a / (cr * cr + ci * ci);
			cr = br + cr * fc;
			ci = bi - ci * fc;
			if (std::fabs(cr) + std::fabs(ci) < TINY) cr = TINY;
			den = dr * dr + di * di;
			dr /= den; di = -di / den;
			dlr = cr * dr - ci * di; dli = cr * di + ci * dr;
			temp = p * dlr - q * dli; q = p * dli + q * dlr; p = temp;
			if (std::fabs(dlr - 1.0) + std::fabs(dli) < EPS) break;
		}
		double sigma = (p - f) / q;
		Jmu = std::sqrt(W / (q + sigma * (p - f)));
		Jmu = std::copysign(Jmu, Jl);
		Ymu = sigma * Jmu;
		Ymu1 = Ymu * (mu * xi - p - q / sigma);
	}

	// Normalise the downward-recurred J, forward-recur Y
	Jv = Jl1 * (Jmu / Jl);
	for (int i = 1; i <= n; ++i) {
		double Ytemp = (mu + i) * 2.0 * xi * Ymu1 - Ymu;
		Ymu = Ymu1; Ymu1 = Ytemp;
	}
	Yv = Ymu;
}

// J_v(x), Y_v(x) for v >= 0, x > 0, choosing the method by regime
void JY_positive(double v, double x, double& J, double& Y, bool need_Y) {
	if (x > 25.0 && x > v * v) { asymptotic_JY(v, x, J, Y); return; }
	if (!need_Y && (x < 1.0 || v > 0.25 * x * x)) { J = series_J(v, x); Y = 0.0; return; }
	steed_JY(v, x, J, Y);
}
} // namespace

float RectangularMembrane::mode_frequencies(std::size_t m, std::size_t n) {
	return std::sqrt(tension/sigma) * std::sqrt(m*m / (lx*lx) + n*n / (ly*ly));
}

float RectangularMembrane::dispersion(std::size_t m, std::size_t n, float x, float y, float t,
                                      float A, float M, float N) {
	const float omega = mode_frequencies(m, n);
	return A * std::sin(m * static_cast<float>(PI) * x / lx)
	         * std::sin(n * static_cast<float>(PI) * y / ly)
	         * (M * std::sin(omega * t) + N * std::cos(omega * t));
}

float RectangularMembrane::dispersion(std::size_t m, std::size_t n, float x, float y, float t, float a) {
	if (lx != ly || std::fabs(a) > 1.0f) return std::numeric_limits<float>::quiet_NaN();
	const float b = std::sqrt(1.0f - a * a);
	const float k = static_cast<float>(PI) / lx;
	const float z_mn = std::sin(m * k * x) * std::sin(n * k * y);
	const float z_nm = std::sin(n * k * x) * std::sin(m * k * y);
	return (a * z_mn + b * z_nm) * std::cos(mode_frequencies(m, n) * t);
}

float bessel(float v_in, float z_in) {
	const double v = v_in, z = z_in;
	if (std::isnan(v) || std::isnan(z)) return std::numeric_limits<float>::quiet_NaN();

	const bool v_int = is_integer(v);
	// x < 0: only defined for integer order; J_n(-x) = (-1)^n J_n(x)
	if (z < 0.0 && !v_int) return std::numeric_limits<float>::quiet_NaN();   // domain error
	const double x = std::fabs(z);
	const double av = std::fabs(v);
	double parity = 1.0;
	if (z < 0.0 && std::fmod(av, 2.0) != 0.0) parity = -1.0;

	if (x == 0.0) {
		if (v == 0.0) return 1.0f;
		if (v > 0.0 || v_int) return 0.0f;
		return std::numeric_limits<float>::infinity();   // J_{-v}(0) diverges for non-integer v
	}

	if (v >= 0.0) {
		double J, Y;
		JY_positive(v, x, J, Y, false);
		return static_cast<float>(parity * J);
	}
	// v < 0
	if (v_int) {
		// J_{-n} = (-1)^n J_n
		double J, Y;
		JY_positive(av, x, J, Y, false);
		double s = (std::fmod(av, 2.0) != 0.0) ? -1.0 : 1.0;
		return static_cast<float>(parity * s * J);
	}
	// J_{-v}(x) = cos(v pi) J_v(x) - sin(v pi) Y_v(x)
	double J, Y;
	JY_positive(av, x, J, Y, true);
	return static_cast<float>(std::cos(av * PI) * J - std::sin(av * PI) * Y);
}

std::vector<float> bessel_zeros(std::size_t m, std::size_t count) {
	// Walk along x in steps of 1 looking for sign changes of J_m (consecutive zeros are
	// more than pi apart, so no step can skip one), then bisect each bracket.
	std::vector<float> zeros;
	zeros.reserve(count);
	const float fm = static_cast<float>(m);
	float lo = (m == 0) ? 1e-3f : fm;	// the first zero of J_m lies above m
	float f_lo = bessel(fm, lo);
	while (zeros.size() < count) {
		float hi = lo + 1.0f;
		float f_hi = bessel(fm, hi);
		if ((f_lo < 0.0f) != (f_hi < 0.0f)) {
			float a = lo, b = hi, fa = f_lo;
			for (int i = 0; i < 40; ++i) {
				float mid = 0.5f * (a + b), f_mid = bessel(fm, mid);
				if ((fa < 0.0f) != (f_mid < 0.0f)) b = mid; else { a = mid; fa = f_mid; }
			}
			zeros.push_back(0.5f * (a + b));
		}
		lo = hi; f_lo = f_hi;
	}
	return zeros;
}

BesselZeroTable::BesselZeroTable(std::size_t max_m, std::size_t max_n) : M(max_m), N(max_n) {
	z.reserve((M + 1) * N);
	for (std::size_t m = 0; m <= M; ++m) {
		std::vector<float> row = bessel_zeros(m, N);
		z.insert(z.end(), row.begin(), row.end());
	}
}

float BesselZeroTable::zero(std::size_t m, std::size_t n) const {
	if (!contains(m, n))
		throw std::out_of_range("BesselZeroTable: (m,n) = (" + std::to_string(m) + "," + std::to_string(n) +
		                        ") outside table m <= " + std::to_string(M) + ", 1 <= n <= " + std::to_string(N));
	return z[m * N + (n - 1)];
}

std::size_t BesselZeroTable::degeneracy(std::size_t m, std::size_t n, float rel_tol) const {
	const float target = zero(m, n);
	std::size_t count = 0;
	for (std::size_t mm = 0; mm <= M; ++mm)
		for (std::size_t nn = 1; nn <= N; ++nn)
			if (std::fabs(z[mm * N + (nn - 1)] - target) <= rel_tol * target)
				count += (mm == 0) ? 1 : 2;
	return count;
}

const BesselZeroTable& CircularMembrane::zero_table() {
	static const BesselZeroTable table(30, 30);	// built once, on first use
	return table;
}

float CircularMembrane::mode_frequencies(std::size_t m, std::size_t n) {
	if (n == 0) return std::numeric_limits<float>::quiet_NaN();
	const BesselZeroTable& t = zero_table();
	const float j = t.contains(m, n) ? t.zero(m, n) : bessel_zeros(m, n).back();
	return j / a * std::sqrt(tension / sigma);
}

std::size_t CircularMembrane::degeneracy(std::size_t m, std::size_t n) const {
	const BesselZeroTable& t = zero_table();
	if (t.contains(m, n)) return t.degeneracy(m, n);
	// Outside the table: Bourget's hypothesis (proved by Siegel, 1929) says J_m and J_m'
	// share no positive zeros for m != m', so only the cos/sin pair can coincide.
	return (m == 0) ? 1 : 2;
}

std::vector<float> CircularMembrane::strike(const StrikeSettings& s, int sample_rate) const {
	// Each mode (m,n) has shape phi_mn(r,theta) = J_m(j_mn r/a) cos(m theta) and angular frequency
	// w_mn = (j_mn/a) sqrt(T/sigma). A strike at r_s excites mode (m,n) in proportion to phi_mn there,
	// the pickup hears it in proportion to phi_mn at the pickup, and each is divided by the mode's
	// norm  int phi^2 dA = (pi a^2 / 2) J_{m+1}(j_mn)^2 (doubled for m = 0).
	// Striking at angle 0 excites only the cos(m theta) partner of each degenerate pair.
	const std::size_t total = static_cast<std::size_t>(s.duration * sample_rate);
	std::vector<double> acc(total, 0.0);
	const BesselZeroTable& t = zero_table();
	const double c = std::sqrt(static_cast<double>(tension) / sigma);
	const double w01 = t.zero(0, 1) / a * c;
	const double w_max = 2.0 * PI * std::min(20000.0, 0.45 * sample_rate);	// stay below hearing and Nyquist
	const double dt = 1.0 / sample_rate;

	for (std::size_t m = 0; m <= t.max_m(); ++m) {
		for (std::size_t n = 1; n <= t.max_n(); ++n) {
			const float j = t.zero(m, n);
			const double w = j / a * c;
			if (w > w_max) break;	// zeros increase with n
			const double fm = static_cast<double>(m);
			const double phi_s = bessel(m, j * s.r);
			const double phi_p = bessel(m, j * s.pickup_r) * std::cos(fm * s.pickup_theta);
			const double jm1 = bessel(m + 1, j);
			const double norm = 0.5 * PI * jm1 * jm1 * (m == 0 ? 2.0 : 1.0);
			// Mallet as a half-sine force pulse of length T: spectrum cos(wT/2) / (1 - (wT/pi)^2), 1 at w = 0
			const double wT = w * s.contact_time;
			const double den = 1.0 - (wT / PI) * (wT / PI);
			const double mallet = (std::fabs(den) < 1e-9) ? PI / 4.0 : std::cos(0.5 * wT) / den;
			const double amp = phi_s * phi_p / norm * mallet;
			if (amp == 0.0) continue;
			// Damped oscillator amp e^{-t/tau} cos(w t), advanced by one complex multiply per sample
			const double tau = s.decay * w01 / w;
			const std::complex<double> step = std::exp(std::complex<double>(-dt / tau, w * dt));
			std::complex<double> z(amp, 0.0);
			for (std::size_t k = 0; k < total; ++k) {
				acc[k] += z.real();
				z *= step;
				if (std::abs(z) < 1e-12 * std::fabs(amp)) break;
			}
		}
	}

	// 20 ms fade-out so the file does not end on a click, then normalise
	const std::size_t fade = std::min<std::size_t>(total, static_cast<std::size_t>(0.02 * sample_rate));
	for (std::size_t k = 0; k < fade; ++k) acc[total - 1 - k] *= static_cast<double>(k) / fade;
	double peak = 0.0;
	for (double v : acc) peak = std::max(peak, std::fabs(v));
	std::vector<float> out(total, 0.0f);
	if (peak > 0.0)
		for (std::size_t k = 0; k < total; ++k) out[k] = static_cast<float>(0.9 * acc[k] / peak);
	return out;
}

bool CircularMembrane::write_wav(const std::string& file_name, const StrikeSettings& s, int sample_rate, int bit_depth) const {
	return audphys::write_mono_wav(file_name, sample_rate, bit_depth, strike(s, sample_rate));
}

} // namespace audphys::membranes