#include "audphys/special.hpp"
#include "audphys/tools.hpp"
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

namespace audphys::special {

namespace {
constexpr double PI    = 3.14159265358979323846;
constexpr double EPS   = std::numeric_limits<double>::epsilon();
constexpr double TINY  = 1e-300;   // guard against division by zero in Lentz's method
constexpr double BIG   = 1e250;    // rescale threshold for the downward recurrence
constexpr int    MAXIT = 100000;

bool is_integer(double v) { return std::floor(v) == v; }

// cos(pi v) and sin(pi v) without roundoff at integers and half-integers. std::cos(2.5 * PI)
// returns ~3e-16 instead of 0, and the reflection formulas multiply that by Y_v, which is huge at
// small x: Y_{-2.5}(0.01) came out wrong by a factor of 1e4 before this.
double cospi(double v) {
	const double r = std::fmod(std::fabs(v), 2.0);  // exact
	if (r == 0.5 || r == 1.5) return 0.0;
	if (r == 0.0) return 1.0;
	if (r == 1.0) return -1.0;
	return std::cos(PI * r);
}
double sinpi(double v) {
	const double r = std::fmod(std::fabs(v), 2.0), s = v < 0.0 ? -1.0 : 1.0;
	if (r == 0.0 || r == 1.0) return 0.0;
	if (r == 0.5) return s;
	if (r == 1.5) return -s;
	return s * std::sin(PI * r);
}

// Temme's gamma combinations for |mu| <= 1/2:
//     gampl = 1/Gamma(1+mu),  gammi = 1/Gamma(1-mu)
//     gam1  = (gammi - gampl) / (2 mu),  gam2 = (gammi + gampl) / 2
// gam1 subtracts two nearly equal numbers when mu is small, so there it comes from the Taylor series
//     1/Gamma(1+z) = sum_k a_k z^k        (a_k = Abramowitz & Stegun 6.1.34's c_{k+1})
// which gives gam1 = -(a1 + a3 mu^2 + a5 mu^4 + ...) and gam2 = a0 + a2 mu^2 + ... with no cancellation.
void temme_gammas(double mu, double& gam1, double& gam2, double& gampl, double& gammi) {
	static constexpr double a[] = {
		1.0, 0.5772156649015329, -0.6558780715202538, -0.0420026350340952, 0.1665386113822915,
		-0.0421977345555443, -0.0096219715278770, 0.0072189432466630, -0.0011651675918591,
		-0.0002152416741149, 0.0001280502823882, -0.0000201348547807, -0.0000012504934821,
		0.0000011330272320 };
	if (std::fabs(mu) < 0.1) {
		const double m2 = mu * mu;
		double odd = 0.0, even = 0.0, p = 1.0;
		for (int k = 0; k + 1 < 14; k += 2) { even += a[k] * p; odd += a[k + 1] * p; p *= m2; }
		gam1 = -odd;
		gam2 = even;
		gampl = gam2 - mu * gam1;  // even part + mu * odd part
		gammi = gam2 + mu * gam1;
	} else {
		gampl = 1.0 / std::tgamma(1.0 + mu);
		gammi = 1.0 / std::tgamma(1.0 - mu);
		gam1 = (gammi - gampl) / (2.0 * mu);
		gam2 = 0.5 * (gammi + gampl);
	}
}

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

// e^{-x} I_v(x) by its power series, every term positive (no cancellation):
//   I_v(x) = (x/2)^v sum_k (x^2/4)^k / (k! Gamma(v+k+1))
// Used where x is small or below the order. There the Wronskian route subtracts two numbers of size
// v/x to get one of size 1, and loses about log10(v/x) digits (8 at v = 0.5, x = 1e-8).
double series_I_scaled(double v, double x) {
	const double prefix = std::exp(v * std::log(0.5 * x) - std::lgamma(v + 1.0) - x);
	const double q = 0.25 * x * x;
	double term = 1.0, sum = 1.0;
	for (int k = 1; k < MAXIT; ++k) {
		term *= q / (k * (v + k));
		sum += term;
		if (term < EPS * sum) break;
	}
	return prefix * sum;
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
	double Jl1 = Jl;              // value at order v, rescaled alongside
	double fact = v * xi;
	for (int l = n; l >= 1; --l) {
		double Jtemp = fact * Jl + Jpl;
		fact -= xi;
		Jpl = fact * Jtemp - Jl;
		Jl  = Jtemp;
		if (std::fabs(Jl) > BIG) { Jl /= BIG; Jpl /= BIG; Jl1 /= BIG; }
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
		double gam1, gam2, gampl, gammi;
		temme_gammas(mu, gam1, gam2, gampl, gammi);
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

// Hankel's asymptotic expansion (A&S 9.2.5-9.2.10) for 0 <= v < 2 and x >= 25:
//     J_v = sqrt(2/(pi x)) (P cos chi - Q sin chi),   Y_v = sqrt(2/(pi x)) (P sin chi + Q cos chi)
//     chi = x - (v/2 + 1/4) pi,   P - iQ ~ sum_k (-i)^k a_k / x^k,   a_k = prod_{j<=k} (4v^2 - (2j-1)^2) / (k! 8^k)
// summed until the terms stop shrinking (for these v and x the smallest is far below rounding).
// cos chi and sin chi are formed from cos x and sin x of the exact x: computing chi itself would round
// it to the spacing of doubles near x, an error of x * eps in the phase.
void hankel_JY(double v, double x, double& J, double& Y) {
	const double mu = 4.0 * v * v;
	double P = 1.0, Q = 0.0, term = 1.0, last = 1.0;
	for (int k = 1; k < 200; ++k) {
		const double next = term * (mu - (2.0 * k - 1.0) * (2.0 * k - 1.0)) / (k * 8.0 * x);
		if (std::fabs(next) >= last && k > 2) break;  // asymptotic: stop at the smallest term
		term = next;
		last = std::fabs(term);
		switch (k % 4) {              // (-i)^k: -i, -1, +i, +1  ->  Q +=, P -=, Q -=, P +=
		case 1: Q += term; break;
		case 2: P -= term; break;
		case 3: Q -= term; break;
		case 0: P += term; break;
		}
		if (last < 1e-17) break;
	}
	const double c = (0.5 * v + 0.25) * PI, cc = std::cos(c), sc = std::sin(c);
	const double cx = std::cos(x), sx = std::sin(x);
	const double cchi = cx * cc + sx * sc, schi = sx * cc - cx * sc;
	const double M = std::sqrt(2.0 / (PI * x));
	J = M * (P * cchi - Q * schi);
	Y = M * (P * schi + Q * cchi);
}

// x >= 25 and x > v: Hankel's expansion at orders mu and mu + 1 (mu = v - floor v), then forward
// recurrence  C_{w+1} = (2w/x) C_w - C_{w-1}  up to v, for J and Y alike. Below the turning point
// (order < x) neither solution dominates, so the recurrence is stable for both; it costs O(v), where
// Steed's continued fraction needs O(x) terms.
void large_x_JY(double v, double x, double& J, double& Y) {
	const int n = static_cast<int>(std::floor(v));
	const double mu = v - n;
	double J0, Y0, J1, Y1;
	hankel_JY(mu, x, J0, Y0);
	if (n == 0) { J = J0; Y = Y0; return; }
	hankel_JY(mu + 1.0, x, J1, Y1);
	for (int k = 1; k < n; ++k) {
		const double w = 2.0 * (mu + k) / x;
		const double J2 = w * J1 - J0, Y2 = w * Y1 - Y0;
		J0 = J1; J1 = J2; Y0 = Y1; Y1 = Y2;
	}
	J = J1; Y = Y1;
}

// J_v(x), Y_v(x) for v >= 0, x > 0, choosing the method by regime
void JY_positive(double v, double x, double& J, double& Y, bool need_Y) {
	if (x >= 25.0 && x > v) { large_x_JY(v, x, J, Y); return; }
	if (!need_Y && (x < 1.0 || v > 0.25 * x * x)) { J = series_J(v, x); Y = 0.0; return; }
	steed_JY(v, x, J, Y);
}

// ---- Modified Bessel functions I_v, K_v ---------------------------------------------------------
//
// I_v and K_v solve x^2 y'' + x y' - (x^2 + v^2) y = 0: the Bessel equation with the oscillation
// switched off, so I_v grows like e^x / sqrt(2 pi x) and K_v decays like sqrt(pi / 2x) e^-x.
// Plates need them: a bending wave has both oscillating (J) and evanescent (I) parts.
//
// Method (Temme 1975; the same structure as steed_JY above):
//   1. CF1, a continued fraction, gives f_v = I'_v / I_v.
//   2. Recurring downward from v to mu = v - round(v) (|mu| <= 1/2) gives f_mu, up to scale.
//   3. K_mu and K_{mu+1} directly: Temme's series for x <= 2, Steed's CF2 for x > 2.
//   4. The Wronskian  I_mu K'_mu - I'_mu K_mu = -1/x  then fixes I_mu:  I_mu = 1 / (x (f_mu K_mu - K'_mu)).
//   5. K recurs upward from mu to v (stable for K); I is rescaled from the downward pass.
// Everything is computed *scaled*: K e^x and I e^-x. Step 4 is unchanged by the scaling (the
// factors cancel), and the scaled values stay finite for x far beyond the ~709 where e^x overflows.
void IK_scaled(double v, double x, double& Is, double& Ks) {
	const int n = static_cast<int>(std::floor(v + 0.5));
	const double mu = v - n, mu2 = mu * mu;
	const double xi = 1.0 / x, xi2 = 2.0 * xi;

	// 1. CF1 by the modified Lentz method
	double h = v * xi; if (h < TINY) h = TINY;
	double b = xi2 * v, d = 0.0, c = h;
	for (int i = 1; i < MAXIT; ++i) {
		b += xi2;
		d = 1.0 / (b + d);
		c = b + 1.0 / c;
		const double del = c * d;
		h *= del;
		if (std::fabs(del - 1.0) < EPS) break;
	}

	// 2. Downward recurrence, unnormalised, rescaled if it grows too large
	double Il = TINY, Ipl = h * Il;
	double Il1 = Il;          // value at order v, rescaled alongside
	double fact = v * xi;
	for (int l = n; l >= 1; --l) {
		const double Itemp = fact * Il + Ipl;
		fact -= xi;
		Ipl = fact * Itemp + Il;
		Il = Itemp;
		if (std::fabs(Il) > BIG) { Il /= BIG; Ipl /= BIG; Il1 /= BIG; }
	}
	const double f = Ipl / Il;

	// 3. K_mu, K_{mu+1}, scaled by e^x
	double Kmu, Kmu1;
	if (x <= 2.0) {
		// Temme's series
		const double x2 = 0.5 * x, pimu = PI * mu;
		const double fct = (std::fabs(pimu) < EPS) ? 1.0 : pimu / std::sin(pimu);
		double dd = -std::log(x2), e = mu * dd;
		const double fct2 = (std::fabs(e) < EPS) ? 1.0 : std::sinh(e) / e;
		double gam1, gam2, gampl, gammi;
		temme_gammas(mu, gam1, gam2, gampl, gammi);
		double ff = fct * (gam1 * std::cosh(e) + gam2 * fct2 * dd);
		double sum = ff;
		e = std::exp(e);
		double p = 0.5 * e / gampl, q = 0.5 / (e * gammi), ck = 1.0;
		dd = x2 * x2;
		double sum1 = p;
		for (int i = 1; i < MAXIT; ++i) {
			ff = (i * ff + p + q) / (i * i - mu2);
			ck *= dd / i;
			p /= (i - mu);
			q /= (i + mu);
			const double del = ck * ff;
			sum += del;
			sum1 += ck * (p - i * ff);
			if (std::fabs(del) < std::fabs(sum) * EPS) break;
		}
		const double ex = std::exp(x);
		Kmu = sum * ex;
		Kmu1 = sum1 * xi2 * ex;
	} else {
		// Steed's CF2 (Temme's form for K)
		double bb = 2.0 * (1.0 + x), dd = 1.0 / bb, hh = dd, delh = dd;
		double q1 = 0.0, q2 = 1.0;
		const double a1 = 0.25 - mu2;
		double q = a1, cc = a1, a = -a1, s = 1.0 + q * delh;
		for (int i = 2; i < MAXIT; ++i) {
			a -= 2.0 * (i - 1);
			cc = -a * cc / i;
			const double qnew = (q1 - bb * q2) / a;
			q1 = q2; q2 = qnew;
			q += cc * qnew;
			bb += 2.0;
			dd = 1.0 / (bb + a * dd);
			delh = (bb * dd - 1.0) * delh;
			hh += delh;
			const double dels = q * delh;
			s += dels;
			if (std::fabs(dels / s) < EPS) break;
		}
		hh *= a1;
		Kmu = std::sqrt(PI / (2.0 * x)) / s;        // the e^-x factor is left out: this is e^x K_mu
		Kmu1 = Kmu * (mu + x + 0.5 - hh) * xi;
	}

	// 4. Wronskian fixes the scale of I
	const double Kpmu = mu * xi * Kmu - Kmu1;
	const double Imu = xi / (f * Kmu - Kpmu);
	Is = Imu * Il1 / Il;

	// 5. K upward from mu to v
	for (int i = 1; i <= n; ++i) {
		const double Ktemp = (mu + i) * xi2 * Kmu1 + Kmu;
		Kmu = Kmu1;
		Kmu1 = Ktemp;
	}
	Ks = Kmu;
}

// ---- Struve functions H_n -------------------------------------------------------------------------
// H_n is the response of the Bessel equation to a power-law forcing; in acoustics H_1 gives the
// reactance (the "mass" part) of a baffled piston's radiation impedance, Kinsler eq. 7.5.11.
// Three regimes, each used where it is accurate:
//   x <= 6        power series  H_n = sum_k (-1)^k (x/2)^(2k+n+1) / (Gamma(k+3/2) Gamma(k+n+3/2))
//                 (alternating; beyond x ~ 6 the terms grow large enough that cancellation costs digits)
//   6 < x <= big  integral  H_n = 2 (x/2)^n / (sqrt(pi) Gamma(n+1/2)) int_0^{pi/2} sin^{2n} t sin(x cos t) dt,
//                 a smooth integrand, so Gauss-Legendre converges very fast
//   large x       H_n = Y_n + (1/pi) sum_k Gamma(k+1/2) (x/2)^(n-2k-1) / Gamma(n+1/2-k), an asymptotic
//                 series summed until its terms stop shrinking
double struve_series(int n, double x) {
	const double h = 0.5 * x;
	double term = std::pow(h, n + 1) / (std::tgamma(1.5) * std::tgamma(n + 1.5));
	double sum = term;
	for (int k = 0; k < 500; ++k) {
		term *= -h * h / ((k + 1.5) * (k + n + 1.5));
		sum += term;
		if (std::fabs(term) < EPS * std::fabs(sum)) break;
	}
	return sum;
}

double struve_integral(int n, double x) {
	const std::size_t nodes = 2 * static_cast<std::size_t>(std::ceil(x)) + 40;
	const double integral = gauss_legendre([&](double t) {
		return std::pow(std::sin(t), 2 * n) * std::sin(x * std::cos(t));
	}, 0.0, 0.5 * PI, nodes);
	return 2.0 * std::pow(0.5 * x, n) / (std::sqrt(PI) * std::tgamma(n + 0.5)) * integral;
}

double struve_asymptotic(int n, double x) {
	double term = std::sqrt(PI) * std::pow(0.5 * x, n - 1) / std::tgamma(n + 0.5);
	double sum = term;
	for (int k = 0; k < 200; ++k) {
		const double next = term * (k + 0.5) * (n - 0.5 - k) * (2.0 / x) * (2.0 / x);
		if (std::fabs(next) >= std::fabs(term)) break;  // asymptotic: stop at the smallest term
		term = next;
		sum += term;
		if (std::fabs(term) < EPS * std::fabs(sum)) break;
	}
	double J, Y;
	JY_positive(n, x, J, Y, true);
	return Y + sum / PI;
}

} // namespace

double bessel(double v, double z) {
	if (std::isnan(v) || std::isnan(z)) return std::numeric_limits<double>::quiet_NaN();

	const bool v_int = is_integer(v);
	// x < 0: only defined for integer order; J_n(-x) = (-1)^n J_n(x)
	if (z < 0.0 && !v_int) return std::numeric_limits<double>::quiet_NaN();   // domain error
	const double x = std::fabs(z);
	const double av = std::fabs(v);
	double parity = 1.0;
	if (z < 0.0 && std::fmod(av, 2.0) != 0.0) parity = -1.0;

	if (x == 0.0) {
		if (v == 0.0) return 1.0;
		if (v > 0.0 || v_int) return 0.0;
		// J_{-v}(x) ~ (x/2)^{-v} / Gamma(1 - v) diverges for non-integer v, with the sign of Gamma(1 - v)
		return std::copysign(std::numeric_limits<double>::infinity(), std::tgamma(1.0 - av));
	}

	if (v >= 0.0) {
		double J, Y;
		JY_positive(v, x, J, Y, false);
		return parity * J;
	}
	// v < 0
	if (v_int) {
		// J_{-n} = (-1)^n J_n
		double J, Y;
		JY_positive(av, x, J, Y, false);
		double s = (std::fmod(av, 2.0) != 0.0) ? -1.0 : 1.0;
		return parity * s * J;
	}
	// J_{-v}(x) = cos(v pi) J_v(x) - sin(v pi) Y_v(x)
	double J, Y;
	JY_positive(av, x, J, Y, true);
	return cospi(av) * J - sinpi(av) * Y;
}

double neumann(double v, double x) {
	if (std::isnan(v) || std::isnan(x) || x < 0.0) return std::numeric_limits<double>::quiet_NaN();
	const double av = std::fabs(v);
	if (x == 0.0) {
		// Y_v(x) -> -inf for v >= 0. For v < 0 the reflection formulas below decide:
		// Y_{-n} = (-1)^n Y_n; at half-integers Y_{-v} = +-J_v -> 0; otherwise cos(v pi) Y_v dominates.
		const double inf = std::numeric_limits<double>::infinity();
		if (v >= 0.0) return -inf;
		if (is_integer(av)) return (std::fmod(av, 2.0) != 0.0) ? inf : -inf;
		if (cospi(av) == 0.0) return 0.0;
		return std::copysign(inf, -cospi(av));
	}
	double J, Y;
	JY_positive(av, x, J, Y, true);
	if (v >= 0.0) return Y;
	if (is_integer(av)) return (std::fmod(av, 2.0) != 0.0) ? -Y : Y;      // Y_{-n} = (-1)^n Y_n
	return sinpi(av) * J + cospi(av) * Y;                                  // Y_{-v} = sin(v pi) J_v + cos(v pi) Y_v
}


std::vector<double> bessel_zeros(std::size_t m, std::size_t count) {
	// Walk along x in steps of 1 looking for sign changes of J_m (consecutive zeros are about pi
	// apart, never closer than 2.4, so no step holds two), then refine each bracket with Brent.
	std::vector<double> zeros;
	zeros.reserve(count);
	const double fm = static_cast<double>(m);
	double lo = (m == 0) ? 1e-3 : fm;	// the first zero of J_m lies above m
	double f_lo = bessel(fm, lo);
	auto J = [&](double x) { return bessel(fm, x); };
	while (zeros.size() < count) {
		double hi = lo + 1.0;
		double f_hi = bessel(fm, hi);
		if ((f_lo < 0.0) != (f_hi < 0.0))
			zeros.push_back(brent(J, lo, hi, 1e-14, std::size_t(200)));
		lo = hi; f_lo = f_hi;
	}
	return zeros;
}

double bessel_i_scaled(double v, double x) {
	if (std::isnan(v) || std::isnan(x)) return std::numeric_limits<double>::quiet_NaN();
	const bool v_int = is_integer(v);
	if (x < 0.0) {
		if (!v_int) return std::numeric_limits<double>::quiet_NaN();
		const double s = (std::fmod(std::fabs(v), 2.0) != 0.0) ? -1.0 : 1.0;  // I_n(-x) = (-1)^n I_n(x)
		return s * bessel_i_scaled(v, -x);
	}
	const double av = std::fabs(v);
	if (x == 0.0) {
		if (v == 0.0) return 1.0;
		if (v > 0.0 || v_int) return 0.0;
		// I_{-v}(x) ~ (x/2)^{-v} / Gamma(1 - v), as for J
		return std::copysign(std::numeric_limits<double>::infinity(), std::tgamma(1.0 - av));
	}
	if ((v >= 0.0 || v_int) && (x <= 2.0 || x <= av)) return series_I_scaled(av, x);
	double I, K;
	IK_scaled(av, x, I, K);
	if (v >= 0.0 || v_int) return I;                  // I_{-n} = I_n
	// I_{-v} = I_v + (2/pi) sin(v pi) K_v; in scaled form K picks up e^{-2x}
	return I + (2.0 / PI) * sinpi(av) * K * std::exp(-2.0 * x);
}

double bessel_i(double v, double x) {
	const double s = bessel_i_scaled(v, x);
	return s * std::exp(std::fabs(x));
}

double bessel_k_scaled(double v, double x) {
	if (std::isnan(v) || std::isnan(x) || x < 0.0) return std::numeric_limits<double>::quiet_NaN();
	if (x == 0.0) return std::numeric_limits<double>::infinity();
	double I, K;
	IK_scaled(std::fabs(v), x, I, K);  // K_{-v} = K_v
	return K;
}

double bessel_k(double v, double x) {
	return bessel_k_scaled(v, x) * std::exp(-x);
}

double struve_h(int n, double x) {
	if (n < 0) throw std::invalid_argument("struve_h: order must be >= 0");
	if (std::isnan(x)) return x;
	if (x < 0.0) return ((n % 2 == 0) ? -1.0 : 1.0) * struve_h(n, -x);  // H_n(-x) = (-1)^(n+1) H_n(x)
	if (x == 0.0) return 0.0;
	if (x <= 6.0) return struve_series(n, x);
	if (x > 40.0 + double(n) * n) return struve_asymptotic(n, x);
	return struve_integral(n, x);
}

} // namespace audphys::special
