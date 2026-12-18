#pragma once
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <vector>
	/*
	Method begins with: stopping tolerance TOL > 0 and points a and b such that f(a)f(b) < 0
	At each iteration the method maintains a,b,c such that b \neq c and
	1. f(b)f(c) < 0 so that a solution lies between b and c if f is continuous
	2. |f(b)| <= |f(c)| so that b can be regarded as the current approximate solution
	3. either a is distinct from b and c, or a = c and is the immediate past value of b

	Each iteration processeds as follow:
	1. if |b-c| <= TOL then the method returns b as the approximate solution
	2. Otherwise, the method determines a trial point b* as follows:
		i. If a = c, then b is determined by linear secant interpolation b* = (af(b)-bf(a))/(f(b)-f(a))
		ii. Otherwise a,b, and c are distinct, and b* is determined using inverse quadratic interpolation:
			- Determine alpha, beta, gamma such that p(y) = alpha y^2 + beta y + gamma satisfies p(f(a)) = a,
			  p(f(b)) = b, p(f(c)) = c
			- Set b* = gamma
	3. If necessary, b* is adjusted or replaced with bisection point
	4. Once b* is finalized, a,b,c and b* are used to determiend the new values of a,b,c

	Rules for step 3:
	Write m = 1/2(c-b) for the step from b to the middle of the bracket. Let delta = 2 epsilon |b| + 1/2 TOL
	be the smallest step worth taking where epsilon \approx 2.2 * 10^-16 is the gap between neighboring float values near 1
	1. Only interpolate if the last step helped. Interpolation is attempted only if |f(a)| > |f(b)| meaning the previous step
	   actually reduced |f|, and the step taken two iterations ago was at least delta. Otherwise b* = b + m, a bisection step
	2. The trial point must stay in the near part of the bracket. b* is accepted only if it lies between b and the point three 
	   quarters of the way from b to c also b* - b has same sign as c-b,
	   									|b* - b| < 3/4 |c-b|
	   Interpolation can throw a point outside the bracket, or almost onto its fare end, which wastes the step
	3. The steps must keep shrinking. b* is also accepted only if 
										|b* - b| < 1/2 |e|
	   where e is the step taken two iterations earlier. This forces the step size to at least halve every two iterations, which
	   is as fast bisection. If interpolation is slow, this rule hands over to bisection
	4. Adjustment. If the accepted step is smaller than delta, its lengthened to exactly delta, toward c:
										b* = b + delta * sign(m)
	
	Rules for step 4
	1. The old best becomes the previous point, the trial point becomes the new best: a <- b then b <- b*
	2. If f(b) now has the same sign as f(c), the root is no longer between them. But the old b, now stored in a, had the 
	   opposite sign to c, so its on the other side of the root. Set c <- a, the step history is also reset here, e <- b-a 
	   because the bracket has changed shape.
	3. If |f(c)| < |f(b)| swap b and c and set a to the point that was b before the swap. After this swap, a=c, so the next iteration
	   has only two distinct points and uses the secant. 
	NOTE: 3/4 and 1/2 are choices not deep constants but ensures speed.
	*/

// True when a and b have opposite signs. Compares signs rather than testing a * b < 0, which
// underflows to 0 when both are tiny (1e-170 * 1e-170) and then reports no sign change.
template<class T>
bool opposite_signs(T a, T b) { return (a < 0) != (b < 0) && a != 0 && b != 0; }

// T is float or double, deduced from x0 and x1
template<class F, class T>
T brent(F f, T x0, T x1, T TOL, std::size_t N) {
	const T eps = std::numeric_limits<T>::epsilon();
	
	T fx0 = f(x0), fx1 = f(x1);
	if (std::isnan(fx0) || std::isnan(fx1)) throw std::invalid_argument("Brent Method: f is NaN at an end of the bracket");
	if (fx0 == 0.0) return x0;
	if (fx1 == 0.0) return x1;
	if (!opposite_signs(fx0, fx1)) throw std::invalid_argument("Brent Method: fx0 and fx1 must have opposite signs");
	T best = x1, fbest = fx1, other = x0, fother = fx0;
	if (std::abs(fx0) < std::abs(fx1)) { best = x0, fbest = fx0, other = x1, fother = fx1;}
	
	T prev = other, fprev = fother;


	//Iteration checking
	T d = other -best; //last step
	T e = d; //step before last
	for (std::size_t iter = 0; iter < N; ++iter) {
		const T step = 0.5 * (other - best);
		const T delta = 2.0 * eps * std::abs(best) + 0.5 * TOL;
		//step 1
		if (fbest == 0.0 || std::abs(best - other) <= TOL + 4.0 * eps * std::abs(best)) return best;
		T candidate;
		if (std::abs(e) >= delta && std::abs(fprev) > std::abs(fbest)) {	// rule 1: interpolate only if the last step helped
			if (other == prev) {		// secant: b* = (af(b)-bf(a))/(f(b)-f(a))
				candidate = (prev * fbest - best * fprev) / (fbest - fprev);
			} else {					// inverse quadratic: b* = gamma
			// Determine alpha, beta, gamma such that p(y) = alpha y^2 + beta y + gamma 
			// satisfies p(f(a)) = a, p(f(b)) = b, p(f(c)) = c
			// Set b* = gamma
			// p(y) = a (y-fb)(y-fc)/(fa-fb)(fa-fc) + b (y-fa)(y-fc)/(fb-fa)(fb-fc) + c (y-fa)(y-fb)/(fc-fa)(fc-fb)
			// set y = 0 and solve for b
			// b* = a fbfc/(fa-fb)(fa-fc) + b fafc/(fb-fa)(fb-fc) + c fafb/(fc-fa)(fc-fb) 
				candidate = prev  * (fbest * fother) / ((fprev  - fbest) * (fprev  - fother))
				          + best  * (fprev * fother) / ((fbest  - fprev) * (fbest  - fother))
				          + other * (fprev * fbest)  / ((fother - fprev) * (fother - fbest));
			}
			const T trial = candidate - best;
			const bool toward_other = (trial > 0) == (step > 0);						// rule 2: direction
			if (toward_other && std::abs(trial) < 0.75 * std::abs(other - best)		// rule 2: near part
			                 && std::abs(trial) < 0.5 * std::abs(e)) {					// rule 3: shrinking
				e = d;  d = trial;			// accepted: shift the history
			} else {
				candidate = best + step;	// rejected: bisect
				d = e = step;
			}
		} else {
			candidate = best + step;		// rule 1 failed: bisect
			d = e = step;
		}
		if (std::abs(candidate - best) < delta) {			// rule 4: at least delta, toward c
			candidate = best + std::copysign(delta, step);
		}

		//step 4
		prev = best; fprev = fbest;
		best = candidate; fbest = f(candidate);
		if (std::isnan(fbest)) throw std::runtime_error("Brent Method: f returned NaN inside the bracket");

		if (fbest != 0.0 && !opposite_signs(fbest, fother)) {
			other = prev;  fother = fprev;
			d = e = best-prev;
		}

		if (std::abs(fother) < std::abs(fbest)) {
			T temp = best, ftemp = fbest;
			best = other; fbest = fother;
			other = temp; fother = ftemp;
			prev = temp; fprev = ftemp;
		}
	}
	throw std::runtime_error("Brent method did not converge");
}


template <class F, class T>
std::vector<std::pair<T,T>> bracket_finder(F f, T lo, T hi, int steps) {
	if (steps < 1) throw std::invalid_argument("bracket_finder: steps must be >= 1");
	std::vector<std::pair<T,T>> out;
	const T h = (hi - lo) / steps;
	T a = lo, fa = f(a);
	if (fa == 0.0) out.emplace_back(a, a);
	for (int i = 1; i <= steps; ++i) {
		T b = lo + i * h, fb = f(b);
		if (fb == 0.0) out.emplace_back(b, b);          
		else if (opposite_signs(fa, fb)) out.emplace_back(a, b);
		a = b;
		fa = fb;
	}
	return out;
}

template<class F, class T>
T simpson(F f, T a, T b, std::size_t n) {
    if (n == 0) throw std::invalid_argument("simpson: n must be >= 1");
    T h = (b - a) / (2.0 * n);
    T oddSum = 0.0, evenSum = 0.0;
    for (std::size_t j = 1; j <= n; ++j) {
        oddSum += f(a + (2.0 * j - 1.0) * h);           // x_1, x_3, ..., x_{2n-1}
        if (j < n) evenSum += f(a + (2.0 * j) * h);     // x_2, x_4, ..., x_{2n-2}
    }
    return h / 3.0 * (f(a) + 4.0 * oddSum + 2.0 * evenSum + f(b));
}

inline double toAngular(double f) { return 2.0 * std::numbers::pi * f; }    // [hz to rad]
inline double fromAngular(double w) { return w / (2.0 * std::numbers::pi); }  // [rad to hz]
// ---- Gauss-Legendre quadrature ------------------------------------------------------------------
// Approximates int_{-1}^{1} f(x) dx by sum_i w_i f(x_i), with the n nodes x_i at the zeros of the
// Legendre polynomial P_n. Exact for polynomials up to degree 2n - 1, and for smooth (analytic)
// integrands the error falls faster than any power of n -- far better than Simpson's rule.
//
// Nodes: Newton's method on P_n, started from the estimate x_i ~ cos(pi (i + 3/4) / (n + 1/2)).
// P_n and its derivative come from Bonnet's recurrence
//     (k+1) P_{k+1}(x) = (2k+1) x P_k(x) - k P_{k-1}(x),   P_n'(x) = n (x P_n - P_{n-1}) / (x^2 - 1)
// Weights: w_i = 2 / ((1 - x_i^2) P_n'(x_i)^2).
// The Newton solve costs O(n^2), more than the integral itself, so each rule is computed once and
// kept (gauss_legendre_rule below); this function does the computing.
inline void gauss_legendre_compute(std::size_t n, std::vector<double>& x, std::vector<double>& w) {
	x.assign(n, 0.0);
	w.assign(n, 0.0);
	for (std::size_t i = 0; i < (n + 1) / 2; ++i) {  // nodes are symmetric: find half, mirror the rest
		double z = std::cos(std::numbers::pi * (i + 0.75) / (n + 0.5));
		double dp = 0.0;
		for (int iter = 0; iter < 100; ++iter) {
			double p0 = 1.0, p1 = z;
			for (std::size_t k = 1; k < n; ++k) {
				const double p2 = ((2.0 * k + 1.0) * z * p1 - k * p0) / (k + 1.0);
				p0 = p1; p1 = p2;
			}
			if (n == 1) { p1 = z; p0 = 1.0; }
			dp = n * (z * p1 - p0) / (z * z - 1.0);
			const double dz = p1 / dp;
			z -= dz;
			if (std::abs(dz) < 1e-16) break;
		}
		x[i] = -z;
		x[n - 1 - i] = z;
		w[i] = w[n - 1 - i] = 2.0 / ((1.0 - z * z) * dp * dp);
	}
}

struct GaussLegendreRule { std::vector<double> x, w; };

// The n-point rule, computed on first use and kept for the rest of the program. One cache for the
// whole program (an inline function's statics are shared by every file), locked so that threads
// rendering at once can share it. Rules above 4096 points are computed each time instead of kept
// (each kept rule holds 16 n bytes). Shared ownership: a rule handed out stays valid however many
// others are asked for meanwhile, by this thread (an integrand that integrates) or another.
inline std::shared_ptr<const GaussLegendreRule> gauss_legendre_rule(std::size_t n) {
	auto make = [n] {
		auto r = std::make_shared<GaussLegendreRule>();
		gauss_legendre_compute(n, r->x, r->w);
		return std::shared_ptr<const GaussLegendreRule>(std::move(r));
	};
	if (n > 4096) return make();
	static std::mutex lock;
	static std::map<std::size_t, std::shared_ptr<const GaussLegendreRule>> cache;
	std::lock_guard<std::mutex> guard(lock);
	auto& kept = cache[n];
	if (!kept) kept = make();
	return kept;
}

// The n nodes and weights on [-1, 1], copied from the kept rule
inline void gauss_legendre_nodes(std::size_t n, std::vector<double>& x, std::vector<double>& w) {
	const auto r = gauss_legendre_rule(n);
	x = r->x;
	w = r->w;
}

// int_a^b f(x) dx with an n-point Gauss-Legendre rule
template<class F>
double gauss_legendre(F f, double a, double b, std::size_t n) {
	const auto rule = gauss_legendre_rule(n);
	const GaussLegendreRule& r = *rule;
	const double half = 0.5 * (b - a), mid = 0.5 * (a + b);
	double sum = 0.0;
	for (std::size_t i = 0; i < n; ++i) sum += r.w[i] * f(mid + half * r.x[i]);
	return half * sum;
}
