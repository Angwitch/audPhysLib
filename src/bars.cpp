#include "audphys/bars.hpp"
#include "audphys/linalg.hpp"

namespace audphys::bars {

// ---- Dispersion ----------------------------------------------------------------
//
// The two governing equations (dimensionless, x in [0, 1], time dependence e^{i w t}):
//     W'' - Psi' + u^2 wbar^2 W = 0                        (shear force balance)
//     Psi'' + wbar^2 Psi + (s^2/u^2) (W' - Psi) = 0         (bending moment balance)
// Trying W = e^{lambda x} gives a quadratic in lambda^2 whose roots are -a^2 and b^2.

Dispersion dispersion(double wbar, double s2, double u2) {
	const double w2 = wbar * wbar;
	const double D  = std::sqrt(w2 * w2 * (1.0 - u2) * (1.0 - u2) + 4.0 * w2 * s2);
	const double a2 = 0.5 * ( w2 * (1.0 + u2) + D);
	const double b2 = 0.5 * (-w2 * (1.0 + u2) + D);  // negative above the cutoff
	return { std::sqrt(a2), std::sqrt(std::abs(b2)), b2 < 0.0 };
}

// Lower root of u^2 wbar^4 - X wbar^2 + a^4 = 0. It is the only branch on which a is the
// larger wave number, so it maps a in [0, inf) one-to-one onto wbar in [0, inf).
double wbar_from_a(double a, double s2, double u2) {
	const double a2 = a * a, a4 = a2 * a2;
	const double X  = a2 * (1.0 + u2) + s2;
	return std::sqrt(2.0 * a4 / (X + std::sqrt(X * X - 4.0 * u2 * a4)));  // X^2 >= 4u^2 a^4 always
}

// [115] read backwards: b^2 = a^2 - wbar^2 (1+u^2). Negative means above the cutoff.
Dispersion dispersion_at_a(double a, double s2, double u2) {
	const double w  = wbar_from_a(a, s2, u2);
	const double b2 = a * a - w * w * (1.0 + u2);
	return { a, std::sqrt(std::abs(b2)), b2 < 0.0 };
}

// wbar^2 recovered from the wave numbers alone [115]
static double wbar2_of(const Dispersion& d, double u2) {
	return d.above ? (d.a * d.a + d.b * d.b) / (1.0 + u2)
	               : (d.a * d.a - d.b * d.b) / (1.0 + u2);
}

// ---- Frequency equations ---------------------------------------------------------
// Each Table 9 / 10 equation is multiplied by its own denominator so it has no poles.
// Below the cutoff it is also divided by cosh b, so sinh b -> tanh b, cosh b -> 1, 1 -> sech b.

double freq_eq_below(Base base, double a, double b, double u2) {
	const double a2 = a * a, b2 = b * b, ab = a * b;
	const double P  = (b2 + u2 * a2) * (a2 + u2 * b2);
	const double sa = std::sin(a), ca = std::cos(a);
	const double th = std::tanh(b), sech = 1.0 / std::cosh(b);  // cosh overflow -> sech = 0, fine
	switch (base) {
	case Base::FF:
		return (a2 - b2) * (a2 + b2 + u2 * ab - ab) * (a2 + b2 - u2 * ab + ab) * sa * th
		     - 2.0 * ab * P * (ca - sech);
	case Base::CC:
		return (a2 - b2) * (u2 * a2 + u2 * b2 + u2 * ab - ab) * (u2 * a2 + u2 * b2 - u2 * ab + ab) * sa * th
		     - 2.0 * ab * P * (ca - sech);
	case Base::HH:
		return sa;  // sinh b > 0, so sin a sinh b = 0 exactly when sin a = 0
	case Base::CF: {
		const double N = a2 * a2 + a2 * a2 * u2 * u2 + 4.0 * u2 * a2 * b2 + b2 * b2 * u2 * u2 + b2 * b2;
		return (a2 - b2) * P * sa * th - ab * N * ca - 2.0 * ab * P * sech;
	}
	}
	return 0.0;
}

double freq_eq_above(Base base, double a, double bt, double u2) {
	const double a2 = a * a, t2 = bt * bt, ab = a * bt;
	const double Q  = (u2 * a2 - t2) * (a2 - u2 * t2);
	const double sa = std::sin(a), ca = std::cos(a), sb = std::sin(bt), cb = std::cos(bt);
	switch (base) {
	case Base::FF: {
		const double k = (a2 - t2) * (a2 - t2) + (ab * u2 - ab) * (ab * u2 - ab);
		return (a2 + t2) * k * sa * sb - 2.0 * ab * Q * (ca * cb - 1.0);
	}
	case Base::CC: {
		const double k = (u2 * a2 - u2 * t2) * (u2 * a2 - u2 * t2) + (u2 * ab - ab) * (u2 * ab - ab);
		return (a2 + t2) * k * sa * sb - 2.0 * ab * Q * (ca * cb - 1.0);
	}
	case Base::HH:
		return sa * sb;  // second spectrum: roots where ~b = n pi as well as a = n pi
	case Base::CF: {
		const double N = a2 * a2 + a2 * a2 * u2 * u2 - 4.0 * u2 * a2 * t2 + t2 * t2 * u2 * u2 + t2 * t2;
		return (a2 + t2) * Q * sa * sb - ab * N * ca * cb - 2.0 * ab * Q;
	}
	}
	return 0.0;
}

double freq_eq(Base base, double a, double s2, double u2) {
	const Dispersion d = dispersion_at_a(a, s2, u2);
	return d.above ? freq_eq_above(base, a, d.b, u2) : freq_eq_below(base, a, d.b, u2);
}

// ---- Geometries and BC -------------------------------------------------------------
//
// For each W column, Psi follows from the shear equation: Psi' = W'' + u^2 wbar^2 W.
//   W = sin ax, cos ax           ->  Psi = alpha cos ax, -alpha sin ax,  alpha = (a^2 - u^2 wbar^2)/a
//   W = e^{-bx}, e^{-b(1-x)}     ->  Psi = -beta e^{-bx}, beta e^{-b(1-x)},  beta = (b^2 + u^2 wbar^2)/b
//   W = sin ~bx, cos ~bx (above) ->  same as sin/cos with ~alpha = (~b^2 - u^2 wbar^2)/~b

Mat4 basis(double x, const Dispersion& d, double u2) {
	Mat4 B{};
	const double a = d.a, b = d.b;
	const double uw2 = u2 * wbar2_of(d, u2);

	const double al = (a * a - uw2) / a;
	const double sa = std::sin(a * x), ca = std::cos(a * x);
	B[0][0] = sa;  B[1][0] = a * ca;   B[2][0] = al * ca;   B[3][0] = -al * a * sa;
	B[0][1] = ca;  B[1][1] = -a * sa;  B[2][1] = -al * sa;  B[3][1] = -al * a * ca;

	if (!d.above) {
		const double be = (b * b + uw2) / b;
		const double e1 = std::exp(-b * x), e2 = std::exp(-b * (1.0 - x));
		B[0][2] = e1;  B[1][2] = -b * e1;  B[2][2] = -be * e1;  B[3][2] = be * b * e1;
		B[0][3] = e2;  B[1][3] =  b * e2;  B[2][3] =  be * e2;  B[3][3] = be * b * e2;
	} else {
		const double bt = (b * b - uw2) / b;
		const double sb = std::sin(b * x), cb = std::cos(b * x);
		B[0][2] = sb;  B[1][2] = b * cb;   B[2][2] = bt * cb;   B[3][2] = -bt * b * sb;
		B[0][3] = cb;  B[1][3] = -b * sb;  B[2][3] = -bt * sb;  B[3][3] = -bt * b * cb;
	}
	return B;
}

// Two conditions per end. Bending moment ~ Psi', shear force ~ W' - Psi.
//   Free:    Psi' = 0, W' - Psi = 0      Clamped: W = 0, Psi = 0
//   Hinged:  W = 0,    Psi' = 0          Sliding: Psi = 0, W' - Psi = 0
std::array<std::array<double, 4>, 2> bc_rows(BoundaryConditions end, const Mat4& B) {
	std::array<double, 4> shear{};
	for (int j = 0; j < 4; ++j) shear[j] = B[1][j] - B[2][j];
	switch (end) {
	case BoundaryConditions::Free:    return { B[3], shear };
	case BoundaryConditions::Clamped: return { B[0], B[2] };
	case BoundaryConditions::Hinged:  return { B[0], B[3] };
	case BoundaryConditions::Sliding: return { B[2], shear };
	}
	return {};
}

Mat4 build_F(BoundaryConditions left, BoundaryConditions right, const Dispersion& d, double u2) {
	const auto L = bc_rows(left,  basis(0.0, d, u2));
	const auto R = bc_rows(right, basis(1.0, d, u2));
	return { L[0], L[1], R[0], R[1] };
}

// ---- Modal machinery ---------------------------------------------------------------

// Drop row r; the remaining three rows' generalized cross product, v_j = (-1)^j minor(r, j),
// is orthogonal to all three. At a root, row r is a combination of them, so v solves F v = 0.
std::array<double, 4> null_vector(const Mat4& F) {
	std::array<double, 4> best{};
	double best_norm = -1.0;
	for (int r = 0; r < 4; ++r) {
		std::array<double, 4> v{};
		double norm = 0.0;
		for (int j = 0; j < 4; ++j) {
			v[j] = ((j % 2) ? -1.0 : 1.0) * minor3(F, r, j);
			norm = std::max(norm, std::abs(v[j]));
		}
		if (norm > best_norm) { best_norm = norm; best = v; }
	}
	// Scale so the largest entry is +1: same shape every time, sign included.
	int k = 0;
	for (int j = 1; j < 4; ++j) if (std::abs(best[j]) > std::abs(best[k])) k = j;
	const double scale = best[k];
	for (double& c : best) c /= scale;
	return best;
}

double residual(const Mat4& F, const std::array<double, 4>& C) {
	double cmax = 0.0;
	for (double c : C) cmax = std::max(cmax, std::abs(c));
	double worst = 0.0;
	for (const auto& row : F) {
		double dot = 0.0, rmax = 0.0;
		for (int j = 0; j < 4; ++j) { dot += row[j] * C[j]; rmax = std::max(rmax, std::abs(row[j])); }
		if (rmax > 0.0) worst = std::max(worst, std::abs(dot) / (rmax * cmax));
	}
	return worst;
}

std::array<double, 2> mode_eval(const std::array<double, 4>& C, const Dispersion& d, double u2, double x) {
	const Mat4 B = basis(x, d, u2);
	double W = 0.0, Psi = 0.0;
	for (int j = 0; j < 4; ++j) { W += B[0][j] * C[j]; Psi += B[2][j] * C[j]; }
	return { W, Psi };
}

std::vector<double> scan_roots(Base base, double s2, double u2, double wbar_max) {
	using BC = BoundaryConditions;
	const BC left  = (base == Base::FF) ? BC::Free : (base == Base::HH) ? BC::Hinged : BC::Clamped;
	const BC right = (base == Base::CC) ? BC::Clamped : (base == Base::HH) ? BC::Hinged : BC::Free;

	auto f = [&](double a) { return freq_eq(base, a, s2, u2); };
	const double a_max = dispersion(wbar_max, s2, u2).a;
	const double a_c   = critical_a(s2, u2);
	const double h     = 0.01;            // roots are ~pi apart in a; 0.01 cannot step over one
	const double gap   = 1e-9 * a_c;      // stay off the cutoff itself, where b = 0

	std::vector<double> roots;
	auto keep = [&](double r) {
		const Mat4 F = build_F(left, right, dispersion_at_a(r, s2, u2), u2);
		if (residual(F, null_vector(F)) < 1e-6) roots.push_back(r);
	};
	auto refine = [&](double x0, double x1) { return brent(f, x0, x1, 1e-13, std::size_t(200)); };
	auto scan = [&](double lo, double hi) {
		if (hi <= lo) return;
		const int steps = std::max(1, static_cast<int>(std::ceil((hi - lo) / h)));
		std::vector<double> x(std::size_t(steps) + 1), fx(x.size());
		for (std::size_t i = 0; i < x.size(); ++i) {
			x[i] = lo + (hi - lo) * double(i) / double(steps);
			fx[i] = f(x[i]);
		}
		for (std::size_t i = 0; i < x.size(); ++i) {
			if (fx[i] == 0.0) keep(x[i]);
			else if (i + 1 < x.size() && fx[i] * fx[i + 1] < 0.0) keep(refine(x[i], x[i + 1]));
		}
		for (std::size_t i = 1; i + 1 < x.size(); ++i) {
			if (!(fx[i - 1] * fx[i] > 0.0 && fx[i] * fx[i + 1] > 0.0)) continue;
			if (std::abs(fx[i]) > std::abs(fx[i - 1]) || std::abs(fx[i]) > std::abs(fx[i + 1])) continue;
			const double sg = fx[i] > 0.0 ? 1.0 : -1.0;
			auto g = [&](double t) { return sg * f(t); };
			const double phi = 0.5 * (std::sqrt(5.0) - 1.0);
			double p = x[i - 1], q = x[i + 1];
			double c1 = q - phi * (q - p), c2 = p + phi * (q - p), g1 = g(c1), g2 = g(c2);
			for (int it = 0; it < 80; ++it) {
				if (g1 < 0.0 || g2 < 0.0) break;
				if (g1 < g2) { q = c2; c2 = c1; g2 = g1; c1 = q - phi * (q - p); g1 = g(c1); }
				else         { p = c1; c1 = c2; g1 = g2; c2 = p + phi * (q - p); g2 = g(c2); }
			}
			const double m = g1 < g2 ? c1 : c2;
			if (std::min(g1, g2) < 0.0) { keep(refine(x[i - 1], m)); keep(refine(m, x[i + 1])); }
		}
	};
	scan(1e-3, std::min(a_max, a_c - gap));  // a = 0 is the rigid-body mode, excluded
	scan(a_c + gap, a_max);
	std::sort(roots.begin(), roots.end());
	roots.erase(std::unique(roots.begin(), roots.end(), [](double p, double q) { return std::abs(p - q) <= 1e-9 * std::max(1.0, q); }),
	            roots.end());
	return roots;
}

// ---- BarModes ----------------------------------------------------------------------

BarModes::BarModes(const Bar& bar_, BoundaryConditions left_, BoundaryConditions right_, double omega_max_)
	: bar(bar_), left(left_), right(right_), omega_max(omega_max_),
	  s2(bar_.get_s2()), u2(bar_.get_upsilon2()), c(bar_.get_wave_speed())
{
	using BC = BoundaryConditions;
	const double wbar_max = omega_max * bar.get_length() / c;

	auto is = [&](BC x, BC y) { return (left == x && right == y) || (left == y && right == x); };

	// Which base case, and whether we keep the symmetric (+1) or antisymmetric (-1) half of it.
	Base base = Base::FF;
	int half = 0;
	if      (is(BC::Free,    BC::Free))    { base = Base::FF; }
	else if (is(BC::Clamped, BC::Clamped)) { base = Base::CC; }
	else if (is(BC::Hinged,  BC::Hinged))  { base = Base::HH; }
	else if (is(BC::Clamped, BC::Free))    { base = Base::CF; }
	else if (is(BC::Sliding, BC::Sliding)) { base = Base::HH; }            // same frequencies as hinged-hinged
	else if (is(BC::Free,    BC::Sliding)) { base = Base::FF; half = +1; }
	else if (is(BC::Free,    BC::Hinged))  { base = Base::FF; half = -1; }
	else if (is(BC::Clamped, BC::Sliding)) { base = Base::CC; half = +1; }
	else if (is(BC::Clamped, BC::Hinged))  { base = Base::CC; half = -1; }
	else if (is(BC::Hinged,  BC::Sliding)) { base = Base::HH; half = +1; }

	std::vector<double> wbars;
	if (half == 0) {
		for (double root : scan_roots(base, s2, u2, wbar_max)) wbars.push_back(wbar_from_a(root, s2, u2));
	} else {
		// Full beam: twice as long, so slenderness 2s and wbar 2w, then keep modes of the right parity.
		const double s2f = 4.0 * s2;
		const BC endf = (base == Base::FF) ? BC::Free : (base == Base::CC) ? BC::Clamped : BC::Hinged;
		for (double af : scan_roots(base, s2f, u2, 2.0 * wbar_max)) {
			const Dispersion df = dispersion_at_a(af, s2f, u2);
			const auto Cf = null_vector(build_F(endf, endf, df, u2));
			double Wmax = 0.0, Pmax = 0.0;
			for (int i = 0; i <= 200; ++i) {
				const auto v = mode_eval(Cf, df, u2, i / 200.0);
				Wmax = std::max(Wmax, std::abs(v[0]));
				Pmax = std::max(Pmax, std::abs(v[1]));
			}
			const auto mid = mode_eval(Cf, df, u2, 0.5);
			const bool symmetric = std::abs(mid[1]) / Pmax < std::abs(mid[0]) / Wmax; // Psi(1/2) = 0
			if ((half > 0) == symmetric) wbars.push_back(0.5 * wbar_from_a(af, s2f, u2));
		}
	}

	// Hinged-hinged has one more mode, exactly at the cutoff: W = 0, Psi = constant (pure shear,
	// rotation with no sideways motion). It is the n = 0 member of the second spectrum ~b = n pi,
	// sitting at b = 0 where the scan above deliberately does not look. Found by comparison with an
	// independent finite-element model (verification/verify_scipy.py).
	const double wbar_c = critical_wbar(s2, u2);
	const bool shear_mode = is(BC::Hinged, BC::Hinged) && wbar_c <= wbar_max;
	if (shear_mode) wbars.push_back(wbar_c);

	std::sort(wbars.begin(), wbars.end());
	for (double wb : wbars) {
		if (shear_mode && wb == wbar_c) add_shear_mode(wb);
		else add_mode(wb);
	}
}

// W = 0, Psi = s: normalized so that integral (W^2 + Psi^2/s^2) dx = 1
void BarModes::add_shear_mode(double wbar_n) {
	a.push_back(critical_a(s2, u2));
	b.push_back(0.0);
	above.push_back(false);
	shear_only.push_back(1);
	w_bar.push_back(wbar_n);
	w.push_back(wbar_n * c / bar.get_length());
	res.push_back(0.0);  // satisfies W = 0 and Psi' = 0 at both ends exactly
	C.push_back({ 0.0, 0.0, 0.0, 0.0 });
}

// Mode shape for the requested ends at a known root
void BarModes::add_mode(double wbar_n) {
	const Dispersion d = dispersion(wbar_n, s2, u2);
	const Mat4 F = build_F(left, right, d, u2);
	auto Cn = null_vector(F);
	const double r = residual(F, Cn);

	const double m = simpson([&](double x) {
		const auto v = mode_eval(Cn, d, u2, x);
		return v[0] * v[0] + v[1] * v[1] / s2;
	}, 0.0, 1.0, std::size_t(400));
	for (double& cj : Cn) cj /= std::sqrt(m);

	a.push_back(d.a);
	b.push_back(d.b);
	above.push_back(d.above);
	shear_only.push_back(0);
	w_bar.push_back(wbar_n);
	w.push_back(wbar_n * c / bar.get_length());
	res.push_back(r);
	C.push_back(Cn);
}

// ---- Static compliance --------------------------------------------------------------------
//
// A unit force (toward +y) at xi; the deflection at x. With S = k'GA (w' - psi) the shear force and
// M = E I psi' the bending moment, statics is S' = -q, M' = -S, psi' = M / EI, w' = psi + S / k'GA.
// Integrating from x = 0 with unknown starting values u = (w0, psi0, M0, S0), and H = 1 past the load:
//     S(x)   = S0 - H
//     M(x)   = M0 - S0 x + (x - xi) H
//     psi(x) = psi0 + [M0 x - S0 x^2/2 + (x - xi)^2 H / 2] / EI
//     w(x)   = w0 + psi0 x + [M0 x^2/2 - S0 x^3/6 + (x - xi)^3 H / 6] / EI + [S0 x - (x - xi) H] / k'GA
// Two end conditions at each end fix u. If the ends let the bar move as a rigid body (free-free,
// free-sliding, free-hinged, sliding-sliding) there is no static answer and the bar has no compliance.
namespace {

// Rows of the quantities (w, psi, M, S) at x as linear functions of u, plus the load's contribution
struct Quantities { std::array<std::array<double, 4>, 4> row; std::array<double, 4> load; };

Quantities quantities(double x, double xi, double EI, double kGA) {
	const double H = x >= xi ? 1.0 : 0.0, d = (x - xi) * H;
	Quantities q{};
	q.row[0] = { 1.0, x, x * x / (2 * EI), -x * x * x / (6 * EI) + x / kGA };  // w
	q.row[1] = { 0.0, 1.0, x / EI, -x * x / (2 * EI) };                        // psi
	q.row[2] = { 0.0, 0.0, 1.0, -x };                                           // M
	q.row[3] = { 0.0, 0.0, 0.0, 1.0 };                                          // S
	q.load = { d * d * d / (6 * EI) - d / kGA, d * d / (2 * EI), d, -H };
	return q;
}

// Which two quantities vanish at an end: w = 0, psi = 1, M = 2, S = 3
std::array<int, 2> held(BoundaryConditions bc) {
	switch (bc) {
	case BoundaryConditions::Free:    return { 2, 3 };
	case BoundaryConditions::Clamped: return { 0, 1 };
	case BoundaryConditions::Hinged:  return { 0, 2 };
	case BoundaryConditions::Sliding: return { 1, 3 };
	}
	return { 0, 1 };
}

} // namespace

double static_compliance(const Bar& bar, BoundaryConditions left, BoundaryConditions right, double x, double xi) {
	const double L = bar.get_length();
	const double EI = bar.get_young_mod() * bar.get_inertia();
	const double kGA = bar.get_kprime() * bar.get_shear_mod() * bar.get_area();
	linalg::Matrix A(4, 4);
	linalg::Vector rhs(4, 0.0);
	const auto l = held(left), r = held(right);
	for (int k = 0; k < 2; ++k) A(std::size_t(k), std::size_t(l[std::size_t(k)])) = 1.0;  // at x = 0 the quantities are u itself
	const Quantities end = quantities(L, xi, EI, kGA);
	for (int k = 0; k < 2; ++k) {
		const int qn = r[std::size_t(k)];
		for (int j = 0; j < 4; ++j) A(std::size_t(2 + k), std::size_t(j)) = end.row[std::size_t(qn)][std::size_t(j)];
		rhs[std::size_t(2 + k)] = -end.load[std::size_t(qn)];
	}
	const linalg::Vector u = linalg::solve(A, rhs);  // throws if the bar can move rigidly
	const Quantities at = quantities(x, xi, EI, kGA);
	double w = at.load[0];
	for (int j = 0; j < 4; ++j) w += at.row[0][std::size_t(j)] * u[std::size_t(j)];
	return w;
}

// ---- As a part ----------------------------------------------------------------------

ModalModel modal_model(const BarModes& modes, double eta) {
	if (!(eta >= 0.0)) throw std::invalid_argument("bars::modal_model: loss factor must be >= 0");
	const double L = modes.length();
	const double mass = modes.mass();
	std::vector<double> w, a, m;
	for (std::size_t n = 0; n < modes.count(); ++n) {
		w.push_back(modes.omega(n));
		a.push_back(0.5 * eta * modes.omega(n));
		m.push_back(mass);
	}
	ModalModel model(std::move(w), std::move(a), std::move(m),
	                 [modes, L](std::size_t n, const Point& p) { return modes.W(n, p.x / L); });
	const Bar bar = modes.get_bar();
	const BoundaryConditions left = modes.get_left(), right = modes.get_right();
	// Held well enough to have a static deflection: no rigid translation or rotation left
	using BC = BoundaryConditions;
	auto loose = [](BC b) { return b == BC::Free || b == BC::Sliding; };
	const bool rigid = left != BC::Clamped && right != BC::Clamped &&
	                   ((loose(left) && loose(right)) || (left == BC::Free && right == BC::Hinged) || (left == BC::Hinged && right == BC::Free));
	if (!rigid)
		model.set_static_compliance([bar, left, right](const Point& p, const Point& q) {
			return static_compliance(bar, left, right, p.x, q.x);
		});
	return model;
}

ModalModel modal_model(const Bar& bar, BoundaryConditions left, BoundaryConditions right, double omega_max, double eta) {
	return modal_model(BarModes(bar, left, right, omega_max), eta);
}

double same_pitch_scale(double E_from, double rho_from, double E_to, double rho_to) {
	if (!(E_from > 0.0) || !(rho_from > 0.0) || !(E_to > 0.0) || !(rho_to > 0.0)) throw std::invalid_argument("bars::same_pitch_scale: need E, rho > 0");
	return std::sqrt((E_to / rho_to) / (E_from / rho_from));
}

} // namespace audphys::bars
