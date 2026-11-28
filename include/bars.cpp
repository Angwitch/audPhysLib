#include "bars.hpp"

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
	auto scan = [&](double lo, double hi) {
		if (hi <= lo) return;
		const int steps = std::max(1, static_cast<int>(std::ceil((hi - lo) / h)));
		for (const auto& [x0, x1] : bracket_finder(f, lo, hi, steps)) {
			const double r = (x0 == x1) ? x0 : brent(f, x0, x1, 1e-13, std::size_t(200));
			const Dispersion d = dispersion_at_a(r, s2, u2);
			if (residual(build_F(left, right, d, u2), null_vector(build_F(left, right, d, u2))) < 1e-6)
				roots.push_back(r);
		}
	};
	scan(1e-3, std::min(a_max, a_c - gap));  // a = 0 is the rigid-body mode, excluded
	scan(a_c + gap, a_max);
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

	std::sort(wbars.begin(), wbars.end());
	for (double wb : wbars) add_mode(wb);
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
	w_bar.push_back(wbar_n);
	w.push_back(wbar_n * c / bar.get_length());
	res.push_back(r);
	C.push_back(Cn);
}

// ---- Phase 2: modal synthesis -----------------------------------------------------

PlayBar::PlayBar(const Bar& bar, BoundaryConditions left, BoundaryConditions right,
                 double eta, float dt_, float x_listen, double w_max)
	: m(bar, left, right, std::min(w_max, std::numbers::pi / dt_)),
	  dt(dt_), L(bar.get_length()), mass(bar.get_rho() * bar.get_area() * bar.get_length())
{
	if (x_listen < 0.0f || x_listen > L) throw std::invalid_argument("PlayBar: x_listen outside [0, L]");
	const std::size_t n = m.count();
	tau.assign(n, 0.0); q.assign(n, 0.0); q_prev.assign(n, 0.0);
	c1.assign(n, 0.0); c2.assign(n, 0.0); b.assign(n, 0.0); kick.assign(n, 0.0);
	phi_contact.assign(n, 0.0); phi_listen.assign(n, 0.0);

	const double zeta = 0.5 * eta;
	for (std::size_t i = 0; i < n; ++i) {
		const double w  = m.omega(i);
		const double a  = zeta * w;                           // decay rate [1/s]
		const double wd = w * std::sqrt(1.0 - zeta * zeta);   // damped frequency
		const double R  = std::exp(-a * dt);
		const double th = wd * dt;
		tau[i]  = 1.0 / a;
		c1[i]   = 2.0 * R * std::cos(th);
		c2[i]   = R * R;
		b[i]    = dt * R * std::sin(th) / (wd * mass);        // times phi_contact * F
		kick[i] = std::exp(a * dt) * std::sin(th) / wd;       // q(-dt) = -kick * v for q(t) = v e^(-at) sin(wd t)/wd
		phi_listen[i] = m.W(i, x_listen / L);
	}
}

void PlayBar::set_contact(float x) {
	if (x < 0.0f || x > L) throw std::invalid_argument("PlayBar::set_contact: x outside [0, L]");
	x_contact = x;
	for (std::size_t i = 0; i < q.size(); ++i) phi_contact[i] = m.W(i, x / L);
}

void PlayBar::strike(float x, float J) {
	set_contact(x);
	for (std::size_t i = 0; i < q.size(); ++i)
		q_prev[i] -= kick[i] * (J / mass) * phi_contact[i];  // q unchanged: the bar is hit, not yet moved
}

void PlayBar::step(float F) {
	for (std::size_t i = 0; i < q.size(); ++i) {
		const double next = c1[i] * q[i] - c2[i] * q_prev[i] + b[i] * phi_contact[i] * F;
		q_prev[i] = q[i];
		q[i] = next;
	}
}

} // namespace audphys::bars
