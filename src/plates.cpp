#include "audphys/plates.hpp"
#include "audphys/special.hpp"
#include "audphys/tools.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <numbers>
#include <vector>

namespace audphys::plates {

namespace {
const double PI = std::numbers::pi;
const double SQRT12 = std::sqrt(12.0);
}

// ---- Plate ---------------------------------------------------------------------------------

double Plate::long_wave_speed() const { return std::sqrt(E / (rho * (1.0 - v * v))); }
double Plate::bending_stiffness() const { return E * h * h * h / (12.0 * (1.0 - v * v)); }
double Plate::bending_wave_speed(double w) const { return std::sqrt(w * h * long_wave_speed() / SQRT12); }
double Plate::frequency(double k) const { return k * k * h * long_wave_speed() / SQRT12; }

// ---- Circular plate ------------------------------------------------------------------------
//
// At the edge (r = 1 in units of a, argument k = lambda) each part Z (J or I) contributes
//     W = Z,   W_r = k Z',   W_rr = k^2 Z''
// with Z' and Z'' from the recurrences and the Bessel equation:
//     J_m' = (m/x) J_m - J_{m+1},   I_m' = (m/x) I_m + I_{m+1},   Z'' = -Z'/x + (m^2/x^2 - s) Z
// (s = +1 for J, -1 for I). Since lap J = -k^2 J and lap I = +k^2 I, d/dr lap W = -s k^2 W_r.
// I grows like e^k, so its column is built from the scaled e^-k I values; the zeros don't move.

namespace {

struct EdgeValues { double W, Wr, M, V, scale; };

EdgeValues edge(bool is_J, std::size_t m, double k, double nu) {
	const double dm = double(m);
	const double Z = is_J ? special::bessel(dm, k) : special::bessel_i_scaled(dm, k);
	const double Z1 = is_J ? special::bessel(dm + 1.0, k) : special::bessel_i_scaled(dm + 1.0, k);
	const double s = is_J ? 1.0 : -1.0;
	const double dZ = dm / k * Z - s * Z1;
	const double d2Z = -dZ / k + (dm * dm / (k * k) - s) * Z;
	// Each column is divided by its own size: that cannot move the zeros of the determinant, and at
	// high order and small argument (J_69(0.2) ~ 1e-168) the raw product would underflow to exactly 0
	EdgeValues e;
	e.scale = is_J ? std::abs(Z) + std::abs(Z1) : Z;
	if (!(e.scale > 0.0)) e.scale = 1.0;
	e.W = Z / e.scale;
	e.Wr = k * dZ / e.scale;
	const double Wrr = k * k * d2Z / e.scale;
	e.M = Wrr + nu * (e.Wr - dm * dm * e.W);
	e.V = -s * k * k * e.Wr - (1.0 - nu) * dm * dm * (e.Wr - e.W);
	return e;
}

// The two edge conditions as rows (value for J, value for I)
void rows(BoundaryCondition bc, const EdgeValues& j, const EdgeValues& i, double r1[2], double r2[2]) {
	switch (bc) {
	case BoundaryCondition::Clamped:         r1[0] = j.W; r1[1] = i.W; r2[0] = j.Wr; r2[1] = i.Wr; break;
	case BoundaryCondition::SimplySupported: r1[0] = j.W; r1[1] = i.W; r2[0] = j.M;  r2[1] = i.M;  break;
	case BoundaryCondition::Free:            r1[0] = j.M; r1[1] = i.M; r2[0] = j.V;  r2[1] = i.V;  break;
	}
}

} // namespace

double CircularPlate::frequency_equation(std::size_t m, double k) const {
	const double nu = p.get_poisson();
	double r1[2] = { 0.0, 0.0 }, r2[2] = { 0.0, 0.0 };
	rows(bc, edge(true, m, k, nu), edge(false, m, k, nu), r1, r2);
	return r1[0] * r2[1] - r1[1] * r2[0];
}

std::vector<double> CircularPlate::lambdas(std::size_t m, double lambda_max) const {
	// Roots are about pi apart; a step of 0.05 cannot step over one. Start clear of lambda = 0, where a
	// free plate's rigid motions (m = 0, 1) make the determinant vanish, and below 0.9 m, where no mode of
	// order m lies (the first is above m for every edge) and the Bessel functions are vanishingly small.
	auto f = [&](double k) { return frequency_equation(m, k); };
	const double lo = std::max(0.2, 0.9 * double(m)), step = 0.05;
	std::vector<double> roots;
	if (lambda_max <= lo) return roots;
	const int steps = std::max(1, int(std::ceil((lambda_max - lo) / step)));
	for (const auto& [x0, x1] : bracket_finder(f, lo, lambda_max, steps))
		roots.push_back(x0 == x1 ? x0 : brent(f, x0, x1, 1e-14, std::size_t(200)));
	return roots;
}

double CircularPlate::lambda(std::size_t m, std::size_t n) const {
	if (n == 0) throw std::invalid_argument("CircularPlate::lambda: n counts roots from 1");
	double top = double(m) + 4.0 * double(n) + 4.0;
	std::vector<double> r = lambdas(m, top);
	while (r.size() < n) r = lambdas(m, top *= 2.0);
	return r[n - 1];
}

double CircularPlate::frequency(std::size_t m, std::size_t n) const {
	const double l = lambda(m, n);
	return l * l / (a * a) * std::sqrt(p.bending_stiffness() / p.mass_per_area());
}

double CircularPlate::radial_shape(std::size_t m, double k, double r) const {
	const double nu = p.get_poisson();
	double r1[2] = { 0.0, 0.0 }, r2[2] = { 0.0, 0.0 };
	const EdgeValues ej = edge(true, m, k, nu), ei = edge(false, m, k, nu);
	rows(bc, ej, ei, r1, r2);
	// A J + B I_scaled satisfies row 1 for (A, B) = (r1[1], -r1[0]); use row 2 if row 1 is all but zero
	double A = r1[1], B = -r1[0];
	if (std::abs(A) + std::abs(B) < 1e-12 * (std::abs(r2[0]) + std::abs(r2[1]))) { A = r2[1]; B = -r2[0]; }
	const double s = std::max(std::abs(A), std::abs(B));
	A /= s; B /= s;
	const double x = k * r / a, dm = double(m);
	// The edge used (scaled) e^-k I_m(k); at radius r the same column is e^-k I_m(x) = I_scaled(x) e^(x - k)
	return A * special::bessel(dm, x) / ej.scale + B * special::bessel_i_scaled(dm, x) * std::exp(x - k) / ei.scale;
}

ModalModel modal_model(const CircularPlate& plate, double omega_max, double eta) {
	if (!(eta >= 0.0)) throw std::invalid_argument("plates::modal_model: loss factor must be >= 0");
	const double a = plate.get_radius(), rh = plate.material().mass_per_area();
	const double scale = std::sqrt(plate.material().bending_stiffness() / rh) / (a * a);  // w = lambda^2 scale
	const double lambda_max = std::sqrt(omega_max / scale);
	struct Mode { std::size_t m; double lambda; bool sine; };
	std::vector<Mode> list;
	std::vector<double> w, al, mass;
	for (std::size_t m = 0;; ++m) {
		const std::vector<double> ls = plate.lambdas(m, lambda_max);
		if (double(m) > lambda_max + 4.0) break;  // the first root of order m lies above m
		if (ls.empty()) continue;
		for (double l : ls) {
			// rho h integral W^2 dA = rho h a^2 (pi, or 2 pi for m = 0) integral_0^1 W(rho a)^2 rho d rho
			const double I = gauss_legendre([&](double rho) {
				const double Wr = plate.radial_shape(m, l, rho * a);
				return Wr * Wr * rho;
			}, 0.0, 1.0, std::size_t(2.0 * l) + 40);
			const double mm = rh * a * a * (m == 0 ? 2.0 * PI : PI) * I;
			for (int partner = 0; partner < (m == 0 ? 1 : 2); ++partner) {
				list.push_back({ m, l, partner == 1 });
				w.push_back(l * l * scale);
				al.push_back(0.5 * eta * l * l * scale);
				mass.push_back(mm);
			}
		}
	}
	const CircularPlate pl = plate;
	ModalModel model(std::move(w), std::move(al), std::move(mass), [list, pl, a](std::size_t n, const Point& p) {
		const double r = std::hypot(p.x, p.y);
		if (r > a) return 0.0;
		const Mode& md = list[n];
		const double th = double(md.m) * std::atan2(p.y, p.x);
		return pl.radial_shape(md.m, md.lambda, r) * (md.sine ? std::sin(th) : std::cos(th));
	});
	if (plate.get_bc() == BoundaryCondition::Clamped) {
		// Biharmonic Green's function of the clamped disc (Michell / Almansi): in units of a, with points
		// as complex numbers z, q,
		//     G = a^2 / (16 pi D) [ |z - q|^2 ln(|z - q|^2 / |1 - z conj(q)|^2) + (1 - |z|^2)(1 - |q|^2) ]
		// (at the centre, a^2 / 16 pi D: the textbook clamped-plate point-load deflection)
		const double D = plate.material().bending_stiffness();
		model.set_static_compliance([a, D](const Point& p, const Point& q) {
			const std::complex<double> z(p.x / a, p.y / a), s(q.x / a, q.y / a);
			const double d2 = std::norm(z - s), e2 = std::norm(1.0 - z * std::conj(s));
			const double logterm = d2 > 0.0 ? d2 * std::log(d2 / e2) : 0.0;
			return a * a / (16.0 * PI * D) * (logterm + (1.0 - std::norm(z)) * (1.0 - std::norm(s)));
		});
	}
	return model;
}

// ---- Rectangular plate ---------------------------------------------------------------------

double RectangularPlate::frequency(std::size_t m, std::size_t n) const {
	const double km = double(m) * PI / lx, kn = double(n) * PI / ly;
	return (km * km + kn * kn) * std::sqrt(p.bending_stiffness() / p.mass_per_area());
}

ModalModel modal_model(const RectangularPlate& plate, double omega_max, double eta) {
	if (!(eta >= 0.0)) throw std::invalid_argument("plates::modal_model: loss factor must be >= 0");
	const double lx = plate.get_lx(), ly = plate.get_ly();
	const double mm = plate.material().mass_per_area() * lx * ly / 4.0;
	std::vector<double> w, al, mass;
	std::vector<std::pair<std::size_t, std::size_t>> mn;
	for (std::size_t m = 1; plate.frequency(m, 1) <= omega_max; ++m)
		for (std::size_t n = 1; plate.frequency(m, n) <= omega_max; ++n) {
			w.push_back(plate.frequency(m, n));
			al.push_back(0.5 * eta * plate.frequency(m, n));
			mass.push_back(mm);
			mn.emplace_back(m, n);
		}
	ModalModel model(std::move(w), std::move(al), std::move(mass), [mn, lx, ly](std::size_t k, const Point& p) {
		if (p.x < 0.0 || p.x > lx || p.y < 0.0 || p.y > ly) return 0.0;
		return std::sin(double(mn[k].first) * PI * p.x / lx) * std::sin(double(mn[k].second) * PI * p.y / ly);
	});
	// Static compliance: sum over modes of phi(p) phi(q) / (m w^2). Terms fall as 1/(m^2 + n^2)^2, so the
	// tail beyond 600 x 600 terms is ~1e-6 of the total.
	const RectangularPlate pl = plate;
	model.set_static_compliance([pl, lx, ly, mm](const Point& p, const Point& q) {
		const std::size_t N = 600;
		std::vector<double> sx(N + 1), sy(N + 1);
		for (std::size_t k = 1; k <= N; ++k) {
			sx[k] = std::sin(double(k) * PI * p.x / lx) * std::sin(double(k) * PI * q.x / lx);
			sy[k] = std::sin(double(k) * PI * p.y / ly) * std::sin(double(k) * PI * q.y / ly);
		}
		double g = 0.0;
		for (std::size_t m = 1; m <= N; ++m)
			for (std::size_t n = 1; n <= N; ++n) {
				const double wmn = pl.frequency(m, n);
				g += sx[m] * sy[n] / (mm * wmn * wmn);
			}
		return g;
	});
	return model;
}

// ---- Others --------------------------------------------------------------------------------

double chladni(double C, double p, std::size_t m, std::size_t n) {
	return C * std::pow(static_cast<double>(m) + 2.0 * static_cast<double>(n), p);
}

double EllipticalPlate::frequency() const {
	const double r = a / b;
	const double f = 0.291 * p.long_wave_speed() * p.get_thickness() / (a * a)
	               * std::sqrt(1.0 + (2.0 / 3.0) * r * r + r * r * r * r);
	return 2.0 * PI * f;
}

} // namespace audphys::plates
