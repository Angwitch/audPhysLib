#include "audphys/membranes.hpp"
#include "audphys/linalg.hpp"
#include "audphys/special.hpp"
#include "audphys/tools.hpp"

#include <numbers>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <complex>
#include <algorithm>

namespace audphys::membranes {

using special::bessel;
using special::bessel_zeros;
constexpr double PI = std::numbers::pi;

double RectangularMembrane::mode_frequencies(std::size_t m, std::size_t n) const {
	// k_mn = pi sqrt((m/Lx)^2 + (n/Ly)^2)
	const double fm = static_cast<double>(m) / lx, fn = static_cast<double>(n) / ly;
	return static_cast<double>(PI * std::sqrt(static_cast<double>(tension) / sigma) * std::sqrt(fm * fm + fn * fn));
}

double RectangularMembrane::mode_shape(std::size_t m, std::size_t n, double x, double y, double t,
                                      double A, double M, double N) const {
	const double omega = mode_frequencies(m, n);
	return A * std::sin(m * static_cast<double>(PI) * x / lx)
	         * std::sin(n * static_cast<double>(PI) * y / ly)
	         * (M * std::sin(omega * t) + N * std::cos(omega * t));
}

double RectangularMembrane::mode_shape(std::size_t m, std::size_t n, double x, double y, double t, double a) const {
	if (std::fabs(lx - ly) > 1e-12 * std::max(lx, ly) || std::fabs(a) > 1.0) return std::numeric_limits<double>::quiet_NaN();
	const double b = std::sqrt(1.0 - a * a);
	const double k = static_cast<double>(PI) / lx;
	const double z_mn = std::sin(m * k * x) * std::sin(n * k * y);
	const double z_nm = std::sin(n * k * x) * std::sin(m * k * y);
	return (a * z_mn + b * z_nm) * std::cos(mode_frequencies(m, n) * t);
}

BesselZeroTable::BesselZeroTable(std::size_t max_m, std::size_t max_n) : M(max_m), N(max_n) {
	z.reserve((M + 1) * N);
	for (std::size_t m = 0; m <= M; ++m) {
			std::vector<double> row = bessel_zeros(m, N);
		z.insert(z.end(), row.begin(), row.end());
	}
}

double BesselZeroTable::zero(std::size_t m, std::size_t n) const {
	if (!contains(m, n))
		throw std::out_of_range("BesselZeroTable: (m,n) = (" + std::to_string(m) + "," + std::to_string(n) +
		                        ") outside table m <= " + std::to_string(M) + ", 1 <= n <= " + std::to_string(N));
	return z[m * N + (n - 1)];
}

std::size_t BesselZeroTable::degeneracy(std::size_t m, std::size_t n, double rel_tol) const {
	const double target = zero(m, n);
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

double CircularMembrane::mode_frequencies(std::size_t m, std::size_t n) const {
	if (n == 0) return std::numeric_limits<double>::quiet_NaN();
	const BesselZeroTable& t = zero_table();
	const double j = t.contains(m, n) ? t.zero(m, n) : bessel_zeros(m, n).back();
	return static_cast<double>(j / a * std::sqrt(static_cast<double>(tension) / sigma));
}

std::size_t CircularMembrane::degeneracy(std::size_t m, std::size_t n) const {
	const BesselZeroTable& t = zero_table();
	if (t.contains(m, n)) return t.degeneracy(m, n);
	// Outside the table: Bourget's hypothesis (proved by Siegel, 1929) says J_m and J_m'
	// share no positive zeros for m != m', so only the cos/sin pair can coincide.
	return (m == 0) ? 1 : 2;
}

ModalModel modal_model(const CircularMembrane& mem, double omega_max, double eta) {
	if (!(eta >= 0.0)) throw std::invalid_argument("membranes::modal_model: loss factor must be >= 0");
	const double a = mem.get_radius(), sigma = mem.get_sigma();
	const double c = std::sqrt(double(mem.get_tension()) / sigma);
	const double j_max = omega_max * a / c;  // largest Bessel zero needed
	struct Mode { std::size_t m; double j; bool sine; };
	std::vector<Mode> list;
	std::vector<double> w, al, mass;
	for (std::size_t m = 0; double(m) < j_max; ++m) {  // the first zero of J_m lies above m
		std::size_t count = std::size_t((j_max - double(m)) / PI) + 2;
		std::vector<double> zs = bessel_zeros(m, count);
		while (zs.back() <= j_max) zs = bessel_zeros(m, count *= 2);
		for (double j : zs) {
			if (j > j_max) break;
			const double jm1 = bessel(double(m) + 1.0, j);
			const double mm = sigma * PI * a * a * jm1 * jm1 * (m == 0 ? 1.0 : 0.5);
			for (int partner = 0; partner < (m == 0 ? 1 : 2); ++partner) {
				list.push_back({ m, j, partner == 1 });
				w.push_back(j * c / a);
				al.push_back(0.5 * eta * j * c / a);
				mass.push_back(mm);
			}
		}
	}
	return ModalModel(std::move(w), std::move(al), std::move(mass), [list, a](std::size_t n, const Point& p) {
		const double r = std::hypot(p.x, p.y);
		if (r > a) return 0.0;
		const Mode& md = list[n];
		const double th = double(md.m) * std::atan2(p.y, p.x);
		return bessel(double(md.m), md.j * r / a) * (md.sine ? std::sin(th) : std::cos(th));
	});
}

ModalModel modal_model(const RectangularMembrane& mem, double omega_max, double eta) {
	if (!(eta >= 0.0)) throw std::invalid_argument("membranes::modal_model: loss factor must be >= 0");
	const double lx = mem.get_lx(), ly = mem.get_ly();
	std::vector<double> w, al, mass;
	std::vector<std::pair<std::size_t, std::size_t>> mn;
	for (std::size_t m = 1; mem.mode_frequencies(m, 1) <= omega_max; ++m)
		for (std::size_t n = 1; mem.mode_frequencies(m, n) <= omega_max; ++n) {
			const double wn = mem.mode_frequencies(m, n);
			w.push_back(wn);
			al.push_back(0.5 * eta * wn);
			mass.push_back(double(mem.get_sigma()) * lx * ly / 4.0);
			mn.emplace_back(m, n);
		}
	return ModalModel(std::move(w), std::move(al), std::move(mass), [mn, lx, ly](std::size_t k, const Point& p) {
		if (p.x < 0.0 || p.x > lx || p.y < 0.0 || p.y > ly) return 0.0;
		return std::sin(double(mn[k].first) * PI * p.x / lx) * std::sin(double(mn[k].second) * PI * p.y / ly);
	});
}

// ---- Air loading ----------------------------------------------------------------------------

namespace {

std::complex<double> mode_impedance(double a, std::size_t m, double j, double w, const Air& air) {
	const double al = j / a, jm1 = bessel(double(m) + 1.0, j), dm = double(m);
	auto h = [=](double kap) {
		if (std::abs(kap - al) < 1e-7 * al) return 0.5 * a * a * jm1 * jm1;  // the limit at kappa = alpha
		return a * al * jm1 * bessel(dm, kap * a) / (al * al - kap * kap);
	};
	// panels out to well past the mode's own wavenumber, then the closed-form tail
	// (h^2 ~ a alpha^2 J_{m+1}^2 / (pi kappa^5) on average)
	const std::size_t panels = std::size_t((std::max(2.5 * j, j + dm) + 60.0) / PI) + 4;
	return acoustics::circular_mode_impedance(h, m, a, w, air, a * al * al * jm1 * jm1 / PI, 5.0, panels);
}

} // namespace

std::complex<double> radiation_impedance(const CircularMembrane& mem, std::size_t m, std::size_t n, double w, const Air& air) {
	const double j = bessel_zeros(m, n).back();
	return mode_impedance(mem.get_radius(), m, j, w, air);
}

std::vector<AirLoadedMode> air_loaded_modes(const CircularMembrane& mem, const Air& air, double omega_max, double eta,
                                            double cavity_volume, int faces) {
	if (!(eta >= 0.0)) throw std::invalid_argument("membranes::air_loaded_model: loss factor must be >= 0");
	if (faces != 1 && faces != 2) throw std::invalid_argument("membranes::air_loaded_model: faces must be 1 or 2");
	const double a = mem.get_radius(), sigma = mem.get_sigma();
	const double c = std::sqrt(mem.get_tension() / sigma);
	auto loaded = [&](std::size_t m, std::size_t n, double j) {
		const double jm1 = bessel(double(m) + 1.0, j);
		const double mn = sigma * PI * a * a * jm1 * jm1 * (m == 0 ? 1.0 : 0.5);
		const double Kn = mn * (j * c / a) * (j * c / a);
		double Kc = 0.0;
		if (m == 0 && cavity_volume > 0.0) {
			const double S = 2.0 * PI * a * a * bessel(1.0, j) / j;  // integral of J_0(j r/a) over the disc
			Kc = air.get_rho() * air.get_c() * air.get_c() * S * S / cavity_volume;
		}
		double wn = std::sqrt((Kn + Kc) / mn), Ma = 0.0;
		bool converged = false;
		for (int it = 0; it < 100 && !converged; ++it) {
			Ma = faces * mode_impedance(a, m, j, wn, air).imag() / wn;
			const double next = std::sqrt((Kn + Kc) / (mn + Ma));
			converged = std::abs(next - wn) < 1e-12 * wn;
			wn = next;
		}
		if (!converged)
			throw std::runtime_error("membranes::air_loaded_modes: frequency of mode (" + std::to_string(m) + ", " +
			                         std::to_string(n) + ") did not converge");
		const double R = mode_impedance(a, m, j, wn, air).real();
		return AirLoadedMode{ m, n, j, wn, 0.5 * eta * wn + R / (2.0 * (mn + Ma)), mn + Ma };
	};
	// For each m, the loaded frequency rises with n: walk up the zeros until two in a row land above
	// omega_max. Stop once two orders in a row have no mode below it.
	std::vector<AirLoadedMode> out;
	for (std::size_t m = 0, empty_orders = 0; empty_orders < 2; ++m) {
		std::size_t count = 8, above = 0, kept = 0;
		std::vector<double> zs = bessel_zeros(m, count);
		for (std::size_t n = 1; above < 2; ++n) {
			if (n > zs.size()) zs = bessel_zeros(m, count *= 2);
			const AirLoadedMode md = loaded(m, n, zs[n - 1]);
			if (md.omega > omega_max) { ++above; continue; }
			above = 0;
			++kept;
			out.push_back(md);
		}
		empty_orders = kept == 0 ? empty_orders + 1 : 0;
	}
	return out;
}

ModalModel modal_model(const std::vector<AirLoadedMode>& modes, double radius) {
	struct Mode { std::size_t m; double j; bool sine; };
	std::vector<Mode> list;
	std::vector<double> w, al, mass;
	for (const auto& md : modes)
		for (int partner = 0; partner < (md.m == 0 ? 1 : 2); ++partner) {
			list.push_back({ md.m, md.j, partner == 1 });
			w.push_back(md.omega);
			al.push_back(md.decay_rate);
			mass.push_back(md.modal_mass);
		}
	const double a = radius;
	return ModalModel(std::move(w), std::move(al), std::move(mass), [list, a](std::size_t n, const Point& p) {
		const double r = std::hypot(p.x, p.y);
		if (r > a) return 0.0;
		const Mode& md = list[n];
		const double th = double(md.m) * std::atan2(p.y, p.x);
		return bessel(double(md.m), md.j * r / a) * (md.sine ? std::sin(th) : std::cos(th));
	});
}

ModalModel air_loaded_model(const CircularMembrane& mem, const Air& air, double omega_max, double eta, double cavity_volume,
                            int faces) {
	return modal_model(air_loaded_modes(mem, air, omega_max, eta, cavity_volume, faces), mem.get_radius());
}

// ---- Two heads on one shell ------------------------------------------------------------------

TwoHeads::TwoHeads(const CircularMembrane& struck_, const CircularMembrane& other_, double depth, const Air& air, double j_max, bool both)
	: struck(struck_), other(other_), length(depth) {
	const double a = struck.get_radius();
	if (!(depth > 0.0) || !(j_max > 0.0)) throw std::invalid_argument("TwoHeads: need depth, j_max > 0");
	if (std::abs(other.get_radius() - a) > 1e-9 * a) throw std::invalid_argument("TwoHeads: both heads need the same radius");
	// both heads up to the same Bessel zero, so that both shapes are resolved alike
	std::array<std::vector<AirLoadedMode>, 2> own;
	for (std::size_t h = 0; h < 2; ++h) {
		const CircularMembrane& mem = head(h);
		own[h] = air_loaded_modes(mem, air, j_max / a * std::sqrt(mem.get_tension() / mem.get_sigma()), 0.0, 0.0, 2);
	}
	// the (0, n) modes of both heads, joined by the air; S: the volume each pushes inward
	std::vector<AirLoadedMode> axial;
	std::vector<std::size_t> of;
	std::vector<double> S;
	for (std::size_t h = 0; h < 2; ++h)
		for (const auto& md : own[h]) if (md.m == 0) {
			axial.push_back(md);
			of.push_back(h);
			S.push_back((h ? -1.0 : 1.0) * 2.0 * PI * a * a * bessel(1.0, md.j) / md.j);
		}
	const std::size_t N = axial.size();
	const double spring = air.get_rho() * air.get_c() * air.get_c() / (PI * a * a * depth);
	linalg::Matrix A(N, N), V;
	linalg::Vector w2;
	for (std::size_t i = 0; i < N; ++i)
		for (std::size_t j = 0; j < N; ++j)
			A(i, j) = spring * S[i] * S[j] / std::sqrt(axial[i].modal_mass * axial[j].modal_mass) + (i == j ? axial[i].omega * axial[i].omega : 0.0);
	linalg::eigen_symmetric(A, w2, V);
	for (std::size_t n = 0; n < N; ++n) {
		Mode md{ 0, std::sqrt(w2[n]), 0.0, {}, {} };
		std::array<double, 2> r{};  // sqrt(resistance / mass) of each head, signed by the volume it pushes out
		for (std::size_t i = 0; i < N; ++i) {
			const std::size_t h = of[i];
			md.head[h].push_back({ axial[i].j, V(i, n) / std::sqrt(axial[i].modal_mass) });
			md.share[h] += V(i, n) * V(i, n);
			r[h] += V(i, n) * std::copysign(std::sqrt(2.0 * axial[i].decay_rate), S[i]);
		}
		// two sources `depth` apart: their mutual resistance is sin(kd) / kd of their own
		const double kd = md.omega / air.get_c() * depth, across = std::sin(kd) / kd;
		md.radiation = 0.5 * (1.0 - 0.5 * acoustics::bend_round(a, md.omega, air)) * (r[0] * r[0] + r[1] * r[1] + 2.0 * across * r[0] * r[1]);
		list.push_back(std::move(md));
	}
	for (std::size_t h = 0; h < (both ? 2u : 1u); ++h)
		for (const auto& l : own[h]) if (l.m > 0) {
			Mode md{ l.m, l.omega, (1.0 - 0.5 * acoustics::bend_round(a, l.omega, air)) * l.decay_rate, {}, {} };
			md.head[h].push_back({ l.j, 1.0 / std::sqrt(l.modal_mass) });
			md.share[h] = 1.0;
			list.push_back(std::move(md));
		}
}

double TwoHeads::deflection(std::size_t n, std::size_t h, double r) const {
	const double x = r / struck.get_radius();
	if (x > 1.0) return 0.0;
	double y = 0.0;
	for (const auto& [j, c] : list[n].head[h]) y += c * bessel(double(list[n].m), j * x);
	return y;
}

double TwoHeads::ring_motion(std::size_t n, double r0, double r1) const {
	const double a = struck.get_radius();
	const int points = 6;
	double sum = 0.0;
	for (std::size_t h = 0; h < 2; ++h)
		for (int k = 0; k < points; ++k) {
			const double y = deflection(n, h, r0 + (r1 - r0) * k / (points - 1));
			sum += y * y / points * (list[n].m == 0 ? 1.0 : 0.5) * PI * a * a * head(h).get_sigma();
		}
	return sum;
}

TwoHeads tuned_heads(double radius, double depth, double sigma_struck, double sigma_other, double tension_ratio,
                     double omega, const Air& air, double j_max, bool both) {
	if (!(tension_ratio > 0.0) || !(omega > 0.0)) throw std::invalid_argument("membranes::tuned_heads: need tension_ratio, omega > 0");
	auto build = [&](double T, double j, bool all) {
		const double Tr = std::min(T * tension_ratio, sigma_other * 250.0 * 250.0);
		return TwoHeads(CircularMembrane(radius, T, sigma_struck), CircularMembrane(radius, Tr, sigma_other), depth, air, j, all);
	};
	// Tuned with the first few modes, then once more against all of them. The frequency goes nearly as the square root
	// of the tension, so scaling the tension by (wanted / found)^2 converges in a few steps.
	double T = 2.0 * sigma_struck * std::pow(omega * radius / 2.405, 2), aim = omega;
	for (int pass = 0; pass < 2; ++pass) {
		for (int step = 0; step < 30; ++step) {
			const double found = build(T, 9.0, false).modes()[0].omega;
			if (std::abs(found / aim - 1.0) < 1e-7) break;
			T *= (aim / found) * (aim / found);
		}
		if (pass == 0) aim *= omega / build(T, j_max, false).modes()[0].omega;
	}
	return build(T, j_max, both);
}

ModalModel modal_model(const TwoHeads& heads, double eta) {
	if (!(eta >= 0.0)) throw std::invalid_argument("membranes::modal_model: loss factor must be >= 0");
	std::vector<double> w, al, mass;
	for (const auto& md : heads.modes()) {
		w.push_back(md.omega);
		al.push_back(md.radiation + 0.5 * eta * md.omega);
		mass.push_back(1.0);
	}
	return ModalModel(std::move(w), std::move(al), std::move(mass), [heads](std::size_t n, const Point& p) {
		return heads.deflection(n, p.z > 0.5 ? 1 : 0, std::hypot(p.x, p.y)) * std::cos(double(heads.modes()[n].m) * std::atan2(p.y, p.x));
	});
}

HeadsRadiator::HeadsRadiator(TwoHeads h, Air air_, bool close_) : heads(std::move(h)), air(air_), close(close_) {}

// J_m(j r / a) cos(m theta) moving outward at 1 m/s, far off at distance d and angle psi from the axis:
//     p = j w rho e^{-j k d} / d  j^m cos(m theta) h(k sin psi),   h its Hankel transform (Lommel's integral).
// The phase is that of the straight way from the drum's middle, plus the way along the shell for the far head.
void HeadsRadiator::field(std::size_t n, double w, const Point& x, acoustics::Complex& p, std::array<acoustics::Complex, 3>& grad) const {
	const auto& md = heads.modes()[n];
	const double a = heads.head(0).get_radius(), k = w / air.get_c();
	const std::size_t near = x.z > 0.0 ? 0 : 1;
	const double dz = std::abs(x.z) - 0.5 * heads.depth(), side = std::hypot(x.x, x.y), d = std::hypot(side, dz);
	const double R = std::sqrt(x.x * x.x + x.y * x.y + x.z * x.z), kap = k * side / d;
	const std::complex<double> turn[4] = { 1.0, { 0, 1 }, -1.0, { 0, -1 } };
	const std::complex<double> front = std::complex<double>(0.0, w * air.get_rho() / d) * turn[md.m % 4] * std::cos(double(md.m) * std::atan2(x.y, x.x)) * std::polar(1.0, -k * R);
	const double bk = bessel(double(md.m), kap * a), q = acoustics::bend_round(a, w, air);
	p = 0.0;
	for (std::size_t h = 0; h < 2; ++h) {
		double sum = 0.0;
		for (const auto& [j, c] : md.head[h]) {
			const double al = j / a, J1 = bessel(double(md.m) + 1.0, j), diff = al * al - kap * kap;
			sum += c * (std::abs(diff) < 1e-6 * al * al ? 0.5 * a * a * J1 * J1 : a * al * J1 * bk / diff);
		}
		if (h == 0) sum = -sum;  // motion toward the other head is inward for the struck one
		if (h == near) p += (close ? 1.0 : 1.0 - 0.5 * q) * sum * front;
		else p += (close ? 0.1 : 0.5) * q * sum * front * std::polar(1.0, -k * heads.depth());
	}
	const std::complex<double> g = std::complex<double>(0.0, -k / R) * p;
	grad = { g * x.x, g * x.y, g * x.z };
}

double stretch_per_joule(const CircularMembrane& head, double Y, double nu, double density) {
	if (!(Y > 0.0) || !(nu >= 0.0 && nu < 1.0) || !(density > 0.0)) throw std::invalid_argument("membranes::stretch_per_joule: need Y, density > 0 and 0 <= nu < 1");
	const double T = head.get_tension(), a = head.get_radius();
	return Y * head.get_sigma() / density / (4.0 * (1.0 - nu) * T * T * PI * a * a);
}

} // namespace audphys::membranes
