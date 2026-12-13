#include "audphys/membranes.hpp"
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

} // namespace audphys::membranes
