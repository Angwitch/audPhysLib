#include "audphys/strings.hpp"

#include <algorithm>
#include <string>
#include <vector>

namespace audphys::strings {

// ---- Mode frequencies and decay ---------------------------------------------

std::complex<double> support_shift(const String& s, std::size_t n) {
	const double w0 = double(n) * s.fundamental();  // rigid-end frequency; first order is enough
	const std::complex<double> j(0.0, 1.0);
	const std::complex<double> d = j * s.impedance()
	                             * (s.get_left().admittance(w0) + s.get_right().admittance(w0));
	// Written as !(x < limit) so a NaN (support at its own resonance) also throws.
	if (!(std::abs(d) < 0.5))
		throw std::invalid_argument("support_shift: support too soft for the perturbation model");
	return d;
}

double mode_frequency(const String& s, std::size_t n) {
	const double shift = support_shift(s, n).real();
	return s.wavespeed() * (double(n) * std::numbers::pi + shift) / s.get_length();
}

double tau_air(const Air& air, const String& s, double w) {
	const double M = (s.get_radius() / 2.0) * std::sqrt(w / air.get_eta());
	return s.get_rho() / (air.get_rho() * w) * (2.0 * M * M) / (2.0 * std::numbers::sqrt2 * M + 1.0);
}

double tau_internal(const String& s, double w) {
	const std::complex<double> E = s.get_young_mod();
	return (2.0 / w) * E.real() / E.imag();
}

double tau_support(const String& s, std::size_t n) {
	return s.get_length() / (s.wavespeed() * support_shift(s, n).imag());
}

double tau_total(const Air& air, const String& s, std::size_t n) {
	const double w = mode_frequency(s, n);
	// Rigid or loss-free pieces give 1/inf = 0 and drop out.
	return 1.0 / (1.0 / tau_air(air, s, w) + 1.0 / tau_internal(s, w) + 1.0 / tau_support(s, n));
}

// ---- As a part ---------------------------------------------------------------------

ModalModel modal_model(const String& s, const Air& air, double omega_max, End left, End right) {
	const double L = s.get_length(), c = s.wavespeed(), pi = std::numbers::pi;
	const bool ff = left == End::Fixed && right == End::Fixed;
	// k_n L = n pi + offset
	const double offset = (left == right) ? 0.0 : -0.5 * pi;
	std::vector<double> w, a, m;
	for (std::size_t n = 1;; ++n) {
		const double wn = ff ? mode_frequency(s, n) : c * (double(n) * pi + offset) / L;
		if (wn > omega_max) break;
		const double inv_tau = ff ? 1.0 / tau_total(air, s, n)
		                          : 1.0 / tau_air(air, s, wn) + 1.0 / tau_internal(s, wn);
		w.push_back(wn);
		a.push_back(inv_tau);
		m.push_back(0.5 * s.get_mu() * L);
		if (n > 1000000) throw std::invalid_argument("strings::modal_model: omega_max too high");
	}
	ModalModel::Shape shape;
	if (left == End::Fixed && right == End::Fixed)
		shape = [L](std::size_t n, const Point& p) { return std::sin(double(n + 1) * std::numbers::pi * p.x / L); };
	else if (left == End::Fixed)
		shape = [L](std::size_t n, const Point& p) { return std::sin((double(n) + 0.5) * std::numbers::pi * p.x / L); };
	else if (right == End::Fixed)
		shape = [L](std::size_t n, const Point& p) { return std::cos((double(n) + 0.5) * std::numbers::pi * p.x / L); };
	else
		shape = [L](std::size_t n, const Point& p) { return std::cos(double(n + 1) * std::numbers::pi * p.x / L); };
	ModalModel model(std::move(w), std::move(a), std::move(m), std::move(shape));
	// Static compliance: T y'' = -F delta(x - q) with the end conditions; free-free has none (the
	// string would drift sideways under a steady force)
	const double T = s.get_tension();
	if (left == End::Fixed && right == End::Fixed)
		model.set_static_compliance([L, T](const Point& p, const Point& q) {
			return std::min(p.x, q.x) * (L - std::max(p.x, q.x)) / (T * L); });
	else if (left == End::Fixed)
		model.set_static_compliance([T](const Point& p, const Point& q) { return std::min(p.x, q.x) / T; });
	else if (right == End::Fixed)
		model.set_static_compliance([L, T](const Point& p, const Point& q) { return (L - std::max(p.x, q.x)) / T; });
	return model;
}

// ---- Stiff strings -------------------------------------------------------------------

double inharmonicity(const String& s, double core_radius) {
	const double I = std::numbers::pi * std::pow(core_radius, 4) / 4.0;
	const double L = s.get_length();
	return std::numbers::pi * std::numbers::pi * s.get_young_mod().real() * I / (s.get_tension() * L * L);
}

ModalModel stiff_modal_model(const String& s, double core_radius, const Air& air, double omega_max) {
	if (!(core_radius > 0.0)) throw std::invalid_argument("stiff_modal_model: core radius must be > 0");
	const double L = s.get_length(), B = inharmonicity(s, core_radius), w1 = s.fundamental();
	std::vector<double> w, a, m;
	for (std::size_t n = 1;; ++n) {
		const double dn = double(n), wn = dn * w1 * std::sqrt(1.0 + B * dn * dn);
		if (wn > omega_max) break;
		w.push_back(wn);
		a.push_back(1.0 / tau_air(air, s, wn) + 1.0 / tau_internal(s, wn));
		m.push_back(0.5 * s.get_mu() * L);
		if (n > 1000000) throw std::invalid_argument("stiff_modal_model: omega_max too high");
	}
	ModalModel model(std::move(w), std::move(a), std::move(m),
	                 [L](std::size_t n, const Point& p) { return std::sin(double(n + 1) * std::numbers::pi * p.x / L); });
	// Static compliance of -T y_xx + E I y_xxxx = delta(x - q), hinged ends. Splitting
	// 1/(T k^2 + E I k^4) = (1/T) (1/k^2 - 1/(k^2 + kappa^2)), kappa^2 = T / (E I), the two parts sum to
	//     G = [ x<(L - x>)/L  -  sinh(kappa x<) sinh(kappa (L - x>)) / (kappa sinh(kappa L)) ] / T
	// The sinh ratio is written with decaying exponentials so it cannot overflow for stiff-but-thin wire.
	const double T = s.get_tension();
	const double EI = s.get_young_mod().real() * std::numbers::pi * std::pow(core_radius, 4) / 4.0;
	const double kappa = std::sqrt(T / EI);
	model.set_static_compliance([L, T, kappa](const Point& p, const Point& q) {
		const double lo = std::min(p.x, q.x), hi = std::max(p.x, q.x);
		const double a = kappa * lo, b = kappa * (L - hi), c = kappa * L;
		const double ratio = 0.5 * std::exp(a + b - c) * (1.0 - std::exp(-2.0 * a)) * (1.0 - std::exp(-2.0 * b))
		                   / (1.0 - std::exp(-2.0 * c));
		return (lo * (L - hi) / L - ratio / kappa) / T;
	});
	return model;
}

} // namespace audphys::strings
