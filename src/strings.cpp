#include "audphys/strings.hpp"

#include <algorithm>
#include <string>
#include <vector>

namespace audphys::strings {

// ---- Mode frequencies and decay ---------------------------------------------
// delta = j Z0 (Y_left + Y_right) at w0, from the Supports of the ends that are Fixed. A small-shift
// model: derived for a flexible string, and good for a stiff one while B is small.
static std::complex<double> end_shift(const String& s, bool left_fixed, bool right_fixed, double w0) {
	const std::complex<double> j(0.0, 1.0);
	std::complex<double> Y(0.0, 0.0);
	if (left_fixed) Y += s.get_left().admittance(w0);
	if (right_fixed) Y += s.get_right().admittance(w0);
	const std::complex<double> d = j * s.impedance() * Y;
	// Written as !(x < limit) so a NaN (support at its own resonance) also throws.
	if (!(std::abs(d) < 0.5))
		throw std::invalid_argument("strings: support too soft for the perturbation model");
	return d;
}

std::complex<double> support_shift(const String& s, std::size_t n) {
	return end_shift(s, true, true, double(n) * s.fundamental());  // rigid-end frequency; first order is enough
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
	const bool left_fixed = left == End::Fixed, right_fixed = right == End::Fixed;
	// k_n L = n pi + offset, before the Supports' shift
	const double offset = (left == right) ? 0.0 : -0.5 * pi;
	std::vector<double> w, a, m;
	for (std::size_t n = 1;; ++n) {
		const double base = double(n) * pi + offset;
		const double w0 = c * base / L;                          // frequency with rigid supports
		const std::complex<double> d = end_shift(s, left_fixed, right_fixed, w0);
		const double wn = c * (base + d.real()) / L;
		if (wn > omega_max) break;
		w.push_back(wn);
		a.push_back(1.0 / tau_air(air, s, wn) + 1.0 / tau_internal(s, wn)
		            + c * d.imag() / L);                         // last term = 1 / tau_support
		m.push_back(0.5 * s.get_mu() * L);
		if (n > 1000000) throw std::invalid_argument("strings::modal_model: omega_max too high");
	}
	ModalModel::Shape shape;
	if (left_fixed && right_fixed)
		shape = [L](std::size_t n, const Point& p) { return std::sin(double(n + 1) * std::numbers::pi * p.x / L); };
	else if (left_fixed)
		shape = [L](std::size_t n, const Point& p) { return std::sin((double(n) + 0.5) * std::numbers::pi * p.x / L); };
	else if (right_fixed)
		shape = [L](std::size_t n, const Point& p) { return std::cos((double(n) + 0.5) * std::numbers::pi * p.x / L); };
	else
		shape = [L](std::size_t n, const Point& p) { return std::cos(double(n + 1) * std::numbers::pi * p.x / L); };
	ModalModel model(std::move(w), std::move(a), std::move(m), std::move(shape));
	// Static compliance: T y'' = -F delta(x - q) with the end conditions; free-free has none (the
	// string would drift sideways under a steady force)
	const double T = s.get_tension();
	if (left_fixed && right_fixed)
		model.set_static_compliance([L, T](const Point& p, const Point& q) {
			return std::min(p.x, q.x) * (L - std::max(p.x, q.x)) / (T * L); });
	else if (left_fixed)
		model.set_static_compliance([T](const Point& p, const Point& q) { return std::min(p.x, q.x) / T; });
	else if (right_fixed)
		model.set_static_compliance([L, T](const Point& p, const Point& q) { return (L - std::max(p.x, q.x)) / T; });
	return model;
}

// ---- Stiff strings -------------------------------------------------------------------

double inharmonicity(const String& s, double core_radius) {
	if (!(core_radius > 0.0) || !(core_radius <= s.get_radius()))
		throw std::invalid_argument("inharmonicity: need 0 < core radius <= string radius");
	const double I = std::numbers::pi * std::pow(core_radius, 4) / 4.0;
	const double L = s.get_length();
	return std::numbers::pi * std::numbers::pi * s.get_young_mod().real() * I / (s.get_tension() * L * L);
}

ModalModel stiff_modal_model(const String& s, double core_radius, const Air& air, double omega_max) {
	const double L = s.get_length(), c = s.wavespeed(), w1 = s.fundamental();
	const double B = inharmonicity(s, core_radius);  
	std::vector<double> w, a, m;
	for (std::size_t n = 1;; ++n) {
		const double dn = double(n), w0 = dn * w1 * std::sqrt(1.0 + B * dn * dn);  // rigid supports
		// Supports: the flexible string's small-shift model, accurate while B is small
		const std::complex<double> d = end_shift(s, true, true, w0);
		const double wn = w0 + c * d.real() / L;
		if (wn > omega_max) break;
		w.push_back(wn);
		a.push_back(1.0 / tau_air(air, s, wn) + 1.0 / tau_internal(s, wn) + c * d.imag() / L);
		m.push_back(0.5 * s.get_mu() * L);
		if (n > 1000000) throw std::invalid_argument("stiff_modal_model: omega_max too high");
	}
	ModalModel model(std::move(w), std::move(a), std::move(m),
	                 [L](std::size_t n, const Point& p) { return std::sin(double(n + 1) * std::numbers::pi * p.x / L); });
	// Static compliance of -T y_xx + E I y_xxxx = delta(x - q), hinged ends. Splitting
	// 1/(T k^2 + E I k^4) = (1/T) (1/k^2 - 1/(k^2 + kappa^2)), kappa^2 = T / (E I), the two parts sum to
	//     G = [ x<(L - x>)/L  -  sinh(kappa x<) sinh(kappa (L - x>)) / (kappa sinh(kappa L)) ] / T
	// The sinh ratio is written with decaying exponentials so it cannot overflow for stiff-but-thin wire,
	// and with expm1 (1 - e^-2x = -expm1(-2x)) so it keeps its digits when kappa L is small.
	const double T = s.get_tension();
	const double EI = s.get_young_mod().real() * std::numbers::pi * std::pow(core_radius, 4) / 4.0;
	const double kappa = std::sqrt(T / EI);
	model.set_static_compliance([L, T, kappa](const Point& p, const Point& q) {
		const double lo = std::min(p.x, q.x), hi = std::max(p.x, q.x);
		const double a = kappa * lo, b = kappa * (L - hi), c = kappa * L;
		const double ratio = -0.5 * std::exp(a + b - c) * std::expm1(-2.0 * a) * std::expm1(-2.0 * b)
		                   / std::expm1(-2.0 * c);
		return (lo * (L - hi) / L - ratio / kappa) / T;
	});
	return model;
}

// ---- Choosing a string for a pitch ---------------------------------------------------------------

double mass_for_pitch(double L, double T, double w) {
	if (!(L > 0.0) || !(T > 0.0) || !(w > 0.0)) throw std::invalid_argument("strings::mass_for_pitch: need L, T, w > 0");
	const double c = L * w / std::numbers::pi;  // the wave speed that takes half a period to cross
	return T / (c * c);
}

double stiff_mass_for_pitch(double L, double T, double w, double youngs_modulus, double core_radius) {
	if (!(youngs_modulus > 0.0) || !(core_radius > 0.0)) throw std::invalid_argument("strings::stiff_mass_for_pitch: need youngs_modulus, core_radius > 0");
	const double B = std::pow(std::numbers::pi, 3) * youngs_modulus * std::pow(core_radius, 4) / (4.0 * T * L * L);
	return mass_for_pitch(L, T, w) * (1.0 + B);
}

double solid_wire_mass_for_pitch(double L, double T, double w, double youngs_modulus, double density) {
	if (!(density > 0.0)) throw std::invalid_argument("strings::solid_wire_mass_for_pitch: need density > 0");
	// a heavier wire is thicker and so stiffer: repeat until the two agree
	double mu = mass_for_pitch(L, T, w);
	for (int pass = 0; pass < 200; ++pass) {
		const double next = stiff_mass_for_pitch(L, T, w, youngs_modulus, std::sqrt(mu / (density * std::numbers::pi)));
		const bool done = std::abs(next - mu) < 1e-14 * next;
		mu = next;
		if (done) return mu;
		if (!std::isfinite(mu)) break;
	}
	throw std::runtime_error("strings::solid_wire_mass_for_pitch: no wire of this material is that low at this length and tension");
}

double frequency_on_support(double L, double T, double mu, const std::function<double(double w)>& compliance) {
	if (!(L > 0.0) || !(T > 0.0) || !(mu > 0.0) || !compliance) throw std::invalid_argument("strings::frequency_on_support: need L, T, mu > 0 and a compliance");
	const double c = std::sqrt(T / mu), Z0 = std::sqrt(T * mu);
	double w = std::numbers::pi * c / L;
	for (int it = 0; it < 80; ++it) w = (c / L) * (std::numbers::pi - std::atan(w * Z0 * compliance(w)));
	return w;
}

} // namespace audphys::strings
