#include "audphys/modal.hpp"

#include <algorithm>
#include <cmath>
#include <string>
#include <stdexcept>
#include <utility>

namespace audphys {

// ---- ModalModel ----------------------------------------------------------------------------

ModalModel::ModalModel(std::vector<double> omega, std::vector<double> decay_rate, std::vector<double> modal_mass, Shape shape)
	: w(std::move(omega)), a(std::move(decay_rate)), m(std::move(modal_mass)), phi(std::move(shape)) {
	if (a.size() != w.size() || m.size() != w.size())
		throw std::invalid_argument("ModalModel: omega, decay_rate and modal_mass differ in length");
	if (!phi && !w.empty()) throw std::invalid_argument("ModalModel: no mode shape function");
	for (std::size_t n = 0; n < w.size(); ++n)
		if (!(w[n] > 0.0) || !(m[n] > 0.0) || !(a[n] >= 0.0))
			throw std::invalid_argument("ModalModel: need omega > 0, modal mass > 0, decay rate >= 0 (mode "
			                            + std::to_string(n) + ")");
}

void ModalModel::set_decay_rate(std::size_t n, double rate) {
	if (!(rate >= 0.0)) throw std::invalid_argument("ModalModel::set_decay_rate: rate must be >= 0");
	a.at(n) = rate;
}

void ModalModel::set_loss_factor(double eta) {
	if (!(eta >= 0.0)) throw std::invalid_argument("ModalModel::set_loss_factor: eta must be >= 0");
	for (std::size_t n = 0; n < w.size(); ++n) a[n] = 0.5 * eta * w[n];
}

ModalModel ModalModel::truncated(double omega_max) const {
	std::vector<double> w2, a2, m2;
	std::vector<std::size_t> keep;
	for (std::size_t n = 0; n < w.size(); ++n)
		if (w[n] <= omega_max) { w2.push_back(w[n]); a2.push_back(a[n]); m2.push_back(m[n]); keep.push_back(n); }
	Shape old = phi;
	ModalModel out(std::move(w2), std::move(a2), std::move(m2),
	               [old, keep](std::size_t n, const Point& p) { return old(keep[n], p); });
	out.G = G;  // the exact static compliance does not depend on which modes are kept
	return out;
}

// ---- ModalBank -----------------------------------------------------------------------------
//
// One mode, written for u = F/m held constant over a step of length h:
//     q'' + 2a q' + w^2 q = u
// Shift by the static answer u/w^2 and what is left is free motion, solved exactly. With
//     e = e^(-a h),  g^2 = w^2 - a^2,
//     C = cos(g h),  S = sin(g h)/g        (light damping, g^2 > 0)
//     C = cosh(g h), S = sinh(g h)/g       (heavy damping, g -> sqrt(a^2 - w^2))
//     C = 1,         S = h                 (critical, g = 0)
// one step is
//     q+ = A11 q + A12 v + B1 u,   A11 = e (C + a S),   A12 = e S,   B1 = (1 - A11) / w^2
//     v+ = A21 q + A22 v + B2 u,   A21 = -e w^2 S,      A22 = e (C - a S),   B2 = e S
// The same S and C cover every damping regime, so no mode is ever rejected as overdamped.

ModalBank::ModalBank(ModalModel model, double dt) : mm(std::move(model)), h(dt) {
	if (!(dt > 0.0)) throw std::invalid_argument("ModalBank: dt must be > 0");
	const std::size_t N = mm.count();
	A11.resize(N); A12.resize(N); A21.resize(N); A22.resize(N); B1.resize(N); B2.resize(N);
	q.assign(N, 0.0); v.assign(N, 0.0); qn.assign(N, 0.0); vn.assign(N, 0.0); f.assign(N, 0.0);
	coefficients();
}

void ModalBank::set_frequency_scale(double s) {
	if (!(s > 0.0)) throw std::invalid_argument("ModalBank::set_frequency_scale: scale must be > 0");
	if (s == scale) return;
	scale = s;
	coefficients();
}

void ModalBank::coefficients() {
	const std::size_t N = mm.count();
	for (std::size_t n = 0; n < N; ++n) {
		const double w = mm.omega(n) * scale, a = mm.decay_rate(n), w2 = w * w;
		const double g2 = w2 - a * a;
		double eC, eS;  // e^(-a h) * C  and  e^(-a h) * S, computed together so neither overflows
		if (g2 > 0.0) {
			// Light damping: rings while it decays
			const double g = std::sqrt(g2), e = std::exp(-a * h);
			eC = e * std::cos(g * h);
			eS = e * std::sin(g * h) / g;
		} else if (g2 < 0.0) {
			// Heavy damping: two pure decays, a slow one and a fast one
			const double g = std::sqrt(-g2);
			const double slow = std::exp(-h * w2 / (a + g));  // e^(-(a-g)h), with a-g = w^2/(a+g)
			const double fast_ratio = std::expm1(-2.0 * g * h); // e^(-2gh) - 1, accurate when g h is tiny
			eC = slow * (1.0 + 0.5 * fast_ratio);              // ½(slow + fast)
			eS = -0.5 * slow * fast_ratio / g;                 // ½(slow - fast) / g
		} else {
			// Critical damping: the limit g -> 0
			const double e = std::exp(-a * h);
			eC = e;
			eS = e * h;
		}
		const double inv_m = 1.0 / mm.modal_mass(n);
		A11[n] = eC + a * eS;
		A12[n] = eS;
		A21[n] = -w2 * eS;
		A22[n] = eC - a * eS; 
		B1[n] = (1.0 - A11[n]) / w2 * inv_m; // can have cancellation error at low modes
		B2[n] = eS * inv_m;
	}
}

std::size_t ModalBank::add_point(const Point& p) {
	std::vector<double> s(mm.count());
	for (std::size_t n = 0; n < s.size(); ++n) s[n] = mm.shape(n, p);
	phi.push_back(std::move(s));
	where.push_back(p);
	return phi.size() - 1;
}

double ModalBank::sum(const std::vector<double>& x, std::size_t i) const {
	const auto& s = phi.at(i);
	double y = 0.0;
	for (std::size_t n = 0; n < x.size(); ++n) y += x[n] * s[n];
	return y;
}

double ModalBank::displacement(std::size_t i) const { return sum(q, i); }
double ModalBank::velocity(std::size_t i) const { return sum(v, i); }
double ModalBank::predicted_displacement(std::size_t i) const { return sum(qn, i); }
double ModalBank::predicted_velocity(std::size_t i) const { return sum(vn, i); }

double ModalBank::energy() const {
	double E = 0.0;
	for (std::size_t n = 0; n < q.size(); ++n) {
		const double w = mm.omega(n) * scale;
		E += 0.5 * mm.modal_mass(n) * (v[n] * v[n] + w * w * q[n] * q[n]);
	}
	return E;
}
// must be called before predict()
void ModalBank::apply_force(std::size_t i, double F) {
	if (predicted) throw std::logic_error("ModalBank::apply_force: call before predict(), or use correct()");
	const auto& s = phi.at(i);
	for (std::size_t n = 0; n < f.size(); ++n) f[n] += s[n] * F;
}

void ModalBank::apply_impulse(std::size_t i, double J) {
	if (predicted) throw std::logic_error("ModalBank::apply_impulse: call before predict()");
	const auto& s = phi.at(i);
	for (std::size_t n = 0; n < v.size(); ++n) v[n] += s[n] * J / mm.modal_mass(n);
}

// Static deflection under a point force F at p: q_n = phi_n(p) F / (m_n w_n^2). Its displacement at
// p is F * sum phi_n(p)^2 / (m_n w_n^2), which fixes F for the requested h.
void ModalBank::pluck(std::size_t i, double hgt) {
	if (predicted) throw std::logic_error("ModalBank::pluck: call before predict()");
	const double compliance = modal_compliance(i, i);
	if (!(compliance > 0.0)) throw std::invalid_argument("ModalBank::pluck: no mode moves at this point");
	apply_static_force(i, hgt / compliance);
}

double ModalBank::modal_compliance(std::size_t i, std::size_t j) const {
	const auto &a = phi.at(i), &b = phi.at(j);
	double g = 0.0;
	for (std::size_t n = 0; n < a.size(); ++n) {
		const double w = mm.omega(n) * scale;
		g += a[n] * b[n] / (mm.modal_mass(n) * w * w);
	}
	return g;
}

void ModalBank::apply_static_force(std::size_t i, double F) {
	if (predicted) throw std::logic_error("ModalBank::apply_static_force: call before predict()");
	const auto& s = phi.at(i);
	for (std::size_t n = 0; n < q.size(); ++n) {
		const double w = mm.omega(n) * scale;
		q[n] += s[n] * F / (mm.modal_mass(n) * w * w);
	}
}

void ModalBank::reset() {
	std::fill(q.begin(), q.end(), 0.0);
	std::fill(v.begin(), v.end(), 0.0);
	std::fill(f.begin(), f.end(), 0.0);
	predicted = false;
}

void ModalBank::predict() {
	for (std::size_t n = 0; n < q.size(); ++n) {
		qn[n] = A11[n] * q[n] + A12[n] * v[n] + B1[n] * f[n];
		vn[n] = A21[n] * q[n] + A22[n] * v[n] + B2[n] * f[n];
	}
	predicted = true;
}

void ModalBank::correct(std::size_t i, double F) {
	if (!predicted) throw std::logic_error("ModalBank::correct: call predict() first");
	const auto& s = phi.at(i);
	for (std::size_t n = 0; n < q.size(); ++n) {
		qn[n] += B1[n] * s[n] * F;
		vn[n] += B2[n] * s[n] * F;
	}
}

void ModalBank::commit() {
	if (!predicted) predict();
	std::swap(q, qn);
	std::swap(v, vn);
	// A mode that has died away is at rest. Left alone it would shrink into subnormal numbers, which processors
	// handle many times more slowly (a well-damped part became about 65 times slower once it had fallen silent).
	for (std::size_t n = 0; n < q.size(); ++n)
		if (std::abs(q[n]) + std::abs(v[n]) < 1e-150) q[n] = v[n] = 0.0;
	std::fill(f.begin(), f.end(), 0.0);
	predicted = false;
}

double ModalBank::gain_y(std::size_t i, std::size_t j) const {
	const auto &a = phi.at(i), &b = phi.at(j);
	double g = 0.0;
	for (std::size_t n = 0; n < a.size(); ++n) g += a[n] * b[n] * B1[n];
	return g;
}

double ModalBank::gain_v(std::size_t i, std::size_t j) const {
	const auto &a = phi.at(i), &b = phi.at(j);
	double g = 0.0;
	for (std::size_t n = 0; n < a.size(); ++n) g += a[n] * b[n] * B2[n];
	return g;
}

double ModalBank::residual_compliance(std::size_t i, std::size_t j) const {
	if (!mm.has_static_compliance()) return 0.0;
	const auto &a = phi.at(i), &b = phi.at(j);
	double kept = 0.0;
	for (std::size_t n = 0; n < a.size(); ++n) {
		const double w = mm.omega(n);
		kept += a[n] * b[n] / (mm.modal_mass(n) * w * w);
	}
	return (mm.static_compliance(where[i], where[j]) - kept) / (scale * scale);  // stiffness ~ scale^2
}

std::vector<ModeTurn> uneven_turns(const std::vector<double>& omega, double unevenness, std::size_t reach, std::uint32_t seed) {
	if (!(unevenness >= 0.0)) throw std::invalid_argument("uneven_turns: unevenness must be >= 0");
	std::vector<ModeTurn> turns;
	for (std::size_t i = 0; i < omega.size(); ++i)
		for (std::size_t j = i + 1; j < omega.size() && j <= i + reach; ++j) {
			seed = seed * 1664525u + 1013904223u;
			const double g = 2.0 * (seed / 4294967296.0) - 1.0, wi = omega[i], wj = omega[j];
			const double angle = 0.5 * std::atan2(2.0 * unevenness * g * wi * wj, wj * wj - wi * wi);
			turns.push_back({ i, j, std::cos(angle), std::sin(angle) });
		}
	return turns;
}

} // namespace audphys
