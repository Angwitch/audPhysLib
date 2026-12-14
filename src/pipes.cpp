#include "audphys/pipes.hpp"
#include "audphys/tools.hpp"

#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

namespace audphys::pipes {

namespace {
const double PI = std::numbers::pi;
const Complex J(0.0, 1.0);
}

Pipe::Pipe(double length, double radius, End far_end, Air air_) : L(length), a(radius), end(far_end), air(air_) {
	if (!(length > 0.0) || !(radius > 0.0)) throw std::invalid_argument("Pipe: length and radius must be > 0");
}

double Pipe::area() const { return PI * a * a; }
double Pipe::characteristic_impedance() const { return air.impedance() / area(); }

double Pipe::wall_attenuation(double w) const {
	return std::sqrt(w * air.get_eta() / 2.0) / (a * air.get_c()) * (1.0 + (air.get_gamma() - 1.0) / std::sqrt(air.get_prandtl()));
}

Complex Pipe::wavenumber(double w) const {
	const double al = wall_attenuation(w);
	return Complex(w / air.get_c() + al, -al);
}

double Pipe::end_correction() const {
	switch (end) {
	case End::OpenUnflanged: return 0.6133 * a;
	case End::OpenFlanged:   return 0.8216 * a;
	case End::Closed:        return 0.0;
	}
	return 0.0;
}

Complex Pipe::end_impedance(double w) const {
	if (end == End::Closed) return Complex(std::numeric_limits<double>::infinity(), 0.0);
	struct Fit { double beta, eta, a1, a2, a3, b1, b2, b3, b4; };
	static constexpr Fit unflanged{ 0.5, 0.6133, 0.800, 0.266, 0.0263, 0.0599, 0.238, -0.0153, 0.00150 };
	static constexpr Fit flanged{ 1.0, 0.8216, 0.730, 0.372, 0.0231, 0.244, 0.723, -0.0198, 0.00366 };
	const Fit& f = (end == End::OpenFlanged) ? flanged : unflanged;
	const double k = w / air.get_c(), x = k * a, x2 = x * x, x4 = x2 * x2, x6 = x4 * x2;
	const double modulus = (1.0 + f.a1 * x2) / (1.0 + (f.beta + f.a1) * x2 + f.a2 * x4 + f.a3 * x6);
	const double l = a * f.eta * (1.0 + f.b1 * x2) / (1.0 + f.b2 * x2 + f.b3 * x4 + f.b4 * x6);
	const Complex R = -modulus * std::exp(Complex(0.0, -2.0 * k * l));
	return characteristic_impedance() * (1.0 + R) / (1.0 - R);
}

Complex Pipe::input_impedance(double w) const {
	const Complex k = wavenumber(w), c = std::cos(k * L), s = std::sin(k * L);
	const double Z0 = characteristic_impedance();
	if (end == End::Closed) return -J * Z0 * c / s;
	const Complex ZL = end_impedance(w);
	return Z0 * (ZL * c + J * Z0 * s) / (Z0 * c + J * ZL * s);
}

Complex Pipe::end_flow_ratio(double w) const {
	if (end == End::Closed) return 0.0;
	const Complex k = wavenumber(w);
	return 1.0 / (std::cos(k * L) + J * (end_impedance(w) / characteristic_impedance()) * std::sin(k * L));
}

// Peaks of |Z_in|: scan, refine the maximum, then the two half-power points. For a single resonance
// j w C / (w_n^2 - w^2 + 2 j a w) the maximum of |Z| is exactly at w_n, the half-power points are exactly
// 2a apart, and the peak height is C / 2a. Where a broad peak overlaps its neighbours so much that |Z| does
// not fall to the half-power level within half a spacing on one side, the other side alone gives a; on
// neither side, the curvature at the top does: |Z|^2 ~ Zp^2 / (1 + (w - w_n)^2 / a^2), so
// a = sqrt(2 Zp^2 / -(|Z|^2)'').
// BUG: Each mode is fitted toits own peak in isolation, so where peaks overlap, sum of modes over shoot.
// Potential fixes: turning ModalModel to complex (expensive and requires refitting everything)
ModalModel input_modal_model(const Pipe& pipe, double omega_max) {
	const double c = pipe.get_air().get_c();
	const double spacing = PI * c / (pipe.get_length() + pipe.end_correction());  // between resonances
	const double dw = spacing / 50.0;
	auto mag = [&](double w) { return std::abs(pipe.input_impedance(w)); };
	std::vector<double> wn, an, mn;
	double w0 = 0.25 * dw, m0 = mag(w0), w1 = w0 + dw, m1 = mag(w1);
	for (double w2 = w1 + dw; w2 < 1.05 * omega_max + 2 * dw; w2 += dw) {
		const double m2 = mag(w2);
		if (m1 > m0 && m1 >= m2) {
			// golden-section search for the maximum on [w0, w2]
			double lo = w0, hi = w2;
			const double g = (std::sqrt(5.0) - 1.0) / 2.0;
			double x1 = hi - g * (hi - lo), x2 = lo + g * (hi - lo), f1 = mag(x1), f2 = mag(x2);
			for (int it = 0; it < 200 && hi - lo > 1e-12 * hi; ++it) {
				if (f1 < f2) { lo = x1; x1 = x2; f1 = f2; x2 = lo + g * (hi - lo); f2 = mag(x2); }
				else { hi = x2; x2 = x1; f2 = f1; x1 = hi - g * (hi - lo); f1 = mag(x1); }
			}
			const double wp = 0.5 * (lo + hi), Zp = mag(wp);
			if (wp <= omega_max) {
				auto half = [&](double w) { return mag(w) - Zp / std::sqrt(2.0); };
				const double reach = 0.5 * spacing, left = std::max(wp - reach, 1e-9), right = wp + reach;
				const bool has_l = half(left) < 0.0, has_r = half(right) < 0.0;
				double alpha = 0.0;
				if (has_l && has_r) {
					const double wl = brent(half, left, wp, 1e-13 * wp, std::size_t(200));
					const double wr = brent(half, wp, right, 1e-13 * wp, std::size_t(200));
					alpha = 0.5 * (wr - wl);
				} else if (has_l) {
					alpha = wp - brent(half, left, wp, 1e-13 * wp, std::size_t(200));
				} else if (has_r) {
					alpha = brent(half, wp, right, 1e-13 * wp, std::size_t(200)) - wp;
				} else {
					const double fp = Zp * Zp;
					alpha = 0.01 * spacing;
					for (int pass = 0; pass < 3; ++pass) {
						const double h = std::min(0.05 * alpha, 0.25 * dw);
						const double d2 = (std::norm(pipe.input_impedance(wp + h)) - 2.0 * fp + std::norm(pipe.input_impedance(wp - h))) / (h * h);
						if (!(d2 < 0.0)) break;
						alpha = std::sqrt(2.0 * fp / -d2);
					}
				}
				wn.push_back(wp);
				an.push_back(alpha);
				mn.push_back(1.0 / (2.0 * alpha * Zp));  // modal "mass" 1 / C_n
			}
		}
		w0 = w1; m0 = m1; w1 = w2; m1 = m2;
	}
	return ModalModel(std::move(wn), std::move(an), std::move(mn), [](std::size_t, const Point&) { return 1.0; });
}

std::shared_ptr<acoustics::Radiator> end_radiator(const Pipe& pipe, const ModalModel& model, Point end_position) {
	// Per unit input pressure of a mode at w: U_in = 1 / Z_in, and U_end = (U_end / U_in) U_in
	const Pipe p = pipe;
	return std::make_shared<acoustics::PointSource>(
		model.count(),
		[p](std::size_t, double w) { return p.end_flow_ratio(w) / p.input_impedance(w); },
		end_position, pipe.get_air(), pipe.get_end() == End::OpenFlanged);
}

} // namespace audphys::pipes
