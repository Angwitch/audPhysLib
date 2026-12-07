#include "audphys/oscillators.hpp"

namespace audphys::oscillators {

WaveMotion::WaveMotion(const Oscillator& o, double x0, double v0, Drive drive_)
	: osc(o), drive(drive_) {
	const double w0 = osc.natural_frequency();
	a = osc.alpha();
	driven = drive.F != 0.0;
	if (driven && !(drive.w > 0.0)) throw std::invalid_argument("WaveMotion: drive frequency must be > 0");

	// Steady part first: its value at t = 0 is subtracted from the initial conditions.
	if (driven) {
		const std::complex<double> Z = osc.mechanical_impedance(drive.w);
		secular = (std::abs(Z) <= 1e-12 * osc.get_mass() * w0);
		if (secular) {
			X = std::numeric_limits<double>::infinity();
			theta = 0.0;
		} else {
			X = drive.F / (drive.w * std::abs(Z));
			theta = std::arg(Z);
		}
	}
	const double xh0 = x0 - particular(0.0, 0);
	const double vh0 = v0 - particular(0.0, 1);

	// Regime. "Critical" is taken with a relative tolerance: exact equality of two computed
	// doubles is luck, and the critical formula is the continuous limit of the other two.
	const double gap = a - w0;
	if (std::abs(gap) <= 1e-12 * w0) {
		reg = Regime::Critical;
		C1 = xh0;
		C2 = vh0 + a * xh0;
	} else if (gap < 0.0) {
		reg = Regime::Underdamped;
		wd = std::sqrt(w0 * w0 - a * a);
		Cc = { xh0, -(vh0 + a * xh0) / wd };  // Re(Cc e^{j wd t}) = C1 cos + C2 sin
	} else {
		reg = Regime::Overdamped;
		const double root = std::sqrt(a * a - w0 * w0);
		r1 = -a + root;
		r2 = -a - root;
		C1 = (vh0 - r2 * xh0) / (r1 - r2);
		C2 = xh0 - C1;
	}
}

double WaveMotion::homogeneous(double t, int k) const {
	switch (reg) {
	case Regime::Underdamped: {
		const std::complex<double> s(-a, wd);
		std::complex<double> sk(1.0, 0.0);
		for (int i = 0; i < k; ++i) sk *= s;
		return std::real(Cc * sk * std::exp(s * t));
	}
	case Regime::Critical: {
		const double e = std::exp(-a * t), u = C1 + C2 * t;
		if (k == 0) return e * u;
		if (k == 1) return e * (C2 - a * u);
		return e * (a * a * u - 2.0 * a * C2);
	}
	case Regime::Overdamped:
		return C1 * std::pow(r1, k) * std::exp(r1 * t) + C2 * std::pow(r2, k) * std::exp(r2 * t);
	}
	return 0.0;
}

double WaveMotion::particular(double t, int k) const {
	if (!driven) return 0.0;
	const double w = drive.w;
	if (secular) {
		const double g = drive.F / (2.0 * osc.get_mass() * w);  // x_p = g t sin(w t)
		const double s = std::sin(w * t), c = std::cos(w * t);
		if (k == 0) return g * t * s;
		if (k == 1) return g * (s + w * t * c);
		return g * (2.0 * w * c - w * w * t * s);
	}
	const double ph = w * t - theta;
	if (k == 0) return X * std::sin(ph);
	if (k == 1) return X * w * std::cos(ph);
	return -X * w * w * std::sin(ph);
}

ModalModel modal_model(const Oscillator& o) {
	ModalModel m({ o.natural_frequency() }, { o.alpha() }, { o.get_mass() },
	             [](std::size_t, const Point&) { return 1.0; });
	const double K = o.get_K();
	m.set_static_compliance([K](const Point&, const Point&) { return 1.0 / K; });  // one mode: nothing missing
	return m;
}

} // namespace audphys::oscillators
