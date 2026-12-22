#include "audphys/acoustics.hpp"
#include "audphys/special.hpp"
#include "audphys/tools.hpp"

#include <cmath>
#include <numbers>
#include <stdexcept>

namespace audphys::acoustics {

namespace {
const double PI = std::numbers::pi;
const Complex J(0.0, 1.0);
}

// ---- Waves and levels ------------------------------------------------------------------------

Complex spherical_wave_impedance(double k, double r, const Air& air) {
	const Complex jkr = J * k * r;
	return air.impedance() * jkr / (1.0 + jkr);
}

double spl(double p_rms) {
	if (!(p_rms >= 0.0)) throw std::invalid_argument("acoustics::spl: pressure must be >= 0");
	return 20.0 * std::log10(p_rms / 20e-6);
}
double pressure_from_spl(double level) { return 20e-6 * std::pow(10.0, level / 20.0); }
double intensity_level(double I) {
	if (!(I >= 0.0)) throw std::invalid_argument("acoustics::intensity_level: intensity must be >= 0");
	return 10.0 * std::log10(I / 1e-12);
}

// ---- Simple sources --------------------------------------------------------------------------

double piston_R1(double x) { return x == 0.0 ? 0.0 : 1.0 - 2.0 * special::bessel(1.0, x) / x; }
double piston_X1(double x) { return x == 0.0 ? 0.0 : 2.0 * special::struve_h(1, x) / x; }

Complex piston_impedance(double a, double w, const Air& air) {
	const double x = 2.0 * wavenumber(w, air) * a;
	return air.impedance() * PI * a * a * Complex(piston_R1(x), piston_X1(x));
}

double piston_directivity(double ka, double theta) {
	const double v = ka * std::sin(theta);
	return std::abs(v) < 1e-12 ? 1.0 : 2.0 * special::bessel(1.0, v) / v;
}

Complex pulsating_sphere_impedance(double a, double w, const Air& air) {
	const Complex jka = J * wavenumber(w, air) * a;
	return air.impedance() * 4.0 * PI * a * a * jka / (1.0 + jka);
}

double piston_axial_pressure(double a, double U0, double r, double w, const Air& air) {
	const double k = wavenumber(w, air);
	return 2.0 * air.impedance() * U0 * std::abs(std::sin(0.5 * k * (std::sqrt(r * r + a * a) - r)));
}

// ---- Modal radiation impedance -----------------------------------------------------------------
//
// Real part: kappa = k sin t turns integral_0^k h^2 kappa / sqrt(k^2 - kappa^2) into the smooth
// integral_0^{pi/2} h(k sin t)^2 k sin t dt.
// Imaginary part, just above k: kappa = k + s^2 removes the 1/sqrt singularity
// (integrand 2 h^2 kappa / sqrt(kappa + k) ds); beyond, panels one oscillation of J_m(kappa a)^2 wide
// (pi / a) with 8-point Gauss-Legendre each, and the far tail from the average decay of h^2.
Complex circular_mode_impedance(const std::function<double(double)>& h, std::size_t m, double a, double w,
                                const Air& air, double tail_coeff, double tail_power, std::size_t panels) {
	if (!(a > 0.0)) throw std::invalid_argument("circular_mode_impedance: radius must be > 0");
	if (!(tail_power > 1.0) || !(tail_coeff >= 0.0))
		throw std::invalid_argument("circular_mode_impedance: need tail_power > 1 and tail_coeff >= 0");
	const double k = wavenumber(w, air);
	const double cm = (m == 0) ? 2.0 * PI : PI;
	double re = 0.0, im = 0.0;
	if (k > 0.0) {
		re = gauss_legendre([&](double t) {
			const double kap = k * std::sin(t), hv = h(kap);
			return hv * hv * kap;
		}, 0.0, 0.5 * PI, std::size_t(2.0 * k * a) + 40);
	}
	const double d = PI / a;
	im = gauss_legendre([&](double s) {
		const double kap = k + s * s, hv = h(kap);
		return 2.0 * hv * hv * kap / std::sqrt(kap + k);
	}, 0.0, std::sqrt(d), 24);
	std::vector<double> x, wt;
	gauss_legendre_nodes(8, x, wt);
	double lo = k + d;
	for (std::size_t p = 0; p < panels; ++p, lo += d) {
		const double mid = lo + 0.5 * d;
		for (std::size_t i = 0; i < x.size(); ++i) {
			const double kap = mid + 0.5 * d * x[i], hv = h(kap);
			im += 0.5 * d * wt[i] * hv * hv * kap / std::sqrt(kap * kap - k * k);
		}
	}
	// tail: h^2 ~ C kappa^-p on average, and kappa / sqrt(kappa^2 - k^2) ~ 1 + k^2 / (2 kappa^2)
	const double K = lo, p = tail_power;
	im += tail_coeff * (std::pow(K, 1.0 - p) / (p - 1.0) + 0.5 * k * k * std::pow(K, -1.0 - p) / (p + 1.0));
	return air.get_rho() * w * cm * Complex(re, im);
}

// ---- Radiators ---------------------------------------------------------------------------------

namespace {

// Kernel of the Rayleigh integral and of its gradient with respect to the observation point
void rayleigh_add(double weight, double v, double k, const Point& x, double xs, double ys, double zs,
                  Complex& p, std::array<Complex, 3>& g) {
	const double dx = x.x - xs, dy = x.y - ys, dz = x.z - zs;
	const double R = std::sqrt(dx * dx + dy * dy + dz * dz);
	const Complex e = std::exp(-J * k * R) / R;
	p += weight * v * e;
	const Complex dR = -(J * k + 1.0 / R) * e * weight * v / R;  // d/dR (e^{-jkR}/R), times dR/dx = (x - xi)/R
	g[0] += dR * dx;
	g[1] += dR * dy;
	g[2] += dR * dz;
}

} // namespace

BaffledCircle::BaffledCircle(const ModalModel& model, double radius, Point centre, Air air_)
	: mm(model), a(radius), c0(centre), air(air_) {
	if (!(radius > 0.0)) throw std::invalid_argument("BaffledCircle: radius must be > 0");
}

void BaffledCircle::field(std::size_t n, double w, const Point& x, Complex& p, std::array<Complex, 3>& g) const {
	if (x.z <= c0.z) throw std::invalid_argument("BaffledCircle: the listening point must be in front of the baffle (z > centre.z)");
	const double k = wavenumber(w, air);
	// Resolution: enough points for the mode's own pattern (estimated from its frequency on the part
	// is not possible in general, so generous fixed counts) and for e^{-jkR} across the surface
	const std::size_t nr = std::max<std::size_t>(64, std::size_t(1.5 * k * a) + 32);
	const std::size_t nt = std::max<std::size_t>(160, std::size_t(3.0 * k * a) + 64);
	std::vector<double> xr, wr;
	gauss_legendre_nodes(nr, xr, wr);
	p = 0.0;
	g = { 0.0, 0.0, 0.0 };
	for (std::size_t i = 0; i < nr; ++i) {
		const double r = 0.5 * a * (xr[i] + 1.0), wrad = 0.5 * a * wr[i] * r;
		for (std::size_t j = 0; j < nt; ++j) {
			const double th = 2.0 * PI * double(j) / double(nt);
			const double px = r * std::cos(th), py = r * std::sin(th);
			const double v = mm.shape(n, { px, py });
			if (v != 0.0) rayleigh_add(wrad * 2.0 * PI / double(nt), v, k, x, c0.x + px, c0.y + py, c0.z, p, g);
		}
	}
	const Complex f = J * w * air.get_rho() / (2.0 * PI);
	p *= f;
	for (auto& c : g) c *= f;
}

BaffledRectangle::BaffledRectangle(const ModalModel& model, double lx_, double ly_, Point corner, Air air_)
	: mm(model), lx(lx_), ly(ly_), c0(corner), air(air_) {
	if (!(lx_ > 0.0) || !(ly_ > 0.0)) throw std::invalid_argument("BaffledRectangle: sides must be > 0");
}

void BaffledRectangle::field(std::size_t n, double w, const Point& x, Complex& p, std::array<Complex, 3>& g) const {
	if (x.z <= c0.z) throw std::invalid_argument("BaffledRectangle: the listening point must be in front of the baffle");
	const double k = wavenumber(w, air);
	const std::size_t nx = std::max<std::size_t>(64, std::size_t(1.5 * k * lx) + 32);
	const std::size_t ny = std::max<std::size_t>(64, std::size_t(1.5 * k * ly) + 32);
	std::vector<double> ux, wx, uy, wy;
	gauss_legendre_nodes(nx, ux, wx);
	gauss_legendre_nodes(ny, uy, wy);
	p = 0.0;
	g = { 0.0, 0.0, 0.0 };
	for (std::size_t i = 0; i < nx; ++i)
		for (std::size_t j = 0; j < ny; ++j) {
			const double px = 0.5 * lx * (ux[i] + 1.0), py = 0.5 * ly * (uy[j] + 1.0);
			const double v = mm.shape(n, { px, py });
			if (v != 0.0) rayleigh_add(0.25 * lx * ly * wx[i] * wy[j], v, k, x, c0.x + px, c0.y + py, c0.z, p, g);
		}
	const Complex f = J * w * air.get_rho() / (2.0 * PI);
	p *= f;
	for (auto& c : g) c *= f;
}

PointSource::PointSource(std::size_t modes, VolumeVelocity Q_, Point position, Air air_, bool half_space)
	: count(modes), Q(std::move(Q_)), pos(position), air(air_), factor(half_space ? 2.0 : 1.0) {
	if (!Q) throw std::invalid_argument("PointSource: no volume velocity function");
}

void PointSource::field(std::size_t n, double w, const Point& x, Complex& p, std::array<Complex, 3>& g) const {
	const double k = wavenumber(w, air);
	const double dx = x.x - pos.x, dy = x.y - pos.y, dz = x.z - pos.z;
	const double R = std::sqrt(dx * dx + dy * dy + dz * dz);
	if (!(R > 0.0)) throw std::invalid_argument("PointSource: the listening point must not be the source itself");
	p = factor * J * w * air.get_rho() * Q(n, w) * std::exp(-J * k * R) / (4.0 * PI * R);
	const Complex dR = -(J * k + 1.0 / R) * p / R;
	g = { dR * dx, dR * dy, dR * dz };
}

// ---- Microphone -------------------------------------------------------------------------------

double point_force_pressure(double sigma, double r, const Air& air) {
	if (!(sigma > 0.0) || !(r > 0.0)) throw std::invalid_argument("point_force_pressure: need sigma, r > 0");
	return air.get_rho() / (2.0 * PI * sigma * r);
}

double bend_round(double a, double w, const Air& air) {
	const double ka = w * a / air.get_c();
	return 1.0 / (1.0 + ka * ka);
}

StoredField::StoredField(std::vector<Point> places_, std::vector<std::vector<Sound>> sound_, Point reference, double k_freq)
	: places(std::move(places_)), sound(std::move(sound_)), ref(reference), scale(k_freq) {
	if (places.empty()) throw std::invalid_argument("StoredField: needs at least one place");
	for (const auto& s : sound) if (s.size() != places.size()) throw std::invalid_argument("StoredField: every mode needs a sound at every place");
}

void StoredField::field(std::size_t n, double, const Point& x, Complex& p, std::array<Complex, 3>& grad) const {
	std::size_t best = 0;
	double least = 1e300;
	for (std::size_t k = 0; k < places.size(); ++k) {
		const double dx = x.x - places[k].x, dy = x.y - places[k].y, dz = x.z - places[k].z, d = dx * dx + dy * dy + dz * dz;
		if (d < least) { least = d; best = k; }
	}
	const Sound& s = sound[n][best];
	p = scale * s.p;
	for (std::size_t i = 0; i < 3; ++i) grad[i] = scale * s.grad[i];
}

Complex microphone_gain(const Microphone& mic, double w, const Air& air, const Complex& p,
                        const std::array<Complex, 3>& grad) {
	const double n = std::sqrt(mic.axis.x * mic.axis.x + mic.axis.y * mic.axis.y + mic.axis.z * mic.axis.z);
	if (!(n > 0.0)) throw std::invalid_argument("Microphone: axis must be non-zero");
	if (!(mic.pattern >= 0.0 && mic.pattern <= 1.0)) throw std::invalid_argument("Microphone: pattern must be in [0, 1]");
	if (!(mic.diaphragm_hz > 0.0) || !(mic.diaphragm_q > 0.0))
		throw std::invalid_argument("Microphone: diaphragm frequency and Q must be > 0");
	// particle velocity u = -grad p / (j w rho); component along the axis
	const Complex grad_axis = (grad[0] * mic.axis.x + grad[1] * mic.axis.y + grad[2] * mic.axis.z) / n;
	const Complex u_axis = -grad_axis / (J * w * air.get_rho());
	const Complex s = (1.0 - mic.pattern) * p - mic.pattern * air.impedance() * u_axis;
	const double f = w / (2.0 * PI * mic.diaphragm_hz);
	const Complex H = 1.0 / Complex(1.0 - f * f, f / mic.diaphragm_q);
	return s * H;
}

} // namespace audphys::acoustics
