#include "check.hpp"
#include "audphys/audphys.hpp"

#include <cmath>
#include <complex>
#include <numbers>
#include <tuple>
#include <vector>

using namespace audphys;
using Complex = std::complex<double>;

namespace {
const double PI = std::numbers::pi;
const Air air;
// A pipe's modal model as an impedance: its modes plus the residual inertance of the modes it left out
// (static compliance minus the kept modes' zero-frequency share)
Complex model_impedance(const ModalModel& m, double w) {
	Complex Z = 0.0;
	double kept = 0.0;
	for (std::size_t n = 0; n < m.count(); ++n) {
		Z += Complex(0.0, w) / m.modal_mass(n) / Complex(m.omega(n) * m.omega(n) - w * w, 2.0 * m.decay_rate(n) * w);
		kept += 1.0 / (m.modal_mass(n) * m.omega(n) * m.omega(n));
	}
	return Z + Complex(0.0, w * (m.static_compliance({}, {}) - kept));
}

ModalModel piston_mode(double w, double a) {  // one undamped mode moving the whole disc (shape 1)
	return ModalModel({ w }, { 0.0 }, { 1.0 }, [a](std::size_t, const Point& p) { return std::hypot(p.x, p.y) <= a ? 1.0 : 0.0; });
}
}

TEST(acoustics_wave_relations) {
	CHECK_NEAR(acoustics::spl(1.0), 93.9794, 1e-6);  // 1 Pa rms
	CHECK_NEAR(acoustics::pressure_from_spl(94.0), 1.0024, 1e-4);
	// far from a point source the wave becomes plane: p / u -> rho c
	CHECK_NEAR(std::abs(acoustics::spherical_wave_impedance(100.0, 100.0, air)), air.impedance(), 1e-8);
	// tabulated piston functions (Kinsler table): R1(2) = 1 - J1(2) = 0.42328, X1(2) = H1(2) = 0.64676
	CHECK_NEAR(acoustics::piston_R1(2.0), 0.423275, 1e-5);
	CHECK_NEAR(acoustics::piston_X1(2.0), 0.646764, 1e-5);
	// directivity: 1 on axis, first null where ka sin t = j_11
	CHECK_NEAR(acoustics::piston_directivity(5.0, 0.0), 1.0, 1e-12);
	CHECK_ABS(acoustics::piston_directivity(5.0, std::asin(3.831705970207512 / 5.0)), 0.0, 1e-9);
	// small pulsating sphere: a mass of air 3 times its volume (rho 4 pi a^3) moves with it
	const double a = 0.01, w = 2.0 * PI * 50.0;
	CHECK_NEAR(acoustics::pulsating_sphere_impedance(a, w, air).imag() / w, air.get_rho() * 4.0 * PI * a * a * a, 1e-3);
}

// The general modal integral, fed the piston's Hankel transform, must reproduce the closed form.
TEST(acoustics_modal_integral_matches_piston) {
	const double a = 0.1;
	for (double ka : { 0.1, 0.5, 1.0, 2.0, 5.0, 12.0 }) {
		const double w = ka / a * air.get_c();
		const Complex Z = acoustics::circular_mode_impedance(
			[a](double kap) { return kap < 1e-12 ? a * a / 2 : a * special::bessel(1.0, kap * a) / kap; },
			0, a, w, air, a / PI, 3.0, 2000);
		const Complex Zp = acoustics::piston_impedance(a, w, air);
		CHECK_NEAR(Z.real(), Zp.real(), 1e-6);
		CHECK_NEAR(Z.imag(), Zp.imag(), 1e-5);
	}
}

// The Rayleigh integral of a uniform disc on its axis has a closed form (Kinsler 7.4.6).
TEST(acoustics_baffled_circle_on_axis) {
	const double a = 0.1;
	for (double f : { 200.0, 1500.0, 6000.0 }) {
		const double w = 2.0 * PI * f;
		acoustics::BaffledCircle disc(piston_mode(w, a), a, { 0.0, 0.0, 0.0 }, air);
		for (double r : { 0.05, 0.3, 2.0 }) {
			Complex p;
			std::array<Complex, 3> g;
			disc.field(0, w, { 0.0, 0.0, r }, p, g);
			CHECK_NEAR(std::abs(p), acoustics::piston_axial_pressure(a, 1.0, r, w, air), 2e-4);
			// gradient against a central difference of the pressure
			Complex p1, p2;
			std::array<Complex, 3> g1, g2;
			const double d = 1e-5;
			disc.field(0, w, { 0.0, 0.0, r + d }, p1, g1);
			disc.field(0, w, { 0.0, 0.0, r - d }, p2, g2);
			CHECK_NEAR(std::abs(g[2]), std::abs((p1 - p2) / (2.0 * d)), 1e-4);
		}
		// off axis, far away: the directivity pattern
		const double R = 30.0, th = 0.4, k = w / air.get_c();
		Complex p0, pt;
		std::array<Complex, 3> g;
		disc.field(0, w, { 0.0, 0.0, R }, p0, g);
		disc.field(0, w, { R * std::sin(th), 0.0, R * std::cos(th) }, pt, g);
		CHECK_ABS(std::abs(pt) / std::abs(p0), std::abs(acoustics::piston_directivity(k * a, th)), 2e-3);
	}
}

TEST(acoustics_point_source_and_microphones) {
	const double w = 2.0 * PI * 100.0, k = w / air.get_c(), r = 0.2;
	acoustics::PointSource src(1, [](std::size_t, double) { return Complex(1e-3, 0.0); }, { 0.0, 0.0, 0.0 }, air);
	Complex p;
	std::array<Complex, 3> g;
	src.field(0, w, { 0.0, 0.0, r }, p, g);
	CHECK_NEAR(std::abs(p), air.get_rho() * w * 1e-3 / (4.0 * PI * r), 1e-12);
	acoustics::Microphone mic;
	mic.position = { 0.0, 0.0, r };
	mic.axis = { 0.0, 0.0, -1.0 };       // facing the source
	mic.diaphragm_hz = 1e9;              // flat
	mic.pattern = 0.0;
	CHECK_NEAR(std::abs(acoustics::microphone_gain(mic, w, air, p, g)), std::abs(p), 1e-9);
	// figure-of-8 facing the source: rho c u, which near the source is bigger than p by |1 + 1/(jkr)|
	// (the proximity effect)
	mic.pattern = 1.0;
	CHECK_NEAR(std::abs(acoustics::microphone_gain(mic, w, air, p, g)) / std::abs(p), std::abs(1.0 + 1.0 / Complex(0.0, k * r)), 1e-6);
	// ... and side-on it hears nothing
	mic.axis = { 1.0, 0.0, 0.0 };
	CHECK_ABS(std::abs(acoustics::microphone_gain(mic, w, air, p, g)), 0.0, 1e-12);
	// cardioid from behind: only the near-field remainder 1 / (2 k r), nothing far away
	mic.pattern = 0.5;
	mic.axis = { 0.0, 0.0, 1.0 };
	for (double R : { 0.2, 200.0 }) {
		mic.position = { 0.0, 0.0, R };
		src.field(0, w, mic.position, p, g);
		CHECK_NEAR(std::abs(acoustics::microphone_gain(mic, w, air, p, g)) / std::abs(p), 0.5 / (k * R), 1e-9);
	}
}

// A membrane's (0, n) mode at low frequency radiates like a small source of strength integral(phi dS):
//     R = rho w^2 (integral phi dS)^2 / (2 pi c)
TEST(acoustics_membrane_radiation_low_frequency) {
	membranes::CircularMembrane head(0.3, 3000.0, 0.25);
	for (std::size_t n : { 1u, 2u }) {
		const double j = special::bessel_zeros(0, n).back();
		const double S = 2.0 * PI * 0.09 * special::bessel(1.0, j) / j;
		const double w = 2.0 * PI * 4.0;  // ka = 0.02
		const Complex Z = membranes::radiation_impedance(head, 0, n, w, air);
		CHECK_NEAR(Z.real(), air.get_rho() * w * w * S * S / (2.0 * PI * air.get_c()), 2e-4);
	}
}

// Air loading lowers every frequency and pulls the timpani's (m, 1) modes toward 2 : 3 : 4 : 5.
TEST(acoustics_air_loaded_membrane) {
	membranes::CircularMembrane head(0.32, 5360.0, 0.262);
	const auto vac = membranes::modal_model(head, 2.0 * PI * 700.0, 0.0);
	const auto loaded = membranes::air_loaded_model(head, air, 2.0 * PI * 700.0, 0.0, 1.2 * PI * 0.32 * 0.32 * 0.32, 2);
	auto f = [&](const ModalModel& mm, std::size_t m) {  // lowest (m, 1) frequency, found by its shape
		for (std::size_t n = 0; n < mm.count(); ++n) {
			const double s0 = mm.shape(n, { 0.2, 0.0, 0.0 });
			const double s1 = mm.shape(n, { 0.2 * std::cos(PI / (2.0 * double(m) + 0.0001)), 0.2 * std::sin(PI / (2.0 * double(m) + 0.0001)), 0.0 });
			if (m == 0 ? mm.shape(n, {}) != 0.0 : (mm.shape(n, {}) == 0.0 && s0 > 0.0 && std::abs(s1) < 1e-3 * s0))
				return mm.omega(n) / (2.0 * PI);
		}
		return 0.0;
	};
	const double v11 = f(vac, 1), l11 = f(loaded, 1);
	CHECK(l11 < v11);
	CHECK_NEAR(f(vac, 2) / v11, 5.135622 / 3.831706, 1e-6);
	// measured on a real kettledrum (Packer): 1.50, 1.98, 2.44. Model: 1.47, 1.92, 2.37; vacuum: 1.34, 1.66, 1.97
	CHECK_NEAR(f(loaded, 2) / l11, 1.468, 3e-3);
	CHECK_NEAR(f(loaded, 3) / l11, 1.923, 3e-3);
	// the closed kettle stiffens the (0, 1) mode only
	const auto open = membranes::air_loaded_model(head, air, 2.0 * PI * 700.0, 0.0, 0.0, 2);
	CHECK(f(loaded, 0) > 1.2 * f(open, 0));
	CHECK_NEAR(f(loaded, 1), f(open, 1), 1e-12);
}

TEST(acoustics_pipe_resonances) {
	// closed far end: Z_in = -j Z0 cot kL peaks at n c / 2L (slightly lower: the wall boundary layer slows the wave)
	pipes::Pipe closed(0.5, 0.01, pipes::End::Closed, air);
	const auto mc = pipes::input_modal_model(closed, 2.0 * PI * 1500.0);
	CHECK(mc.count() == 4);
	// phase speed c / (1 + alpha / k)
	for (std::size_t n = 0; n < mc.count(); ++n) {
		const double f0 = double(n + 1) * air.get_c() / 1.0, w0 = 2.0 * PI * f0;
		CHECK_NEAR(mc.omega(n) / (2.0 * PI), f0 / (1.0 + closed.wall_attenuation(w0) * air.get_c() / w0), 3e-4);
	}
	// open unflanged end: odd quarter-wave resonances (2n - 1) c / 4 (L + 0.6133 a)
	pipes::Pipe open(0.6, 0.0075, pipes::End::OpenUnflanged, air);
	const auto mo = pipes::input_modal_model(open, 2.0 * PI * 1500.0);
	for (std::size_t n = 0; n < mo.count(); ++n)
		CHECK_NEAR(mo.omega(n) / (2.0 * PI), (2 * n + 1) * air.get_c() / (4.0 * (0.6 + 0.6133 * 0.0075)), 2e-2);
	// the model (all modes and the residual inertance together) reproduces every exact impedance peak;
	// the wall loss alone sets the first width: a = c alpha for a closed pipe
	for (std::size_t n = 0; n < mo.count(); ++n)
		CHECK_NEAR(std::abs(model_impedance(mo, mo.omega(n))), std::abs(open.input_impedance(mo.omega(n))), 1e-9);
	CHECK_NEAR(mc.decay_rate(0), air.get_c() * closed.wall_attenuation(mc.omega(0)), 1e-2);
	// the sum of modes stays close to the exact impedance between peaks too
	const double w = 2.0 * PI * 420.0;
	Complex Z = 0.0;
	for (std::size_t n = 0; n < mo.count(); ++n)
		Z += Complex(0.0, w) / mo.modal_mass(n) / Complex(mo.omega(n) * mo.omega(n) - w * w, 2.0 * mo.decay_rate(n) * w);
	CHECK_NEAR(std::abs(Z), std::abs(open.input_impedance(w)), 2e-2);
	// the flow leaving a lossless-ish open end at the first resonance is large compared with the input flow
	CHECK(std::abs(open.end_flow_ratio(mo.omega(0))) > 10.0);
}

// The reed starts the column only above the blowing pressure where its negative resistance beats the
// pipe's loss at the first resonance:  (3x - 1) / (2 sqrt x) = Z0 / (zeta Z_peak),  x = p_mouth / P_M
TEST(acoustics_reed_threshold) {
	pipes::Pipe pipe(0.6, 0.0075, pipes::End::OpenUnflanged, air);
	const auto mm = pipes::input_modal_model(pipe, 2.0 * PI * 5000.0);
	const double Z0 = pipe.characteristic_impedance(), PM = 6000.0, zeta = 0.35;
	const double A = zeta / (Z0 * std::sqrt(2.0 / (air.get_rho() * PM)));
	const double r = Z0 / (zeta * std::abs(pipe.input_impedance(mm.omega(0))));
	const double x = brent([r](double x) { return (3.0 * x - 1.0) / (2.0 * std::sqrt(x)) - r; }, 0.3, 1.0, 1e-14, std::size_t(100));
	auto rms = [&](double pm, std::size_t from) {
		Instrument ins(48000.0);
		const auto p = ins.add_part(mm);
		const auto s = ins.at(p, {});
		ins.add<Reed>(s, pm, PM, A);
		ins.add_pickup(s, Measure::Velocity);  // mouthpiece pressure [Pa]
		const auto y = ins.render(48000);
		double e = 0.0, mean = 0.0;
		for (std::size_t k = from; k < from + 12000; ++k) mean += y[0][k] / 12000.0;
		for (std::size_t k = from; k < from + 12000; ++k) e += (y[0][k] - mean) * (y[0][k] - mean);
		return std::sqrt(e / 12000.0);
	};
	// just below: the start-up transient dies away; just above: it grows into a steady tone
	CHECK(rms(0.97 * x * PM, 36000) < 0.5 * rms(0.97 * x * PM, 12000));
	CHECK(rms(1.03 * x * PM, 36000) > 300.0);
}

// A microphone in front of a sounding mode hears the steady-state field: pressure amplitude and phase
// at the right moment, after the travel time.
TEST(acoustics_microphone_in_instrument) {
	const double fs = 48000.0, w = 2.0 * PI * 440.0, a = 0.1;
	Instrument ins(fs);
	const auto p = ins.add_part(piston_mode(w, a));
	auto rad = std::make_shared<acoustics::BaffledCircle>(ins.part(p).model(), a, Point{ 0.0, 0.0, 0.0 }, air);
	ins.set_radiator(p, rad);
	acoustics::Microphone mic;
	mic.position = { 0.3, 0.1, 1.5 };
	mic.diaphragm_hz = 1e9;
	mic.self_noise_dba = -300.0;
	mic.sensitivity = 1.0;
	ins.add_microphone(mic);
	ins.strike(ins.at(p, {}), 1.0);  // modal velocity sin-free: v = cos(w t) after the impulse (mass 1)
	Complex P;
	std::array<Complex, 3> g;
	rad->field(0, w, mic.position, P, g);
	const auto y = ins.render(4800);
	const double dt = 1.0 / fs;
	double worst = 0.0;
	for (std::size_t k = 1000; k < 4800; ++k) {
		const double t = double(k + 1) * dt;  // output k is read after step k + 1
		const double expect = (P * std::polar(1.0, w * t)).real();
		worst = std::max(worst, std::abs(y[0][k] - expect));
	}
	CHECK_ABS(worst / std::abs(P), 0.0, 1e-5);
	// before the sound arrives there is silence
	CHECK_ABS(y[0][100], 0.0, 1e-12);
}

TEST(acoustics_rejects_bad_input) {
	using namespace acoustics;
	CHECK_THROWS(spl(-1.0));
	CHECK_THROWS(intensity_level(-1e-6));
	CHECK(std::isinf(spl(0.0)));
	CHECK_THROWS(PointSource(1, nullptr, Point{ 0, 0, 0 }));
	const PointSource src(1, [](std::size_t, double) { return Complex(1e-4, 0.0); }, Point{ 0.1, 0.2, 0.3 });
	Complex p;
	std::array<Complex, 3> g;
	CHECK_THROWS(src.field(0, 1000.0, Point{ 0.1, 0.2, 0.3 }, p, g));
	src.field(0, 1000.0, Point{ 1.0, 0.2, 0.3 }, p, g);
	Microphone mic;
	mic.position = { 1.0, 0.2, 0.3 };
	CHECK(std::isfinite(std::abs(microphone_gain(mic, 1000.0, air, p, g))));
	mic.pattern = 1.5;
	CHECK_THROWS(microphone_gain(mic, 1000.0, air, p, g));
	mic.pattern = 0.5;
	mic.diaphragm_hz = 0.0;
	CHECK_THROWS(microphone_gain(mic, 1000.0, air, p, g));
	auto h = [](double kap) { return 1.0 / (1.0 + kap * kap); };
	CHECK_THROWS(circular_mode_impedance(h, 0, 0.1, 1000.0, air, 1.0, 1.0, 4));
	CHECK_THROWS(circular_mode_impedance(h, 0, 0.0, 1000.0, air, 1.0, 4.0, 4));
}

TEST(acoustics_pipe_broad_peaks_are_fitted) {
	using pipes::End;
	for (auto [end, L, a, fmax] : { std::tuple{ End::Closed, 1.5, 0.003, 8000.0 }, std::tuple{ End::OpenUnflanged, 1.5, 0.003, 20000.0 },
	                                 std::tuple{ End::OpenFlanged, 0.1, 0.05, 8000.0 }, std::tuple{ End::OpenFlanged, 0.1, 0.02, 20000.0 } }) {
		const pipes::Pipe pipe(L, a, end, air);
		const auto m = pipes::input_modal_model(pipe, 2.0 * PI * fmax);
		CHECK(m.count() > 0);
		for (std::size_t n = 0; n < m.count(); ++n) {
			CHECK(m.decay_rate(n) > 0.0);
			CHECK(std::isfinite(m.modal_mass(n)) && m.modal_mass(n) > 0.0);
		}
		CHECK_NEAR(std::abs(model_impedance(m, m.omega(0))), std::abs(pipe.input_impedance(m.omega(0))), 1e-9);
	}
	CHECK(std::isinf(pipes::Pipe(0.5, 0.01, End::Closed, air).end_impedance(1000.0).real()));
}

TEST(acoustics_pipe_open_end_low_and_high_frequency) {
	for (auto [end, beta, eta] : { std::tuple{ pipes::End::OpenUnflanged, 0.5, 0.6133 }, std::tuple{ pipes::End::OpenFlanged, 1.0, 0.8216 } }) {
		const pipes::Pipe pipe(0.5, 0.01, end, air);
		const double Z0 = pipe.characteristic_impedance();
		const double w = 2.0 * PI * 50.0, ka = w / air.get_c() * 0.01;
		const Complex z = pipe.end_impedance(w) / Z0;
		CHECK_NEAR(z.real(), 0.5 * beta * ka * ka, 1e-3);
		CHECK_NEAR(z.imag(), eta * ka, 1e-4);
		for (double kat : { 3.0, 5.0, 8.0 }) {
			const Complex zh = pipe.end_impedance(kat * air.get_c() / 0.01) / Z0;
			CHECK(zh.real() > 0.5 && zh.real() < 1.5);
			CHECK(std::abs(zh.imag()) < 1.0);
		}
	}
}

TEST(acoustics_pipe_matches_benchmark_tubes) {
	const double rho = 1.1844898, mu = 1.83183e-5, c = 346.28592;
	const Air bench(rho, mu / rho, c, 1.402, mu * 1004.16 / 2.6133369e-2);
	auto cents = [](double f, double ref) { return 1200.0 * std::log2(f / ref); };
	const pipes::Pipe closed(0.180, 0.01392 / 2.0, pipes::End::Closed, bench);
	const auto mc = pipes::input_modal_model(closed, 2.0 * PI * 2500.0);
	CHECK(std::abs(cents(mc.omega(0) / (2.0 * PI), 954.6)) < 1.0);
	CHECK(std::abs(cents(mc.omega(1) / (2.0 * PI), 1913.5)) < 1.0);
	CHECK_ABS(20.0 * std::log10(std::abs(closed.input_impedance(mc.omega(0))) / closed.characteristic_impedance()), 32.4, 0.2);
	const pipes::Pipe open(0.180, 0.007, pipes::End::OpenUnflanged, bench);
	const auto mo = pipes::input_modal_model(open, 2.0 * PI * 1000.0);
	CHECK(std::abs(cents(mo.omega(0) / (2.0 * PI), 464.839)) < 1.0);
}

// Overlapping peaks (row 57): the modes above omega_max return as a residual inertance, every peak is
// matched by the whole sum, and the Reed (or any exciter that feels the residual rate) hears the tail.
namespace {
struct DrivenFlow : Exciter {  // prescribed sinusoidal flow; records the pressure the way the Reed sees it
	double w, U0;
	std::vector<double> p;
	DrivenFlow(Site s, double w_, double U) : Exciter(s), w(w_), U0(U) {}
	double force(double t, double dt, double, double free_v, double, double gain_v) override {
		const double U = U0 * std::sin(w * (t + dt));
		p.push_back(free_v + gain_v * U);
		return U;
	}
	bool feels_residual_rate() const override { return true; }
};
}

TEST(acoustics_pipe_overlap_is_corrected) {
	const pipes::Pipe pipe(0.57, 0.0075, pipes::End::OpenUnflanged, air);  // the clarinet bore
	const double wmax = 2.0 * PI * 8000.0;
	const auto m = pipes::input_modal_model(pipe, wmax);
	double kept = 0.0;
	for (std::size_t n = 0; n < m.count(); ++n) kept += 1.0 / (m.modal_mass(n) * m.omega(n) * m.omega(n));
	const double tail = m.static_compliance({}, {}) - kept;
	CHECK(tail > 0.0);  // an inertance: passive
	// frequency domain, over the band: was 3.6 dB rms with isolated peaks and no tail
	double e2 = 0.0;
	int N = 0;
	for (double w = 0.02 * wmax; w <= wmax; w += wmax / 2000.0) {
		const double d = 20.0 * std::log10(std::abs(model_impedance(m, w)) / std::abs(pipe.input_impedance(w)));
		e2 += d * d;
		++N;
	}
	CHECK(std::sqrt(e2 / N) < 1.5);
	// time domain at 48 kHz: the steady pressure under a sinusoidal flow, at the trough between peaks 3
	// and 4 (+53% without the residual inertance) and at peaks 1 and 20, against the exact |Z_in|.
	// (Troughs high in the band stay too high at this rate: +29% at 3 kHz, a time-step effect that
	// shrinks with a higher sample rate.)
	for (double w : { 0.5 * (m.omega(2) + m.omega(3)), m.omega(0), m.omega(19) }) {
		const double fs = 48000.0;
		Instrument ins(fs);
		const auto part = ins.add_part(m);
		auto& ex = ins.add<DrivenFlow>(ins.at(part, {}), w, 1e-6);
		const std::size_t n = std::size_t(0.4 * fs), k0 = n - std::size_t(0.1 * fs);
		for (std::size_t k = 0; k < n; ++k) ins.step();
		double a = 0.0, b = 0.0;
		for (std::size_t k = k0; k < n; ++k) {
			const double t = double(k + 1) / fs;
			a += ex.p[k] * std::sin(w * t);
			b += ex.p[k] * std::cos(w * t);
		}
		const double amp = 2.0 * std::hypot(a, b) / double(n - k0) / 1e-6;
		CHECK_NEAR(amp, std::abs(pipe.input_impedance(w)), 0.06);
	}
}

TEST(acoustics_bend_round) {
	CHECK_NEAR(acoustics::bend_round(0.2, 1e-3, air), 1.0, 1e-9);
	CHECK_NEAR(acoustics::bend_round(0.2, air.get_c() / 0.2, air), 0.5, 1e-12);  // k a = 1
	CHECK(acoustics::bend_round(0.2, 1e6, air) < 1e-4);
}

// Each microphone gets the nearest place's sound, scaled
TEST(acoustics_stored_field) {
	const acoustics::StoredField f({ { -1, 0, 1 }, { 1, 0, 1 } }, { { { { 1, 2 } }, { { 3, 4 } } } }, {}, 2.0);
	acoustics::Complex p;
	std::array<acoustics::Complex, 3> g;
	f.field(0, 100.0, { 0.9, 0.1, 1.0 }, p, g);
	CHECK(p == acoustics::Complex(6, 8) && g[0] == acoustics::Complex(0, 0));
	f.field(0, 100.0, { -1.2, 0.0, 1.0 }, p, g);
	CHECK(p == acoustics::Complex(2, 4));
	CHECK_THROWS(acoustics::StoredField({ { 0, 0, 1 } }, { {} }));
}
