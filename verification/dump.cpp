// Prints library values as plain text so verification/verify_scipy.py can compare them with scipy.
//
//   dump bessel                     v x J Y   on a grid of orders and arguments
//   dump zeros                      m n j_mn  for the full 31 x 30 table
//   dump osc                        regime t x v a   for six oscillator set-ups
//   dump bar L A I E nu rho kp left right omega_max     one angular frequency per line
//                                   (left/right: F C H S = free clamped hinged sliding)
//   dump string                     k y   a plucked string part's output, plus mode parameters
//   dump special                    I K grid (scaled) and Struve H_n grid
//   dump fft N                      FFT and rFFT of the test signal x_n = sin(0.37 n^2) + i cos(1.3 n)
//   dump eig N                      eigenvalues of the test matrices A, and of (A, M)
//   dump plate BC nu m lmax         roots lambda of a circular plate's frequency equation (BC: C S F)
//   dump plateshape BC nu m n       lambda, modal mass (rho h = 1, a = 1), then r W(r) on a grid
//   dump stiff fmax                 stiff string (Chaigne-Askenfelt C4) mode frequencies
//   dump barstatic L A I E nu kp left right x xi   static compliance of a bar
//   dump radmem m n a f             radiation impedance of circular-membrane mode (m, n), radius a, at f [Hz]
//   dump pipe L a end               f Re Im of Z_in on a grid, end: C U F (closed, unflanged, flanged)
//   dump pipemodes L a end fmax     f decay modal_mass of each fitted mode
//   dump femplate CASE              FEM plate frequencies on meshes h and h/2 (CASE: free_square, taper_ortho)
//   dump femannulus h               FEM membrane frequencies, annulus a = 1, b = 0.4, c = 1
//   dump fembeam N                  FEM beam with a smooth undercut (N elements; 0 = automatic)

#include "audphys/audphys.hpp"

#include <cmath>
#include <complex>
#include <vector>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numbers>
#include <stdexcept>

using namespace audphys;

static int dump_bessel() {
	const double orders[] = { -2.5, -1.0, -0.5, 0.0, 0.3, 1.0, 2.0, 4.5, 10.0, 20.0, 30.0 };
	for (double v : orders)
		for (int i = 0; i <= 90; ++i) {
			const double x = std::pow(10.0, -2.0 + 5.5 * i / 90.0);  // 0.01 .. ~3000
			std::printf("%.17g %.17g %.17g %.17g\n", v, x, membranes::bessel(v, x), membranes::neumann(v, x));
		}
	return 0;
}

static int dump_zeros() {
	const auto& t = membranes::CircularMembrane::zero_table();
	for (std::size_t m = 0; m <= t.max_m(); ++m)
		for (std::size_t n = 1; n <= t.max_n(); ++n)
			std::printf("%zu %zu %.17g\n", m, n, t.zero(m, n));
	return 0;
}

static int dump_osc() {
	using namespace oscillators;
	struct Case { const char* name; double R; double x0, v0; Drive d; };
	const Case cases[] = {
		{ "undamped", 0.0, 0.01, 0.3, {} },
		{ "underdamped", 2.0, 0.01, 0.3, {} },
		{ "critical", 20.0, 0.01, 0.3, {} },
		{ "overdamped", 60.0, 0.01, 0.3, {} },
		{ "driven", 2.0, 0.01, 0.3, { 3.0, 13.0 } },
		{ "resonance", 0.0, 0.0, 0.1, { 3.0, 20.0 } },
	};
	for (const auto& c : cases) {
		const WaveMotion wm(Oscillator(0.5, 200.0, c.R), c.x0, c.v0, c.d);
		for (int i = 0; i <= 200; ++i) {
			const double t = 3.0 * i / 200.0;
			std::printf("%s %.17g %.17g %.17g %.17g\n", c.name, t, wm.displacement(t), wm.velocity(t), wm.acceleration(t));
		}
	}
	return 0;
}

static bars::BoundaryConditions bc(char c) {
	switch (c) {
	case 'F': return bars::BoundaryConditions::Free;
	case 'C': return bars::BoundaryConditions::Clamped;
	case 'H': return bars::BoundaryConditions::Hinged;
	case 'S': return bars::BoundaryConditions::Sliding;
	}
	throw std::invalid_argument("boundary condition must be F, C, H or S");
}

static int dump_bar(char** a) {
	const bars::Bar b = bars::Bar::isotropic(std::atof(a[0]), std::atof(a[1]), std::atof(a[2]), std::atof(a[3]),
	                                         std::atof(a[4]), std::atof(a[5]), std::atof(a[6]));
	const bars::BarModes m(b, bc(a[7][0]), bc(a[8][0]), std::atof(a[9]));
	for (std::size_t n = 0; n < m.count(); ++n) std::printf("%.17g\n", m.omega(n));
	return 0;
}

static int dump_special() {
	for (double v : { -1.3, 0.0, 0.5, 1.0, 2.5, 7.0, 25.0 })
		for (int i = 0; i <= 60; ++i) {
			const double x = std::pow(10.0, -2.0 + 5.0 * i / 60.0);  // 0.01 .. 1000
			std::printf("IK %.17g %.17g %.17g %.17g\n", v, x, special::bessel_i_scaled(v, x),
			            v >= 0 ? special::bessel_k_scaled(v, x) : special::bessel_k_scaled(-v, x));
		}
	for (int n : { 0, 1, 2, 4 })
		for (int i = 0; i <= 80; ++i) {
			const double x = std::pow(10.0, -2.0 + 5.0 * i / 80.0);
			std::printf("H %d %.17g %.17g\n", n, x, special::struve_h(n, x));
		}
	return 0;
}

static int dump_fft(std::size_t n) {
	std::vector<std::complex<double>> x(n);
	std::vector<double> xr(n);
	for (std::size_t k = 0; k < n; ++k) {
		// 0.37 * (k^2), the same order of operations as numpy: at k ~ 6e4 the argument is ~1e9, where a
		// different rounding order alone changes sin() by ~1e-7
		x[k] = { std::sin(0.37 * (double(k) * double(k))), std::cos(1.3 * double(k)) };
		xr[k] = x[k].real();
	}
	const auto X = fourier::fft(x);
	const auto R = fourier::rfft(xr);
	for (const auto& v : X) std::printf("C %.17g %.17g\n", v.real(), v.imag());
	for (const auto& v : R) std::printf("R %.17g %.17g\n", v.real(), v.imag());
	return 0;
}

// A_ij = sin(i + 2j) + sin(j + 2i) + n delta_ij (symmetric), M_ij = 1 / (1 + |i - j|) + delta_ij (s.p.d.)
static int dump_eig(std::size_t n) {
	linalg::Matrix A(n, n), M(n, n);
	for (std::size_t i = 0; i < n; ++i)
		for (std::size_t j = 0; j < n; ++j) {
			A(i, j) = std::sin(double(i + 2 * j)) + std::sin(double(j + 2 * i)) + (i == j ? double(n) : 0.0);
			M(i, j) = 1.0 / (1.0 + std::abs(double(i) - double(j))) + (i == j ? 1.0 : 0.0);
		}
	linalg::Vector lam;
	linalg::Matrix V;
	linalg::eigen_symmetric(A, lam, V);
	for (double l : lam) std::printf("S %.17g\n", l);
	linalg::eigen_generalized(A, M, lam, V);
	for (double l : lam) std::printf("G %.17g\n", l);
	return 0;
}

static plates::BoundaryCondition plate_bc(char c) {
	switch (c) {
	case 'C': return plates::BoundaryCondition::Clamped;
	case 'S': return plates::BoundaryCondition::SimplySupported;
	case 'F': return plates::BoundaryCondition::Free;
	}
	throw std::invalid_argument("plate BC must be C, S or F");
}

static int dump_plate(char** a) {
	const plates::CircularPlate p(plates::Plate(1.0, std::atof(a[1]), 1.0, 1.0), 1.0, plate_bc(a[0][0]));
	for (double l : p.lambdas(std::size_t(std::atol(a[2])), std::atof(a[3]))) std::printf("%.17g\n", l);
	return 0;
}

// Plate with rho h = 1 and a = 1, so the modal mass is just the integral of W^2 over the disc
static int dump_plateshape(char** a) {
	// rho = 1, h = 1 gives rho h = 1; E is irrelevant to shapes and masses
	const plates::CircularPlate p(plates::Plate(1.0, std::atof(a[1]), 1.0, 1.0), 1.0, plate_bc(a[0][0]));
	const std::size_t m = std::size_t(std::atol(a[2])), n = std::size_t(std::atol(a[3]));
	const double l = p.lambda(m, n);
	const auto model = plates::modal_model(p, p.frequency(m, n) * (1 + 1e-9), 0.0);
	std::size_t k = 0;  // the cos partner of (m, n): last mode of order m found below that frequency
	for (std::size_t i = 0; i < model.count(); ++i)
		if (std::abs(model.omega(i) / p.frequency(m, n) - 1.0) < 1e-12) { k = i; break; }
	std::printf("lambda %.17g mass %.17g\n", l, model.modal_mass(k));
	for (int i = 0; i <= 40; ++i) {
		const double r = i / 40.0;
		std::printf("W %.17g %.17g %.17g\n", r, p.radial_shape(m, l, r), model.shape(k, { r, 0.0 }));
	}
	return 0;
}

static int dump_stiff(double fmax) {
	const strings::String c4(0.62, 3.93e-3 / 0.62, 670.0, 5e-4, { 2.02e11, 2.02e7 });
	const auto m = strings::stiff_modal_model(c4, 5e-4, strings::Air(), 2.0 * std::numbers::pi * fmax);
	for (std::size_t i = 0; i < m.count(); ++i) std::printf("%.17g\n", m.omega(i));
	return 0;
}

static int dump_barstatic(char** a) {
	const bars::Bar b = bars::Bar::isotropic(std::atof(a[0]), std::atof(a[1]), std::atof(a[2]), std::atof(a[3]),
	                                         std::atof(a[4]), 7850.0, std::atof(a[5]));
	std::printf("%.17g\n", bars::static_compliance(b, bc(a[6][0]), bc(a[7][0]), std::atof(a[8]), std::atof(a[9])));
	return 0;
}

static int dump_string() {
	// A string part in an Instrument, plucked; the output is compared with the exact modal solution
	const strings::String s(0.65, 7800.0 * std::numbers::pi * 1.5e-4 * 1.5e-4, 70.0, 1.5e-4, { 2e11, 4e7 });
	const double fs = 48000.0;
	Instrument inst(fs);
	const auto p = inst.add_part(strings::modal_model(s, strings::Air(), 2.0 * std::numbers::pi * 3000.0));
	inst.add_pickup(inst.at(p, { 0.1 }));
	inst.pluck(inst.at(p, { 0.2 }), 1e-3);
	const ModalModel& m = inst.part(p).model();
	std::printf("params L=0.65 x0=0.2 h=1e-3 xl=0.1 dt=%.17g modes=%zu\n", 1.0 / fs, m.count());
	for (std::size_t i = 0; i < m.count(); ++i)
		std::printf("mode %zu %.17g %.17g %.17g\n", i + 1, m.omega(i), m.decay_rate(i), m.modal_mass(i));
	for (int k = 0; k < 4800; ++k) { inst.step(); std::printf("y %d %.17g\n", k + 1, inst.output()); }
	return 0;
}

static int dump_radmem(char** a) {
	const std::size_t m = std::size_t(std::atol(a[0])), n = std::size_t(std::atol(a[1]));
	membranes::CircularMembrane head(std::atof(a[2]), 1000.0, 0.2);
	const auto Z = membranes::radiation_impedance(head, m, n, 2.0 * std::numbers::pi * std::atof(a[3]), Air());
	std::printf("%.17g %.17g\n", Z.real(), Z.imag());
	return 0;
}

static pipes::End end_of(char c) {
	return c == 'C' ? pipes::End::Closed : c == 'F' ? pipes::End::OpenFlanged : pipes::End::OpenUnflanged;
}

static int dump_pipe(char** a) {
	pipes::Pipe p(std::atof(a[0]), std::atof(a[1]), end_of(a[2][0]));
	for (int i = 1; i <= 400; ++i) {
		const double f = 5.0 * i;
		const auto Z = p.input_impedance(2.0 * std::numbers::pi * f);
		const auto U = p.end_flow_ratio(2.0 * std::numbers::pi * f);
		std::printf("%.17g %.17g %.17g %.17g %.17g\n", f, Z.real(), Z.imag(), U.real(), U.imag());
	}
	return 0;
}

static int dump_pipemodes(char** a) {
	pipes::Pipe p(std::atof(a[0]), std::atof(a[1]), end_of(a[2][0]));
	const auto mm = pipes::input_modal_model(p, 2.0 * std::numbers::pi * std::atof(a[3]));
	for (std::size_t n = 0; n < mm.count(); ++n)
		std::printf("%.17g %.17g %.17g\n", mm.omega(n), mm.decay_rate(n), mm.modal_mass(n));
	return 0;
}

static int dump_femplate(const char* which) {
	using namespace audphys::fem;
	const bool free_sq = !std::strcmp(which, "free_square");
	// free square: side 1, D = 1, rho h = 1 (E = 12 (1 - nu^2), h = 1, rho = 1), nu = 0.3
	// taper_ortho: spruce 0.5 x 0.3 m, grain at 30 degrees, thickness 3 mm tapering to 2 mm along x,
	//              simply supported
	const double a = free_sq ? 1.0 : 0.5, b = free_sq ? 1.0 : 0.3;
	PlateMaterial mat = free_sq ? PlateMaterial::isotropic(12 * (1 - 0.09), 0.3, 1.0)
	                            : PlateMaterial::orthotropic(12e9, 0.9e9, 0.37, 0.72e9, 420.0, std::numbers::pi / 6);
	Field h = free_sq ? constant(1.0) : Field([](const Point& p) { return 0.003 - 0.002 * p.x; });
	const double wmax = free_sq ? 75.0 : 2 * std::numbers::pi * 900.0;
	const double sp = free_sq ? 0.02 : 0.006;
	for (double s : { sp, sp / 2 }) {
		Plate p{ triangulate({ Loop::rectangle(a, b), {} }, s), mat, h, { free_sq ? Edge::Free : Edge::Fixed }, {}, {} };
		const auto m = modal_model(p, wmax);
		for (std::size_t k = 0; k < m.count(); ++k) std::printf("%.17g ", m.omega(k));
		std::printf("\n");
	}
	return 0;
}

static int dump_femannulus(double h) {
	using namespace audphys::fem;
	Membrane m{ triangulate({ Loop::circle(1.0), { Loop::circle(0.4) } }, h), 1.0, constant(1.0), { Edge::Fixed }, {}, {} };
	const auto mm = modal_model(m, 12.0);
	for (std::size_t k = 0; k < mm.count(); ++k) std::printf("%.17g\n", mm.omega(k));
	return 0;
}

static int dump_fembeam(std::size_t N) {
	using namespace audphys::fem;
	// rosewood-like bar 0.4 m x 50 mm x 20 mm with a smooth undercut to 8 mm in the middle; free ends
	const double L = 0.4;
	Beam bm{ L, 2.0e10, 1.5e9, 1000.0, [L](double x) {
		const double t = 0.020 - 0.012 * 0.5 * (1.0 - std::cos(2.0 * std::numbers::pi * x / L));
		return Section::rectangle(0.05, t); }, bars::BoundaryConditions::Free, bars::BoundaryConditions::Free, {}, {}, N };
	const auto mm = modal_model(bm, 2 * std::numbers::pi * 12000.0);
	for (std::size_t k = 0; k < mm.count(); ++k) std::printf("%.17g\n", mm.omega(k));
	return 0;
}

int main(int argc, char** argv) {
	if (argc < 2) { std::fprintf(stderr, "usage: dump bessel|zeros|osc|bar ...|string\n"); return 1; }
	const char* what = argv[1];
	if (!std::strcmp(what, "bessel")) return dump_bessel();
	if (!std::strcmp(what, "zeros")) return dump_zeros();
	if (!std::strcmp(what, "osc")) return dump_osc();
	if (!std::strcmp(what, "bar") && argc == 12) return dump_bar(argv + 2);
	if (!std::strcmp(what, "string")) return dump_string();
	if (!std::strcmp(what, "special")) return dump_special();
	if (!std::strcmp(what, "plate") && argc == 6) return dump_plate(argv + 2);
	if (!std::strcmp(what, "plateshape") && argc == 6) return dump_plateshape(argv + 2);
	if (!std::strcmp(what, "stiff") && argc == 3) return dump_stiff(std::atof(argv[2]));
	if (!std::strcmp(what, "barstatic") && argc == 12) return dump_barstatic(argv + 2);
	if (!std::strcmp(what, "radmem") && argc == 6) return dump_radmem(argv + 2);
	if (!std::strcmp(what, "pipe") && argc == 5) return dump_pipe(argv + 2);
	if (!std::strcmp(what, "pipemodes") && argc == 6) return dump_pipemodes(argv + 2);
	if (!std::strcmp(what, "femplate") && argc == 3) return dump_femplate(argv[2]);
	if (!std::strcmp(what, "femannulus") && argc == 3) return dump_femannulus(std::atof(argv[2]));
	if (!std::strcmp(what, "fembeam") && argc == 3) return dump_fembeam(std::size_t(std::atol(argv[2])));
	if (!std::strcmp(what, "fft") && argc == 3) return dump_fft(std::size_t(std::atol(argv[2])));
	if (!std::strcmp(what, "eig") && argc == 3) return dump_eig(std::size_t(std::atol(argv[2])));
	std::fprintf(stderr, "bad arguments\n");
	return 1;
}
