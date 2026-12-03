// Native design program: writes tables.cpp (see tables.hpp). Run from apps/daw/engine:
//     ../../../build/daw_generate_tables > tables.cpp
// Takes about a minute (timpani tensions: air-loaded root searches; guitar top: finite elements).

#include "audphys/audphys.hpp"
#include "tables.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <memory>
#include <numbers>
#include <vector>

using namespace audphys;

namespace {
const double PI = std::numbers::pi;
double note_hz(int n) { return 440.0 * std::pow(2.0, (n - 69) / 12.0); }

// ---- Marimba -------------------------------------------------------------------------------------
const double MAR_RHO = 1050.0, MAR_E = 2.0e10, MAR_G = 1.5e9;

ModalModel marimba_modes(double L, double depth, double width, double thick) {
	fem::Beam b;
	b.length = L; b.E = MAR_E; b.G = MAR_G; b.density = MAR_RHO;
	b.section = [=](double x) {
		const double u = (x - 0.5 * L) / (0.25 * L);
		return fem::Section::rectangle(width, std::abs(u) < 1.0 ? thick - depth * (1.0 - u * u) : thick);
	};
	return fem::modal_model(b, 2 * PI * 12000.0, 0.0);  // covers f2 = 4 f1 up to C7
}

void marimba(std::FILE* o) {
	std::fprintf(o, "const MarimbaBar marimba[] = {\n");
	int count = 0;
	for (int n = 45; n <= 96; ++n) {  // A2 .. C7
		const double f = note_hz(n);
		const double width = n < 60 ? 0.065 : (n < 76 ? 0.055 : 0.045);
		const double thick = n < 60 ? 0.024 : (n < 76 ? 0.021 : 0.019);
		auto f1 = [&](double L, double d) { const auto m = marimba_modes(L, d, width, thick); return m.count() ? m.omega(0) / (2 * PI) : 1e5; };
		auto ratio = [&](double L, double d) { const auto m = marimba_modes(L, d, width, thick); return m.count() > 1 ? m.omega(1) / m.omega(0) : 1e5; };
		double depth = 0.0, L = 0.3;
		bool arch = true;
		const double dmax = 0.75 * thick;
		depth = 0.5 * thick;  // start from a typical arch, so the search stays on the carved-bar branch
		for (int round = 0; round < 8; ++round) {
			L = brent([&](double l) { return f1(l, depth) - f; }, 0.05, 1.6, 1e-9, std::size_t(200));
			arch = ratio(L, dmax) >= 4.0;  // short, stiff bars: even the deepest arch cannot reach 4
			depth = arch ? brent([&](double d) { return ratio(L, d) - 4.0; }, 0.0, dmax, 1e-9, std::size_t(200)) : dmax;
		}
		L = brent([&](double l) { return f1(l, depth) - f; }, 0.05, 1.6, 1e-10, std::size_t(200));
		std::fprintf(o, "\t{ %d, %.17g, %.17g, %.17g, %.17g },\n", n, L, depth, width, thick);
		++count;
		std::fprintf(stderr, "marimba %d: L %.1f mm depth %.2f mm %s\n", n, 1e3 * L, 1e3 * depth, arch ? "" : "(no arch)");
	}
	std::fprintf(o, "};\nconst int marimba_count = %d;\n\n", count);
}

// ---- Timpani -------------------------------------------------------------------------------------
void timpani(std::FILE* o) {
	const Air air;
	std::vector<membranes::AirLoadedMode> all;
	std::vector<double> mode_radius;
	std::fprintf(o, "const TimpaniNote timpani[] = {\n");
	int count = 0;
	for (int n = 38; n <= 57; ++n) {  // D2 .. A3, two drums
		const double a = n <= 47 ? 0.40 : 0.32, sigma = 0.262, V = 1.2 * PI * a * a * a;
		const double target = 2 * PI * note_hz(n);
		auto w11 = [&](double T) {
			const auto ml = membranes::air_loaded_modes(membranes::CircularMembrane(a, T, sigma), air, 1.6 * target, 1e-3, V, 2);
			for (const auto& md : ml) if (md.m == 1 && md.n == 1) return md.omega;
			return 1e9;
		};
		const double T = brent([&](double t) { return w11(t) - target; }, 300.0, 40000.0, 1e-6, std::size_t(200));
		const auto ml = membranes::air_loaded_modes(membranes::CircularMembrane(a, T, sigma), air, std::min(2 * PI * 1600.0, 14.0 * target), 1e-3, V, 2);
		std::fprintf(o, "\t{ %d, %.17g, %.17g, %zu, %zu },\n", n, a, T, all.size(), ml.size());
		all.insert(all.end(), ml.begin(), ml.end());
		mode_radius.insert(mode_radius.end(), ml.size(), a);
		++count;
		std::fprintf(stderr, "timpani %d: radius %.2f tension %.0f N/m, %zu modes\n", n, a, T, ml.size());
	}
	std::fprintf(o, "};\nconst int timpani_count = %d;\n\nconst TimpaniMode timpani_modes[] = {\n", count);
	// sound pressure of each mode (its cos partner) at the two microphones; the sin partner is silent
	// there (both microphones lie on its nodal line y = 0)
	for (std::size_t i = 0; i < all.size(); ++i) {
		const auto& md = all[i];
		const double a = mode_radius[i];
		const ModalModel one = membranes::modal_model(std::vector<membranes::AirLoadedMode>{ md }, a);
		acoustics::BaffledCircle rad(one, a, Point{ 0, 0, 0 }, air);
		double f[2][2];
		for (int c = 0; c < 2; ++c) {
			std::complex<double> p;
			std::array<std::complex<double>, 3> g;
			rad.field(0, md.omega, { c ? 0.4 : -0.4, 0.0, 1.2 }, p, g);
			f[c][0] = p.real(); f[c][1] = p.imag();
		}
		std::fprintf(o, "\t{ %zu, %.17g, %.17g, %.17g, %.17g, { { %.17g, %.17g }, { %.17g, %.17g } } },\n", md.m, md.j, md.omega, md.decay_rate,
		             md.modal_mass, f[0][0], f[0][1], f[1][0], f[1][1]);
	}
	std::fprintf(o, "};\n\n");
}

// ---- Guitar body ---------------------------------------------------------------------------------
double half_width(double y) {
	auto bout = [](double y, double c, double r) { const double d = (y - c) / r; return std::abs(d) < 1 ? r * std::sqrt(1 - d * d) : 0.0; };
	const double lower = bout(y, 0.185, 0.185), upper = bout(y, 0.35, 0.14), waist = (y > 0.22 && y < 0.34) ? 0.12 : 0.0;
	const double k = 60.0;
	return std::log(std::exp(k * lower) + std::exp(k * upper) + std::exp(k * waist)) / k;
}
double brace(double x, double y) {
	auto ridge = [](double dist, double width, double height) { return dist < 0.5 * width ? height : 0.0; };
	double add = 0.0;
	add = std::max(add, ridge(std::abs(y - 0.28), 0.006, 0.012));
	add = std::max(add, ridge(std::abs(y - 0.385), 0.006, 0.012));
	if (y < 0.27 && y > 0.04)
		for (int k = -3; k <= 3; ++k) {
			const double ang = k * 0.12, dx = x - (y - 0.27) * std::tan(ang);
			add = std::max(add, ridge(std::abs(dx) * std::cos(ang), 0.005, 0.004));
		}
	// bridge plate: the bridge itself is 6 mm of rosewood over 0.18 x 0.025 m (mass and stiffness)
	if (std::abs(x) < 0.09 && std::abs(y - 0.115) < 0.0125) add = std::max(add, 0.006);
	return add;
}

void guitar(std::FILE* o) {
	std::vector<Point> outline;
	const int n = 120;
	for (int i = 0; i <= n; ++i) { const double y = 0.49 * i / n; outline.push_back({ std::max(half_width(y), 0.02), y, 0 }); }
	for (int i = n; i >= 0; --i) { const double y = 0.49 * i / n; outline.push_back({ -std::max(half_width(y), 0.02), y, 0 }); }
	const fem::Region top{ fem::Loop::polygon(outline), { fem::Loop::circle(0.043, { 0.0, 0.33, 0.0 }) } };
	const double sy = 0.115;
	const double sx[daw::tables::GUITAR_SADDLES] = { -0.03, -0.018, -0.006, 0.006, 0.018, 0.03 };  // low E .. high E
	std::vector<Point> extra;
	for (double x : sx) extra.push_back({ x, sy, 0 });
	const fem::Mesh mesh = fem::triangulate(top, 0.006, extra);
	// Bridge and saddle density: rosewood ~ 850 kg/m^3 over the bridge area, folded into the plate as
	// extra thickness of spruce-equivalent mass is not exact; the ridge above adds both mass and stiffness.
	const auto spruce = fem::PlateMaterial::orthotropic(12e9, 0.9e9, 0.37, 0.72e9, 420.0, PI / 2);
	fem::Plate plate{ mesh, spruce, [](const Point& p) { return 0.0025 + brace(p.x, p.y); }, { fem::Edge::Clamped, fem::Edge::Free }, {}, {} };
	const ModalModel model = fem::modal_model(plate, 2 * PI * 3500.0, 0.015);
	fem::BaffledMesh rad(model, mesh, Point{ 0, 0, 0 }, Air());
	const double mic[2][3] = { { -0.15, 0.2, 0.5 }, { 0.15, 0.2, 0.5 } };
	std::fprintf(o, "const BodyMode guitar_body[] = {\n");
	for (std::size_t k = 0; k < model.count(); ++k) {
		std::fprintf(o, "\t{ %.17g, %.17g, %.17g, {", model.omega(k), model.decay_rate(k), model.modal_mass(k));
		for (double x : sx) std::fprintf(o, " %.17g,", model.shape(k, { x, sy, 0 }));
		std::fprintf(o, " }, {");
		for (int m = 0; m < 2; ++m) {
			std::complex<double> p;
			std::array<std::complex<double>, 3> g;
			rad.field(k, model.omega(k), { mic[m][0], mic[m][1], mic[m][2] }, p, g);
			std::fprintf(o, " { %.17g, %.17g, %.17g, %.17g, %.17g, %.17g, %.17g, %.17g },", p.real(), p.imag(), g[0].real(), g[0].imag(),
			             g[1].real(), g[1].imag(), g[2].real(), g[2].imag());
		}
		std::fprintf(o, " } },\n");
	}
	std::fprintf(o, "};\nconst int guitar_body_count = %zu;\n", model.count());
	std::fprintf(o, "const double guitar_saddle_x[GUITAR_SADDLES] = {");
	for (double x : sx) std::fprintf(o, " %.17g,", x);
	std::fprintf(o, " };\nconst double guitar_saddle_y = %.17g;\nconst double guitar_compliance[GUITAR_SADDLES * GUITAR_SADDLES] = {", sy);
	for (double x : sx)
		for (double xi : sx) std::fprintf(o, " %.17g,", model.static_compliance({ x, sy, 0 }, { xi, sy, 0 }));
	const Point c = rad.reference();
	std::fprintf(o, " };\nconst double guitar_mic[2][3] = { { %g, %g, %g }, { %g, %g, %g } };\n", mic[0][0], mic[0][1], mic[0][2], mic[1][0],
	             mic[1][1], mic[1][2]);
	std::fprintf(o, "const double guitar_centre[3] = { %.17g, %.17g, %.17g };\n\n", c.x, c.y, c.z);
	std::fprintf(stderr, "guitar top: %zu nodes, %zu modes below 3.5 kHz, lowest %.0f %.0f %.0f Hz\n", mesh.nodes.size(), model.count(),
	             model.omega(0) / (2 * PI), model.omega(1) / (2 * PI), model.omega(2) / (2 * PI));
}
}

int main() {
	std::FILE* o = stdout;
	std::fprintf(o, "// Generated by generate_tables.cpp: do not edit.\n#include \"tables.hpp\"\n\nnamespace daw::tables {\n\n");
	marimba(o);
	timpani(o);
	guitar(o);
	std::fprintf(o, "} // namespace daw::tables\n");
}
