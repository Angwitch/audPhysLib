// The tap tone of a guitar top: a braced spruce soundboard of guitar outline with a sound hole,
// modelled with finite elements (fem::Plate), tapped at the bridge and heard by a microphone.
//
// Outline: classical guitar body, 490 mm long, lower bout 370 mm, upper bout 280 mm, waist 240 mm
// (typical dimensions, not a specific maker's plan). Sound hole 86 mm across, centred 330 mm from the
// tail. Top: Sitka spruce 2.5 mm, grain along the body; E along / across the grain 12 / 0.9 GPa,
// G 0.72 GPa, Poisson 0.37, density 420 kg/m^3 (approximate published values). The edge is clamped:
// glued to the ribs. Braces are modelled as ridges of extra thickness (a simplification: real braces
// are separate glued strips): seven fan braces under the bridge, two transverse bars around the hole.
// No air cavity or back plate yet (see the backlog), so this is the top alone, as luthiers tap it before
// closing the box.
//
// Writes guitar_top_tap.wav and prints the lowest modes.

#include "audphys/audphys.hpp"
#include "common.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <numbers>

using namespace audphys;
using namespace audphys::fem;

namespace {
const double PI = std::numbers::pi;

// Half-width of the body at height y (y = 0 tail, y = 0.49 neck), as a smooth blend of two bouts
double half_width(double y) {
	auto bout = [](double y, double c, double r) { const double d = (y - c) / r; return std::abs(d) < 1 ? r * std::sqrt(1 - d * d) : 0.0; };
	const double lower = bout(y, 0.185, 0.185), upper = bout(y, 0.35, 0.14), waist = (y > 0.22 && y < 0.34) ? 0.12 : 0.0;
	const double k = 60.0;  // a soft maximum rounds the corners where the curves meet
	return std::log(std::exp(k * lower) + std::exp(k * upper) + std::exp(k * waist)) / k;
}

double brace(double x, double y) {
	// returns extra thickness [m] where a brace runs
	auto ridge = [](double dist, double width, double height) { return dist < 0.5 * width ? height : 0.0; };
	double add = 0.0;
	// transverse bars at y = 0.28 and y = 0.385 (each side of the hole), 12 mm high, 6 mm wide
	add = std::max(add, ridge(std::abs(y - 0.28), 0.006, 0.012));
	add = std::max(add, ridge(std::abs(y - 0.385), 0.006, 0.012));
	// fan: seven 4 mm high, 5 mm wide braces spreading from (0, 0.27) toward the tail
	if (y < 0.27 && y > 0.04)
		for (int k = -3; k <= 3; ++k) {
			const double ang = k * 0.12;  // rad from the centre line
			const double dx = x - (y - 0.27) * std::tan(ang);
			add = std::max(add, ridge(std::abs(dx) * std::cos(ang), 0.005, 0.004));
		}
	return add;
}
}

int main() {
	// outline as a polygon (right side up, left side down)
	std::vector<Point> outline;
	const int n = 120;
	for (int i = 0; i <= n; ++i) { const double y = 0.49 * i / n; outline.push_back({ std::max(half_width(y), 0.02), y, 0 }); }
	for (int i = n; i >= 0; --i) { const double y = 0.49 * i / n; outline.push_back({ -std::max(half_width(y), 0.02), y, 0 }); }
	// close off the flat ends (tail and neck block)
	Region top{ Loop::polygon(outline), { Loop::circle(0.043, { 0.0, 0.33, 0.0 }) } };
	const Point bridge{ 0.0, 0.12, 0.0 }, pickup{ 0.05, 0.15, 0.0 };
	const Mesh mesh = triangulate(top, 0.007, { bridge, pickup });
	std::printf("mesh: %zu nodes, %zu triangles, area %.4f m^2, smallest angle %.0f deg\n", mesh.nodes.size(), mesh.triangles.size(),
	            mesh.area(), mesh.min_angle() * 180 / PI);

	const auto spruce = PlateMaterial::orthotropic(12e9, 0.9e9, 0.37, 0.72e9, 420.0, PI / 2);  // grain along y
	Plate plate{ mesh, spruce, [](const Point& p) { return 0.0025 + brace(p.x, p.y); }, { Edge::Clamped, Edge::Free }, {}, {} };
	// the bridge: 30 g of rosewood glued on, as a point mass
	plate.masses = { { bridge, 0.030 } };
	const auto model = modal_model(plate, 2 * PI * 1500.0, 0.012);
	std::printf("%zu modes below 1.5 kHz; lowest [Hz]:", model.count());
	for (std::size_t k = 0; k < std::min<std::size_t>(8, model.count()); ++k) std::printf(" %.0f", model.omega(k) / (2 * PI));
	std::printf("\n");

	const double RATE = 48000.0;
	Instrument ins(RATE);
	const auto p = ins.add_part(model);
	ins.set_radiator(p, std::make_shared<BaffledMesh>(model, mesh, Point{ 0, 0, 0 }, Air()));
	acoustics::Microphone mic;
	mic.position = { 0.1, 0.2, 0.35 };
	ins.add_microphone(mic, 0);
	for (int tap = 0; tap < 3; ++tap) ins.add<Mallet>(ins.at(p, bridge), 0.6 * tap, 0.01, 0.8e-3);  // knuckle taps
	auto y = ins.render(std::size_t(2.0 * RATE));
	normalize(y);
	if (!write_mono_wav("guitar_top_tap.wav", int(RATE), 24, y[0])) return 1;
	std::printf("wrote guitar_top_tap.wav (three taps at the bridge)\n");
}
