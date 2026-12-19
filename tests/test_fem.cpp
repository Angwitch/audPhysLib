#include "check.hpp"
#include "audphys/audphys.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <numbers>
#include <stdexcept>
#include <thread>
#include <vector>

using namespace audphys;
using namespace audphys::fem;

namespace {
const double PI = std::numbers::pi;
const auto steel = PlateMaterial::isotropic(2e11, 0.3, 7850.0);
const plates::Plate steel_exact(7850.0, 0.3, 2e11, 0.002);
}

TEST(fem_mesh_quality) {
	const Region r{ Loop::circle(1.0), { Loop::circle(0.3, { 0.2, 0.1, 0 }) } };
	const Mesh m = triangulate(r, 0.05, { { 0.6, -0.3, 0 } });
	// area of the inscribed polygons: outer 164-gon minus the inner one, close to pi (1 - 0.09)
	CHECK_NEAR(m.area(), PI * (1 - 0.09), 1e-4);
	CHECK(m.min_angle() > 20.0 * PI / 180.0);
	CHECK_ABS(std::hypot(m.nodes[m.nearest_node({ 0.6, -0.3, 0 })].x - 0.6, m.nodes[m.nearest_node({ 0.6, -0.3, 0 })].y + 0.3), 0.0, 1e-15);
	std::size_t t;
	std::array<double, 3> b;
	CHECK(m.locate({ -0.5, 0.5, 0 }, t, b));
	CHECK(!m.locate({ 0.2, 0.1, 0 }, t, b));  // in the hole
	CHECK(!m.locate({ 1.2, 0.0, 0 }, t, b));
	int outer = 0, inner = 0;
	for (int l : m.edge_loop) (l == 0 ? outer : inner)++;
	CHECK(outer > 100 && inner > 30);
}

// Square membrane, side 1, c = 1: w = pi sqrt(m^2 + n^2)
TEST(fem_membrane_square_and_circle) {
	const Membrane sq{ triangulate({ Loop::rectangle(1, 1), {} }, 0.05), 1.0, constant(1.0), { Edge::Fixed }, {}, {} };
	const auto mm = modal_model(sq, 3.3 * PI);
	const double exact[] = { std::sqrt(2.0), std::sqrt(5.0), std::sqrt(5.0), std::sqrt(8.0), std::sqrt(10.0), std::sqrt(10.0) };
	CHECK(mm.count() == 6);
	for (std::size_t k = 0; k < 6; ++k) CHECK_NEAR(mm.omega(k) / PI, exact[k], 4e-5);  // error ~h^4
	// circle, radius 1: Bessel zeros (the outline is a polygon of side ~h: error ~h^2)
	const Membrane disc{ triangulate({ Loop::circle(1.0), {} }, 0.025), 1.0, constant(1.0), { Edge::Fixed }, {}, {} };
	const auto md = modal_model(disc, 4.0);
	CHECK_NEAR(md.omega(0), 2.404825557695773, 1e-4);
	CHECK_NEAR(md.omega(1), 3.831705970207512, 1e-4);
	CHECK_NEAR(md.omega(2), 3.831705970207512, 1e-4);
}

// The L-shaped membrane (three unit squares): lambda_1 = 9.6397238440219 (re-entrant corner: slow
// convergence), lambda_2 = 15.1972519265 (smooth mode). Values: Betcke & Trefethen, SIAM Review 2005.
TEST(fem_membrane_L_shape) {
	const Membrane L{ triangulate({ Loop::polygon({ { -1, -1, 0 }, { 1, -1, 0 }, { 1, 0, 0 }, { 0, 0, 0 }, { 0, 1, 0 }, { -1, 1, 0 } }), {} }, 0.05),
	                  1.0, constant(1.0), { Edge::Fixed }, {}, {} };
	const auto m = modal_model(L, 4.5);
	CHECK_NEAR(m.omega(0) * m.omega(0), 9.6397238440219, 6e-4);
	CHECK_NEAR(m.omega(1) * m.omega(1), 15.1972519265, 1e-5);
	CHECK_NEAR(m.omega(2) * m.omega(2), 2 * PI * PI, 1e-5);
}

namespace {
// Lowest n frequencies on two meshes, and the Richardson (h^2) extrapolation
void plate_series(const Region& r, Edge e, double h, double wmax, std::size_t n, std::vector<double>& coarse,
                  std::vector<double>& fine, std::vector<double>& extrap) {
	const Plate p1{ triangulate(r, h), steel, constant(0.002), { e }, {}, {} };
	const Plate p2{ triangulate(r, h / 2), steel, constant(0.002), { e }, {}, {} };
	const auto m1 = modal_model(p1, wmax), m2 = modal_model(p2, wmax);
	coarse.clear(); fine.clear(); extrap.clear();
	for (std::size_t k = 0; k < n; ++k) {
		coarse.push_back(m1.omega(k));
		fine.push_back(m2.omega(k));
		extrap.push_back((4.0 * m2.omega(k) - m1.omega(k)) / 3.0);
	}
}
}

TEST(fem_plate_simply_supported_rectangle) {
	plates::RectangularPlate ex(steel_exact, 0.4, 0.3);
	const double w[] = { ex.frequency(1, 1), ex.frequency(2, 1), ex.frequency(1, 2), ex.frequency(3, 1), ex.frequency(2, 2) };
	std::vector<double> c, f, x;
	plate_series({ Loop::rectangle(0.4, 0.3), {} }, Edge::Fixed, 0.015, 1.05 * w[4], 5, c, f, x);
	for (std::size_t k = 0; k < 5; ++k) {
		CHECK_NEAR(f[k], w[k], 6e-3);  // Morley: from below, error ~ h^2
		CHECK(f[k] < w[k] && c[k] < f[k]);
		CHECK_NEAR(x[k], w[k], 5e-4);
		const double order = std::log2((w[k] - c[k]) / (w[k] - f[k]));
		CHECK(order > 1.7 && order < 2.3);
	}
}

TEST(fem_plate_clamped_and_free_circle) {
	const double a = 0.15;
	plates::CircularPlate cl(steel_exact, a, plates::BoundaryCondition::Clamped), fr(steel_exact, a, plates::BoundaryCondition::Free);
	std::vector<double> c, f, x;
	plate_series({ Loop::circle(a), {} }, Edge::Clamped, a / 15, 1.05 * cl.frequency(1, 1), 3, c, f, x);
	CHECK_NEAR(f[0], cl.frequency(0, 1), 3e-3);
	CHECK_NEAR(x[0], cl.frequency(0, 1), 3e-4);
	CHECK_NEAR(x[1], cl.frequency(1, 1), 5e-4);
	CHECK_NEAR(x[2], cl.frequency(1, 1), 5e-4);
	plate_series({ Loop::circle(a), {} }, Edge::Free, a / 15, 1.05 * fr.frequency(0, 1), 3, c, f, x);
	// lowest free modes: the (2, 0) pair, then (0, 1)  (rigid-body modes dropped)
	CHECK_NEAR(x[0], fr.frequency(2, 1), 5e-4);
	CHECK_NEAR(x[1], fr.frequency(2, 1), 5e-4);
	CHECK_NEAR(x[2], fr.frequency(0, 1), 5e-4);
}

// Specially orthotropic simply supported rectangle (grain along x):
//     w_mn = pi^2 / sqrt(rho h) sqrt(D11 (m/a)^4 + 2 (D12 + 2 D66) (m n / a b)^2 + D22 (n/b)^4)
TEST(fem_plate_orthotropic) {
	const auto spruce = PlateMaterial::orthotropic(12e9, 0.9e9, 0.37, 0.72e9, 420.0);
	const double a = 0.5, b = 0.3, h = 0.003;
	const auto D = spruce.bending(h);
	auto exact = [&](int m, int n) {
		const double x = m / a, y = n / b;
		return PI * PI / std::sqrt(spruce.density * h) * std::sqrt(D[0] * x * x * x * x + 2 * (D[1] + 2 * D[8]) * x * x * y * y + D[4] * y * y * y * y);
	};
	std::vector<double> ex;
	for (int m = 1; m <= 5; ++m) for (int n = 1; n <= 5; ++n) ex.push_back(exact(m, n));
	std::sort(ex.begin(), ex.end());
	const Plate p{ triangulate({ Loop::rectangle(a, b), {} }, 0.0075), spruce, constant(h), { Edge::Fixed }, {}, {} };
	const auto mm = modal_model(p, 0.5 * (ex[4] + ex[5]));
	CHECK(mm.count() == 5);
	for (std::size_t k = 0; k < 5; ++k) CHECK_NEAR(mm.omega(k), ex[k], 6e-3);
	// grain turned by 90 degrees = the same plate turned: swap sides
	auto turned = spruce;
	turned.angle = PI / 2;
	const Plate q{ triangulate({ Loop::rectangle(b, a), {} }, 0.0075), turned, constant(h), { Edge::Fixed }, {}, {} };
	const auto mq = modal_model(q, 0.5 * (ex[4] + ex[5]));
	CHECK(mq.count() == 5);
	for (std::size_t k = 0; k < 5; ++k) CHECK_NEAR(mq.omega(k), ex[k], 6e-3);
}

TEST(fem_beam_matches_exact_timoshenko) {
	using BC = bars::BoundaryConditions;
	const double L = 0.3, E = 2e11, nu = 0.3, rho = 7850, G = E / (2 * (1 + nu));
	const auto s = Section::rectangle(0.02, 0.008);  // thick enough for shear to matter at high modes
	bars::Bar bar(L, s.area, s.inertia, E, G, rho, s.shear_factor);
	const BC all[4] = { BC::Free, BC::Clamped, BC::Hinged, BC::Sliding };
	for (BC l : all)
		for (BC r : all) {
			const double wmax = 2 * PI * 20000;
			bars::BarModes ex(bar, l, r, wmax);
			const Beam bm{ L, E, G, rho, [s](double) { return s; }, l, r, {}, {}, 0 };
			const auto mm = modal_model(bm, wmax);
			CHECK(mm.count() == ex.count());
			for (std::size_t k = 0; k < std::min(mm.count(), ex.count()); ++k) CHECK_NEAR(mm.omega(k), ex.omega(k), 3e-5);
		}
}

// Static compliance from the FEM solve against the exact ones
TEST(fem_static_compliance) {
	using BC = bars::BoundaryConditions;
	const double L = 0.3, E = 2e11, nu = 0.3, rho = 7850, G = E / (2 * (1 + nu));
	const auto s = Section::rectangle(0.02, 0.008);
	bars::Bar bar(L, s.area, s.inertia, E, G, rho, s.shear_factor);
	const Beam bm{ L, E, G, rho, [s](double) { return s; }, BC::Clamped, BC::Free, {}, {}, 0 };
	const auto mm = modal_model(bm, 2 * PI * 5000);
	CHECK(mm.has_static_compliance());
	for (double x : { 0.1, 0.3 })
		CHECK_NEAR(mm.static_compliance({ x, 0, 0 }, { 0.3, 0, 0 }), bars::static_compliance(bar, BC::Clamped, BC::Free, x, 0.3), 1e-6);
	// free beam: rigid modes, so no compliance
	const Beam free_bm{ L, E, G, rho, [s](double) { return s; }, BC::Free, BC::Free, {}, {}, 0 };
	CHECK(!modal_model(free_bm, 2 * PI * 5000).has_static_compliance());
	// clamped circular plate: the library's exact Green's function
	const double a = 0.15;
	const auto exact = plates::modal_model(plates::CircularPlate(steel_exact, a, plates::BoundaryCondition::Clamped), 2 * PI * 3000, 0.0);
	// a point load is a singularity for the elements: the error falls as ~h^2, so compare the
	// Richardson extrapolation of two meshes
	const Point q{ 0.05, 0.02, 0 };
	auto plate_G = [&](double h, const Point& x) {
		const Plate p{ triangulate({ Loop::circle(a), {} }, h, { q }), steel, constant(0.002), { Edge::Clamped }, {}, {} };
		return modal_model(p, 2 * PI * 300).static_compliance(x, q);
	};
	for (Point x : { q, Point{ -0.03, 0.06, 0 } }) {
		const double g1 = plate_G(a / 30, x), g2 = plate_G(a / 60, x);
		CHECK_NEAR(g2, exact.static_compliance(x, q), 5e-3);
		CHECK_NEAR((4 * g2 - g1) / 3, exact.static_compliance(x, q), 1.5e-3);
	}
}

TEST(fem_supports_and_masses) {
	const Region sq{ Loop::rectangle(0.4, 0.3), {} };
	const Mesh m = triangulate(sq, 0.02, { { 0.2, 0.15, 0 } });
	const Plate base{ m, steel, constant(0.002), { Edge::Fixed }, {}, {} };
	const double w0 = modal_model(base, 2 * PI * 400).omega(0);
	auto with = [&](std::vector<Support> s, std::vector<PointMass> pm) {
		Plate p = base;
		p.supports = s;
		p.masses = pm;
		return modal_model(p, 2 * PI * 800).omega(0);
	};
	const double pinned = with({ { { 0.2, 0.15, 0 } } }, {});
	const double spring = with({ { { 0.2, 0.15, 0 }, 2e4 } }, {});
	const double heavy = with({}, { { { 0.2, 0.15, 0 }, 0.1 } });
	CHECK(pinned > 1.5 * w0);  // the centre held: the (1,1) shape is no longer possible
	CHECK(spring > w0 && spring < pinned);
	CHECK(heavy < w0);
	// a light mass m at the antinode: w^2 ~ K / (M_modal + m), with M_modal = rho h A / 4
	const double Mm = 7850 * 0.002 * 0.12 / 4;
	const double light = with({}, { { { 0.2, 0.15, 0 }, 1e-3 } });
	CHECK_NEAR(light, w0 * std::sqrt(Mm / (Mm + 1e-3)), 2e-3);
}

// The mesh radiator agrees with the exact circular radiator for the same mode
TEST(fem_mesh_radiator) {
	const double a = 0.15;
	const auto exact = plates::modal_model(plates::CircularPlate(steel_exact, a, plates::BoundaryCondition::Clamped), 2 * PI * 400, 0.0);
	const Plate p{ triangulate({ Loop::circle(a), {} }, a / 25), steel, constant(0.002), { Edge::Clamped }, {}, {} };
	const auto fm = modal_model(p, 2 * PI * 400);
	CHECK(fm.count() == 1 && exact.count() == 1);
	// compare the pressure per unit centre velocity (the two shapes are scaled differently)
	const double s1 = exact.shape(0, {}), s2 = fm.shape(0, {});
	acoustics::BaffledCircle rc(exact, a, { 0, 0, 0 }, Air());
	BaffledMesh rm(fm, p.mesh, { 0, 0, 0 }, Air());
	for (Point x : { Point{ 0, 0, 0.5 }, Point{ 0.3, -0.2, 0.4 } }) {
		acoustics::Complex p1, p2;
		std::array<acoustics::Complex, 3> g1, g2;
		const double w = fm.omega(0);
		rc.field(0, w, x, p1, g1);
		rm.field(0, w, x, p2, g2);
		CHECK_NEAR(std::abs(p2 / s2), std::abs(p1 / s1), 3e-3);
		CHECK_ABS(std::arg((p2 / s2) / (p1 / s1)), 0.0, 1e-3);
		CHECK_NEAR(std::abs(g2[2] / s2), std::abs(g1[2] / s1), 3e-3);
	}
}

// Copies of one model share its static-compliance cache, as the DAW's render threads do: every thread
// must get the same answers a single thread gets. The cache keeps at most 64 columns, so many points
// force evictions; an evicted column is solved again, to the same values.
TEST(fem_compliance_shared_across_threads) {
	using BC = bars::BoundaryConditions;
	const double L = 0.4, E = 12e9, G = 1e9, rho = 800;
	const auto s = Section::rectangle(0.05, 0.02);
	const Beam bm{ L, E, G, rho, [s](double) { return s; }, BC::Free, BC::Free, { { { 0.09, 0, 0 }, 2000.0 }, { { 0.31, 0, 0 }, 2000.0 } }, {}, 0 };
	const ModalModel shared = modal_model(bm, 2 * PI * 8000);
	const ModalModel fresh = modal_model(bm, 2 * PI * 8000);  // its own cache: the reference
	auto at = [&](int i) { return Point{ L * (i % 97) / 96.0, 0, 0 }; };
	std::vector<double> ref(400);
	for (int i = 0; i < 400; ++i) ref[std::size_t(i)] = fresh.static_compliance(at(i), at(i * 7 + 3));
	std::vector<double> worst(4, 0.0);
	std::vector<std::thread> pool;
	for (int k = 0; k < 4; ++k)
		pool.emplace_back([&, k] {
			const ModalModel mine = shared;  // a copy: same cache
			for (int r = 0; r < 3; ++r)
				for (int i = 0; i < 400; ++i) {
					const int j = (i * (k + 1) + 37 * r) % 400;
					worst[std::size_t(k)] = std::max(worst[std::size_t(k)], std::abs(mine.static_compliance(at(j), at(j * 7 + 3)) - ref[std::size_t(j)]));
				}
		});
	for (auto& th : pool) th.join();
	for (double w : worst) CHECK_ABS(w, 0.0, 1e-18);
	// a plate: the same through the element weights, and symmetric G(p, q) = G(q, p)
	const Point q{ 0.05, 0.02, 0 }, x{ -0.03, 0.06, 0 };
	const Plate p{ triangulate({ Loop::circle(0.15), {} }, 0.15 / 20, { q }), steel, constant(0.002), { Edge::Clamped }, {}, {} };
	const auto pm = modal_model(p, 2 * PI * 300);
	CHECK_NEAR(pm.static_compliance(x, q), pm.static_compliance(q, x), 1e-9);
}

TEST(fem_section_cowper) {
	// Cowper's shear factors; nu = 0 gives the classic 5/6 and 6/7
	CHECK_NEAR(Section::rectangle(0.05, 0.02).shear_factor, 5.0 / 6.0, 1e-15);
	CHECK_NEAR(Section::circle(0.01).shear_factor, 6.0 / 7.0, 1e-15);
	CHECK_NEAR(Section::rectangle(0.05, 0.02, 0.3).shear_factor, 13.0 / 15.3, 1e-15);
	CHECK_NEAR(Section::circle(0.01, 0.3).shear_factor, 7.8 / 8.8, 1e-15);
	CHECK_NEAR(Section::tube(0.01, 0.0, 0.3).shear_factor, Section::circle(0.01, 0.3).shear_factor, 1e-15);  // solid
	CHECK_NEAR(Section::tube(0.01, 0.009999, 0.3).shear_factor, 2.6 / 4.9, 1e-6);  // thin wall: 2(1+nu)/(4+3nu)
	CHECK_THROWS(Section::rectangle(0.05, 0.02, 0.6));
	CHECK_THROWS(Section::tube(0.01, 0.02));
}

TEST(fem_inputs_are_checked) {
	auto invalid = [](auto f) { try { f(); } catch (const std::invalid_argument&) { return true; } catch (...) {} return false; };
	const Mesh m = triangulate({ Loop::rectangle(0.3, 0.2), {} }, 0.03);
	const double W = 2 * PI * 2000;
	const auto alu = PlateMaterial::isotropic(70e9, 0.3, 2700);
	CHECK(invalid([&] { return modal_model(Plate{ m, PlateMaterial::isotropic(70e9, 1.2, 2700), constant(0.002), { Edge::Clamped }, {}, {} }, W); }));
	CHECK(invalid([&] { return modal_model(Plate{ m, alu, constant(-0.002), { Edge::Clamped }, {}, {} }, W); }));
	CHECK(invalid([&] { return modal_model(Plate{ m, alu, constant(0.002), { Edge::Clamped, Edge::Free, Edge::Free }, {}, {} }, W); }));
	CHECK(invalid([&] { return modal_model(Membrane{ m, 100.0, constant(-1.0), { Edge::Fixed }, {}, {} }, W); }));
	CHECK(invalid([&] { return modal_model(Membrane{ m, 100.0, constant(0.2), { Edge::Fixed }, {}, {} }, -1.0); }));
	CHECK(invalid([&] { return modal_model(Membrane{ m, 0.0, constant(0.2), { Edge::Fixed }, {}, {} }, W); }));
	CHECK(invalid([&] { return modal_model(Membrane{ m, 100.0, constant(0.2), { Edge::Fixed }, { { m.nodes[0], -5.0 } }, {} }, W); }));
	CHECK(invalid([&] { return modal_model(Membrane{ m, 100.0, constant(0.2), { Edge::Fixed }, {}, { { m.nodes[0], -0.1 } } }, W); }));
	using BC = bars::BoundaryConditions;
	const auto rect = [](double) { return Section::rectangle(0.05, 0.02); };
	CHECK(invalid([&] { return modal_model(Beam{ 0.4, 0.0, 1e9, 800, rect, BC::Clamped, BC::Clamped, {}, {}, 0 }, W); }));
	CHECK(invalid([&] { return modal_model(Beam{ 0.4, 12e9, 1e9, 800, [](double) { return Section{ 1e-3, -1e-8, 0.8 }; }, BC::Clamped, BC::Clamped, {}, {}, 0 }, W); }));
	// a valid model still builds
	CHECK(modal_model(Plate{ m, alu, constant(0.002), { Edge::Clamped }, {}, {} }, W).count() > 0);
}

TEST(fem_mesh_is_conforming_at_scale) {
	// a fine mesh (~9,000 nodes): every interior edge shared by exactly two triangles, every boundary
	// edge by one, area right, angles healthy
	const Mesh m = triangulate({ Loop::circle(0.5), { Loop::circle(0.1, { 0.2, 0.0, 0.0 }) } }, 0.01);
	std::map<std::pair<std::size_t, std::size_t>, int> uses;
	for (const auto& t : m.triangles)
		for (int k = 0; k < 3; ++k) ++uses[{ std::min(t[k], t[(k + 1) % 3]), std::max(t[k], t[(k + 1) % 3]) }];
	std::size_t once = 0, other = 0;
	for (const auto& [e, c] : uses) { if (c == 1) ++once; else if (c != 2) ++other; }
	CHECK(other == 0);
	CHECK(once == m.boundary_edges.size());
	CHECK_NEAR(m.area(), PI * (0.25 - 0.01), 2e-4);
	CHECK(m.min_angle() > 20.0 * PI / 180.0);
	CHECK(m.nodes.size() > 8000);
}

TEST(fem_extra_nodes_merge_and_meet_the_boundary) {
	const Region sq{ Loop::rectangle(1, 1), {} };
	auto is_node = [](const Mesh& m, const Point& p) {
		const auto& q = m.nodes[m.nearest_node(p)];
		return std::hypot(q.x - p.x, q.y - p.y) < 1e-12;
	};
	auto boundary_node = [](const Mesh& m, const Point& p) { return m.node_loop[m.nearest_node(p)] == 0; };
	// on an edge, at a corner, a hair inside an edge: boundary nodes, exactly where given, mesh unharmed
	for (Point p : { Point{ 0.53, 0, 0 }, Point{ 0, 0, 0 }, Point{ 0.53, 1e-4, 0 } }) {
		const Mesh m = triangulate(sq, 0.1, { p });
		CHECK(is_node(m, p) && boundary_node(m, p));
		CHECK(m.min_angle() > 20.0 * PI / 180.0);
	}
	// on a curved rim (off the sampled chords by up to h^2 / 8R)
	const Point rim{ 0.15 * std::cos(0.3), 0.15 * std::sin(0.3), 0 };
	const Mesh disc = triangulate({ Loop::circle(0.15), {} }, 0.006, { rim });
	CHECK(is_node(disc, rim) && boundary_node(disc, rim) && disc.min_angle() > 20.0 * PI / 180.0);
	// the same support twice: one node, no degenerate triangle
	const Mesh twice = triangulate(sq, 0.1, { { 0.3, 0.3, 0 }, { 0.3, 0.3, 0 } });
	CHECK(is_node(twice, { 0.3, 0.3, 0 }) && twice.min_angle() > 20.0 * PI / 180.0);
	// refused, with the reason: too near the boundary, too near each other, outside
	CHECK_THROWS(triangulate(sq, 0.1, { { 0.53, 0.005, 0 } }));
	CHECK_THROWS(triangulate(sq, 0.1, { { 0.3, 0.3, 0 }, { 0.305, 0.3, 0 } }));
	CHECK_THROWS(triangulate(sq, 0.1, { { 1.2, 0.5, 0 } }));
	// a boundary support takes the edge's condition: a free plate held at one edge point
	const Mesh m = triangulate(sq, 0.05, { { 0.5, 0, 0 } });
	const Plate p{ m, PlateMaterial::isotropic(70e9, 0.3, 2700), constant(0.002), { Edge::Free }, { { { 0.5, 0, 0 } } }, {} };
	CHECK(modal_model(p, 2 * PI * 200).count() > 0);
}
