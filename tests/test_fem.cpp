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

// ---- Curved plates ----
// Reference frequencies: verification/shell_ref.py, thin shells of revolution solved without finite elements

namespace {
const auto bronze = PlateMaterial::isotropic(110e9, 0.34, 8700.0);
Point dome(const Point& p) { return { p.x, p.y, 0.02 * (1.0 - (p.x * p.x + p.y * p.y) / 0.04) }; }  // rise 0.02 over radius 0.2
// frequencies [Hz] come in pairs (cos and sin round the axis): both of pair k against the reference
void check_pair(const ModalModel& m, std::size_t k, double hz, double tol) {
	CHECK_NEAR(m.omega(2 * k) / (2 * PI), hz, tol);
	CHECK_NEAR(m.omega(2 * k + 1) / (2 * PI), hz, tol);
}
}

// A flat plate turned in space, and drawn on a map squashed to half its width: same triangles in space,
// so the same bending modes to rounding. The grain (at an angle) must follow the map.
TEST(fem_shell_flat_plate_anywhere_in_space) {
	const Mesh m = triangulate({ Loop::rectangle(0.3, 0.2), {} }, 0.015);
	Mesh map = m;
	for (Point& p : map.nodes) p.y *= 0.5;
	const double g = 0.5, W = 2 * PI * 900;
	auto spruce = [](double angle) { return PlateMaterial::orthotropic(12e9, 0.9e9, 0.37, 0.72e9, 420.0, angle); };
	const Field h = [](const Point& p) { return 0.003 + 0.004 * p.x; };
	const Surface turned = [](const Point& p) {
		const double x = p.x, y = 2.0 * p.y;  // unit vectors (2, 1, 2) / 3 and (-2, 2, 1) / 3
		return Point{ 1.0 + (2 * x - 2 * y) / 3, (x + 2 * y) / 3, (2 * x + y) / 3 };
	};
	for (Edge e : { Edge::Free, Edge::Fixed, Edge::Clamped }) {
		const auto flat = modal_model(Plate{ m, spruce(g), h, { e }, {}, {} }, W);
		const auto shell = modal_model(Plate{ map, spruce(std::atan(0.5 * std::tan(g))), h, { e }, {}, {}, turned }, W);
		CHECK(flat.count() > 3 && shell.count() == flat.count());
		for (std::size_t k = 0; k < flat.count(); ++k) {
			CHECK_NEAR(shell.omega(k), flat.omega(k), 1e-7);
			CHECK_NEAR(shell.modal_mass(k), flat.modal_mass(k), 1e-5);
			CHECK_ABS(std::abs(shell.shape(k, { 0.11, 0.035, 0 })) - std::abs(flat.shape(k, { 0.11, 0.07, 0 })), 0.0, 1e-5);
		}
	}
}

TEST(fem_shell_free_part_has_six_rigid_modes) {
	// on three soft springs each way of moving as a whole becomes one slow mode, far below the first
	// flexing one (23 Hz)
	std::vector<Support> soft;
	for (double t : { 0.0, 2.0, 4.0 }) soft.push_back({ { 0.1 * std::cos(t), 0.1 * std::sin(t), 0 }, 10.0 });
	const Mesh m = triangulate({ Loop::circle(0.2), {} }, 0.02, { soft[0].at, soft[1].at, soft[2].at });
	const auto slow = modal_model(Plate{ m, bronze, constant(0.001), { Edge::Free }, soft, {}, dome }, 2 * PI * 15);
	CHECK(slow.count() == 6);
	CHECK(slow.omega(5) < 2 * PI * 3);
	// hung loose, all six are dropped
	CHECK(modal_model(Plate{ m, bronze, constant(0.001), { Edge::Free }, {}, {}, dome }, 2 * PI * 15).count() == 0);
}

// Bronze dome with a centre hole. Its lowest modes flex the rim, hardly raised by the curvature. The ones
// that must stretch rise out of this range: the ring-shaped n = 0 mode from 37 Hz (flat) to 560 Hz.
TEST(fem_shell_cymbal) {
	const Mesh m = triangulate({ Loop::circle(0.2), { Loop::circle(0.03) } }, 0.01);
	const auto c = modal_model(Plate{ m, bronze, constant(0.001), { Edge::Free }, {}, {}, dome }, 2 * PI * 230);
	const double hz[] = { 23.28, 56.17, 99.45, 152.43, 214.46 };
	CHECK(c.count() == 10);
	for (std::size_t k = 0; k < 5; ++k) check_pair(c, k, hz[k], 3e-3);
}

// Open tube, nu = 0: Rayleigh's modes w^2 = E h^2 / (12 rho a^4) n^2 (n^2 - 1)^2 / (n^2 + 1) (n = 2, 3), the
// same all along the tube, and between them the first one that changes sign along it (shell_ref.py)
TEST(fem_shell_tube) {
	const double a = 0.05, h = 0.002, E = 110e9, rho = 8700.0;
	auto rayleigh = [&](double n) { return std::sqrt(E * h * h / (12 * rho * a * a * a * a) * n * n * (n * n - 1) * (n * n - 1) / (n * n + 1)) / (2 * PI); };
	const Mesh m = triangulate({ Loop::circle(a * std::exp(0.06 / a)), { Loop::circle(a) } }, 0.005);
	const Surface wall = [&](const Point& p) { const double r = std::hypot(p.x, p.y); return Point{ a * p.x / r, a * p.y / r, -a * std::log(r / a) }; };
	const auto t = modal_model(Plate{ m, PlateMaterial::isotropic(E, 0.0, rho), constant(h), { Edge::Free }, {}, {}, wall }, 2 * PI * 1200);
	CHECK(t.count() == 6);
	check_pair(t, 0, rayleigh(2), 2e-3);
	check_pair(t, 1, 664.57, 2e-3);
	check_pair(t, 2, rayleigh(3), 4e-3);
}

// Flared bell, clamped at its top: modes with n = 2, 3, 1, 4 waves round the lip, then n = 0 (unpaired)
TEST(fem_shell_bell) {
	const Mesh m = triangulate({ Loop::circle(0.13), { Loop::circle(0.03) } }, 0.005);
	const Surface wall = [](const Point& p) {
		const double r = std::hypot(p.x, p.y), t = (r - 0.03) / 0.1, R = 0.03 + 0.05 * t * t;
		return Point{ R * p.x / r, R * p.y / r, -0.1 * t };
	};
	const auto b = modal_model(Plate{ m, bronze, constant(0.003), { Edge::Free, Edge::Clamped }, {}, {}, wall }, 2 * PI * 2300);
	const double hz[] = { 1237.92, 1492.23, 1511.17, 2064.11 };
	CHECK(b.count() == 9);
	for (std::size_t k = 0; k < 4; ++k) check_pair(b, k, hz[k], 4e-3);
	CHECK_NEAR(b.omega(8) / (2 * PI), 2169.83, 2e-3);
}

TEST(fem_shell_supports_masses_and_compliance) {
	const Point top{ 0, 0, 0 }, p{ 0.07, 0.03, 0 };
	const Mesh m = triangulate({ Loop::circle(0.2), {} }, 0.02, { top });
	// a huge mass on a spring at the top of a light dome: it bounces in all three directions at sqrt(k / M)
	const auto heavy = modal_model(Plate{ m, bronze, constant(0.001), { Edge::Free }, { { top, 1e5 } }, { { top, 1000.0 } }, dome }, 2 * PI * 10);
	CHECK(heavy.count() == 3);
	for (std::size_t k = 0; k < 3; ++k) CHECK_NEAR(heavy.omega(k), 10.0, 2e-3);
	// clamped rim: the static compliance is symmetric, and the modes' sum climbs to it from below
	const auto held = modal_model(Plate{ m, bronze, constant(0.001), { Edge::Clamped }, {}, {}, dome }, 2 * PI * 6000);
	CHECK_NEAR(held.static_compliance(p, top), held.static_compliance(top, p), 1e-8);
	double sum = 0.0;
	for (std::size_t n = 0; n < held.count(); ++n) sum += std::pow(held.shape(n, top) / held.omega(n), 2) / held.modal_mass(n);
	CHECK(sum < held.static_compliance(top, top) && sum > 0.85 * held.static_compliance(top, top));
	// the clamped dome is much stiffer than the clamped disc
	const auto disc = modal_model(Plate{ m, bronze, constant(0.001), { Edge::Clamped }, {}, {} }, 2 * PI * 100);
	CHECK(held.static_compliance(top, top) < 0.2 * disc.static_compliance(top, top));
	// a surface that folds the part onto a line, or is not finite, is refused
	auto refused = [&](Surface s) { try { modal_model(Plate{ m, bronze, constant(0.001), { Edge::Clamped }, {}, {}, s }, 1000.0); } catch (const std::invalid_argument&) { return true; } return false; };
	CHECK(refused([](const Point& q) { return Point{ q.x, 0, 0 }; }));
	CHECK(refused([](const Point& q) { return Point{ q.x, q.y, std::nan("") }; }));
}

// The same bronze dome and bell as above, solved on their profiles, against shell_ref.py: n waves, then the
// frequencies [Hz] of the lowest modes with that n (0: no more to check). The bell's n = 0 mode at 2169.83 Hz is
// pure twisting about the axis, which round_modes leaves out.
TEST(fem_round_shell_matches_reference) {
	struct Ref { std::size_t n; double hz[4]; };
	auto check = [](const std::vector<RoundMode>& modes, const std::vector<Ref>& refs, double tol) {
		for (const auto& ref : refs) {
			std::size_t k = 0;
			for (const auto& md : modes) {
				if (md.waves != ref.n || k == 4 || ref.hz[k] == 0.0) continue;
				CHECK_NEAR(md.omega / (2 * PI), ref.hz[k], tol);
				++k;
			}
			CHECK(k >= 3);
		}
	};
	const RoundShell cymbal{ 0.03, 0.2, [](double r) { return Point{ r, 0, 0.02 * (1.0 - r * r / 0.04) }; }, bronze, [](double) { return 0.001; } };
	check(round_modes(cymbal, 2 * PI * 1100), { { 0, { 559.92, 585.78, 691.21, 939.64 } }, { 1, { 565.82, 612.58, 740.87, 996.69 } },
	      { 2, { 23.28, 436.9, 626.9, 816.65 } }, { 3, { 56.17, 587.11, 712.1, 954.2 } }, { 6, { 214.46, 760.57, 1064.93, 0 } } }, 3e-4);
	const RoundShell bell{ 0.03, 0.13, [](double r) { const double t = (r - 0.03) / 0.1; return Point{ 0.03 + 0.05 * t * t, 0, -0.1 * t }; },
	                       bronze, [](double) { return 0.003; }, Edge::Clamped, Edge::Free };
	check(round_modes(bell, 2 * PI * 9500), { { 0, { 4786.58, 6797.98, 9267.8, 0 } }, { 1, { 1511.17, 4634.78, 6952.81, 9471.02 } },
	      { 2, { 1237.92, 2829.35, 6387.9, 9059.92 } }, { 4, { 2064.11, 4188.38, 7235.13, 0 } } }, 3e-4);
}

// The two descriptions of one dome give the same part: frequencies, masses and shapes
TEST(fem_round_shell_matches_curved_plate) {
	const auto round = modal_model(round_modes({ 0.03, 0.2, [](double r) { return dome({ r, 0, 0 }); }, bronze, [](double) { return 0.001; } }, 2 * PI * 230));
	const Mesh m = triangulate({ Loop::circle(0.2), { Loop::circle(0.03) } }, 0.01);
	const auto plate = modal_model(Plate{ m, bronze, constant(0.001), { Edge::Free }, {}, {}, dome }, 2 * PI * 230);
	CHECK(round.count() == 10 && plate.count() == 10);
	const Point p{ 0.12, 0.05, 0 };
	for (std::size_t k = 0; k < 10; k += 2) {
		CHECK_NEAR(plate.omega(k), round.omega(k), 3e-3);
		// a pair's own cos and sin may be turned, but phi^2 / m summed over the pair is the part's response
		auto response = [&](const ModalModel& mm) { return std::pow(mm.shape(k, p), 2) / mm.modal_mass(k) + std::pow(mm.shape(k + 1, p), 2) / mm.modal_mass(k + 1); };
		CHECK_NEAR(response(plate), response(round), 0.02);
	}
	auto refused = [](RoundShell s) { try { round_modes(s, 1000.0); } catch (const std::invalid_argument&) { return true; } return false; };
	const auto flat = [](double r) { return Point{ r, 0, 0 }; };
	const auto thin = [](double) { return 0.001; };
	CHECK(refused({ 0.0, 0.2, flat, bronze, thin }));
	CHECK(refused({ 0.03, 0.2, flat, PlateMaterial::orthotropic(12e9, 1e9, 0.3, 1e9, 420), thin }));
	CHECK(refused({ 0.03, 0.2, flat, bronze, [](double) { return 0.0; } }));
}

// A nearly flat round shell sounds as the Rayleigh integral over its surface, done by brute force
TEST(fem_round_far_field) {
	const RoundShell disc{ 0.01, 0.15, [](double r) { return Point{ r, 0, 0.004 * (1.0 - r * r / 0.0225) }; }, steel, [](double) { return 0.002; } };
	const Air air;
	const double angle = 0.6;
	std::size_t compared = 0;
	for (const auto& md : round_modes(disc, 2 * PI * 3000.0)) {
		const double k = md.omega / air.get_c(), dr = 0.14 / 400, dt = 2 * PI / 240;
		std::complex<double> sum = 0.0;
		for (int i = 0; i < 400; ++i)
			for (int j = 0; j < 240; ++j) {
				const double r = 0.01 + (i + 0.5) * dr, th = (j + 0.5) * dt;
				sum += md.deflection(r) * std::cos(double(md.waves) * th) * std::polar(1.0, k * (r * std::sin(angle) * std::cos(th) + disc.profile(r).z * std::cos(angle))) * r * dr * dt;
			}
		sum *= std::complex<double>(0.0, md.omega * air.get_rho() / (2 * PI));
		const auto p = far_field(disc, md, angle, air);
		CHECK(std::abs(p - sum) < 2e-3 * std::abs(sum) + 1e-6);
		++compared;
	}
	CHECK(compared > 5);
}
