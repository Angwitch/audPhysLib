#pragma once
// ---- Finite elements: parts of any shape and material -------------------------------------------
//
// The exact parts (strings, uniform bars, circular plates, ...) cover the classic shapes. Here the
// shape and the material are free: the part is cut into small pieces ("elements"), each piece's
// stiffness and mass are written with simple polynomials, and the pieces are joined into two large
// sparse matrices K and M. The modes are the solutions of  K v = w^2 M v  (lowest first, found by the
// sparse Lanczos solver in sparse.hpp). The result is an ordinary ModalModel, so a finite-element part
// plugs into an Instrument like any other.
//
//   Beam       a straight bar whose cross-section may change along it (marimba / xylophone bars with an
//              undercut arch, tapered tines). Timoshenko theory (bending + shear + rotary inertia),
//              3-node elements. Ends free, clamped, hinged or sliding; extra springs, supports and masses.
//   Membrane   a stretched membrane of any outline, with holes, uniform tension, density varying over
//              it. 6-node (quadratic) triangles. Edges fixed or free; supports and masses.
//   Plate      a thin plate (Kirchhoff) of any outline, with holes, thickness varying over it, isotropic
//              or orthotropic (wood: different stiffness along and across the grain, grain at any
//              angle). Morley triangles: deflection at the corners and slope across each edge's midpoint.
//              Edges free, simply supported or clamped; supports and masses.
//              Given a `surface`, the plate is curved: a thin shell (cymbals, bells, bowls, domed tops).
//
//   RoundShell a thin shell of revolution (cymbal, bell, bowl), solved on its profile alone: hundreds of
//              modes, up to high frequencies, in well under a second.
//
// Accuracy: errors shrink with the element size h, as h^2 for plates and h^4 for membranes and beams
// (straight-sided shapes). A curved outline is replaced by straight segments of length ~h, which adds an
// h^2 error of its own. A rule of thumb: elements no bigger than 1/6 (membrane) or 1/10 (plate) of the
// wavelength at the highest frequency wanted. The tests and verification show the actual errors.
// Known limitation: a simply supported plate edge that is curved (a circle) needs its curvature, which
// straight segments do not carry; the result converges to a different plate (Babuska's paradox).
// Simple supports are therefore accurate on straight edges only.

#include <array>
#include <cstddef>
#include <functional>
#include <limits>
#include <memory>
#include <vector>
#include "acoustics.hpp"
#include "bars.hpp"
#include "modal.hpp"

namespace audphys::fem {

// ---- Shapes and meshes --------------------------------------------------------------------------

// A closed boundary: either a polygon (corners kept exactly) or a smooth closed curve p(t), t in [0, 1)
struct Loop {
	std::vector<Point> corners;
	std::function<Point(double)> curve;
	static Loop polygon(std::vector<Point> corners);
	static Loop rectangle(double lx, double ly, Point corner = {});
	static Loop circle(double radius, Point centre = {});
	static Loop ellipse(double ax, double by, Point centre = {});
};

struct Region {
	Loop outer;
	std::vector<Loop> holes;
	bool contains(const Point& p) const;  // inside the outer loop and outside every hole
};

struct Mesh {
	std::vector<Point> nodes;
	std::vector<std::array<std::size_t, 3>> triangles;  // counter-clockwise
	std::vector<int> node_loop;                          // -1 inside; 0 outer boundary; 1, 2, ... holes
	std::vector<std::array<std::size_t, 2>> boundary_edges;
	std::vector<int> edge_loop;

	double area() const;
	double min_angle() const;  // smallest triangle angle [rad]: a quality measure
	// Which triangle holds p, and p's barycentric coordinates there. False if p is outside the mesh.
	bool locate(const Point& p, std::size_t& triangle, std::array<double, 3>& bary) const;
	std::size_t nearest_node(const Point& p) const;

private:
	void build_grid() const;
	mutable std::vector<std::vector<std::size_t>> grid;
	mutable double gx0 = 0, gy0 = 0, gh = 0;
	mutable std::size_t gnx = 0, gny = 0;
};

// Triangulate with triangles of side ~spacing. `extra_nodes` (supports, drive points, pickups) become
// mesh nodes exactly where given. Coinciding ones are merged; one on the boundary (within 0.02 x
// spacing, which takes in points on a curved edge) becomes a boundary node of that loop, so it takes the
// edge's condition. Throws std::invalid_argument for one outside the region, or one inside but within
// 0.1 x spacing of the boundary or of another extra node (no mesh of that spacing holds it well).
Mesh triangulate(const Region& region, double spacing, const std::vector<Point>& extra_nodes = {});

// ---- Problem descriptions -------------------------------------------------------------------------

using Field = std::function<double(const Point&)>;
inline Field constant(double v) { return [v](const Point&) { return v; }; }

enum class Edge { Free, Fixed, Clamped };  // Fixed: no deflection (membrane rim, plate simple support)

struct Support {
	Point at;                                                    // a mesh node (or a position along a beam)
	double stiffness = std::numeric_limits<double>::infinity();  // [N/m]; infinite: held still there
};
struct PointMass {
	Point at;
	double mass;  // [kg]
};

struct Membrane {
	Mesh mesh;
	double tension;              // [N/m]
	Field density;               // [kg/m^2]
	std::vector<Edge> edges;     // per loop (outer, then holes); one entry applies to all
	std::vector<Support> supports;
	std::vector<PointMass> masses;
};

// Elastic constants of a thin plate. Isotropic: Ex = Ey = E, Gxy = E / 2(1 + nu).
// Orthotropic (wood): Ex along the grain, Ey across it; `angle` turns the grain from the x axis [rad].
struct PlateMaterial {
	double density;   // [kg/m^3]
	double Ex, Ey;    // [Pa]
	double nu_xy;     // Poisson's ratio: contraction along y per stretch along x
	double Gxy;       // in-plane shear modulus [Pa]
	double angle = 0.0;
	static PlateMaterial isotropic(double E, double nu, double density);
	static PlateMaterial orthotropic(double Ex, double Ey, double nu_xy, double Gxy, double density, double angle = 0.0);
	// Bending stiffness matrix D (3 x 3, row-major) for thickness h: moments = D curvatures
	std::array<double, 9> bending(double h) const;
};

// Where a point of the flat mesh sits in space
using Surface = std::function<Point(const Point&)>;

// Curved plates (thin shells). The mesh stays flat, a map of the part, and `surface` carries each of its
// points to its place in space. Cymbal, dome height f:
//     surface = [](const Point& p) { return Point{ p.x, p.y, f(std::hypot(p.x, p.y)) }; }
// Bell or bowl: mesh a disc or a ring, and let the distance r from its centre run along the wall:
//     surface = [](const Point& p) { const double r = std::hypot(p.x, p.y);
//                                    return Point{ radius(r) * p.x / r, radius(r) * p.y / r, height(r) }; }
// Everything about the part is still asked for at points of the flat map: thickness, grain direction
// (carried along by the map), supports, masses, and the ModalModel's points.
//
// Each triangle becomes a flat facet, tilted in space. It bends as before (Morley) and now also
// stretches in its own plane (constant strain), which is what makes a dome stiffer than a flat plate.
//     unknowns   three displacements per corner, and one slope across each edge's midpoint. The two
//                facets at an edge turn about the same line, so they share that slope however they tilt.
//     shape      phi_n(p) is the displacement normal to the surface: forces, strikes and pickups act
//                along the normal (the side of +z for a surface that keeps the map's orientation).
//                Shapes are scaled so that the largest displacement at a node, in any direction, is 1.
//     edges      Fixed holds all three displacements, Clamped the slope as well. A Support holds, or a
//                PointMass loads, its node in all three directions.
//     free part  6 rigid-body modes instead of 3
// Limits: thin walls (no shear deformation: thickness well below the radius of curvature and the
// wavelength) and small vibrations (no cymbal crash). BaffledMesh assumes a flat part: do not use it here.
// Choose the elements by their size in space, not on the map. Errors shrink as h^2: with elements 1/40 of
// the diameter, a cymbal's lowest modes are within 0.3% (verification/shell_ref.py, test_fem.cpp).
struct Plate {
	Mesh mesh;
	PlateMaterial material;
	Field thickness;             // [m]
	std::vector<Edge> edges;     // per loop; one entry applies to all
	std::vector<Support> supports;
	std::vector<PointMass> masses;
	Surface surface = {};        // empty: flat
};

// A thin shell of revolution: the profile {distance from the axis, 0, height}, turned round the axis.
// With n waves round the axis the motion is  u(r) cos(n t)  along the profile,  v(r) sin(n t)  round the
// axis and  w(r) cos(n t)  along the normal, so each n is a small problem along the profile (cubic elements;
// Love-Kirchhoff shell theory with Sanders' strains). Points are given on a flat map, as for a curved
// Plate: r = hypot(x, y) runs from `inner` (> 0: a centre hole) to `outer` along the wall. The two describe
// the same thing: Plate is for any shape, this one for round shapes, where it is far faster.
struct RoundShell {
	double inner, outer;                       // [m], on the map
	std::function<Point(double r)> profile;    // {radius, 0, height}; smooth, and defined 1% past both ends
	PlateMaterial material;                    // isotropic
	std::function<double(double r)> thickness; // [m]
	Edge inner_edge = Edge::Free, outer_edge = Edge::Free;
	std::size_t elements = 0;                  // 0: chosen from omega_max
};

// One family of modes: w(r) cos(n t), and for n > 0 its partner w(r) sin(n t) at the same frequency
struct RoundMode {
	std::size_t waves;                  // n
	double omega, modal_mass;           // [rad/s], [kg] (of one partner), for a largest displacement of 1
	double inner, step;                 // the elements' ends: inner + i step
	std::vector<double> value, slope;   // w and dw/dr there
	double deflection(double r) const;  // w(r); 0 off the shell
};

// Shear factors are Cowper's (1966), which depend on Poisson's ratio nu:
//     rectangle  10 (1 + nu) / (12 + 11 nu)
//     circle      6 (1 + nu) / (7 + 6 nu)
//     tube        6 (1 + nu)(1 + m^2)^2 / ((7 + 6 nu)(1 + m^2)^2 + (20 + 12 nu) m^2),   m = inner / outer
// nu = 0 gives the classic 5/6 and 6/7. For wood, whose Poisson's ratios depend on direction, leave
// nu at 0 (the classic values) unless a better figure is known.
struct Section {
	double area;          // [m^2]
	double inertia;       // second moment of area about the bending axis [m^4]
	double shear_factor;  // Timoshenko kappa
	static Section rectangle(double width, double height, double nu = 0.0);  // bending across `height`
	static Section circle(double radius, double nu = 0.0);
	static Section tube(double outer_radius, double inner_radius, double nu = 0.0);
};

struct Beam {
	double length;                                 // [m]
	double E, G, density;                          // [Pa], [Pa], [kg/m^3]
	std::function<Section(double x)> section;      // at distance x from the left end
	bars::BoundaryConditions left = bars::BoundaryConditions::Free, right = bars::BoundaryConditions::Free;
	std::vector<Support> supports;                 // at.x = position along the beam
	std::vector<PointMass> masses;
	std::size_t elements = 0;                      // 0: chosen from omega_max
};

// ---- Results -------------------------------------------------------------------------------------
//
// Every input is checked first (std::invalid_argument naming the bad one): omega_max > 0; tension,
// moduli, densities, thicknesses and section properties > 0 (fields at every quadrature point);
// 1 - nu_xy nu_yx > 0 for a plate; support stiffnesses and point masses >= 0; one edge condition per
// boundary loop, or a single one for all.
//
// Modes with w < omega_max. Shapes are scaled so that the largest deflection at a node is 1, and the
// modal masses match. eta: loss factor (decay rate eta w / 2). Rigid-body modes (w = 0, a part that is
// not held anywhere) are dropped unless keep_rigid is set. When the part is held (no rigid modes) the
// model also carries its exact static compliance, from one more solve with K.
ModalModel modal_model(const Beam& beam, double omega_max, double eta = 0.0, bool keep_rigid = false);
ModalModel modal_model(const Membrane& membrane, double omega_max, double eta = 0.0, bool keep_rigid = false);
ModalModel modal_model(const Plate& plate, double omega_max, double eta = 0.0, bool keep_rigid = false);

// The modes of a round shell below omega_max, lowest first (rigid-body modes and pure twisting about the
// axis, which moves nothing along the normal, are left out), and the ModalModel made of them: both
// partners of each, no static compliance.
std::vector<RoundMode> round_modes(const RoundShell& shell, double omega_max);
ModalModel modal_model(const std::vector<RoundMode>& modes, double eta = 0.0);
// The far sound of one of them at angle `from_axis` and bearing 0 (at bearing b it is cos(n b) times this): pressure times
// distance per unit modal velocity [Pa m / (m/s)], without the travel phase. The Rayleigh integral over the shell as if
// in a baffle, with the shell's height in the phase; round the axis it is done exactly, 2 pi j^n J_n(k r sin a):
//     p d = j w rho j^n  integral w(r) J_n(k r sin a) e^{j k z(r) cos a} r dr
// Finely divided modes are nearly silent: neighbouring patches cancel.
acoustics::Complex far_field(const RoundShell& shell, const RoundMode& mode, double from_axis, const Air& air);

// Sound from a flat FEM part (not a curved Plate) lying in the plane z = origin.z, its mesh coordinates offset by origin,
// set in an infinite rigid baffle and radiating into z > origin.z (the Rayleigh integral, evaluated
// with 6 points per triangle).
class BaffledMesh : public acoustics::Radiator {
public:
	BaffledMesh(const ModalModel& model, const Mesh& mesh, Point origin, Air air = {});
	void field(std::size_t n, double w, const Point& x, acoustics::Complex& p,
	           std::array<acoustics::Complex, 3>& grad) const override;
	Point reference() const override { return ref; }
	std::size_t modes() const override { return count; }
private:
	std::size_t count;
	std::vector<Point> pts;             // quadrature points (world coordinates)
	std::vector<double> wts;            // weights [m^2]
	std::vector<std::vector<double>> phi;  // phi[mode][point]
	Point ref;
	Air air;
};

} // namespace audphys::fem
