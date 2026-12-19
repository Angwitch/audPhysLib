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

struct Plate {
	Mesh mesh;
	PlateMaterial material;
	Field thickness;             // [m]
	std::vector<Edge> edges;     // per loop; one entry applies to all
	std::vector<Support> supports;
	std::vector<PointMass> masses;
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

// Sound from a flat FEM part lying in the plane z = origin.z, its mesh coordinates offset by origin,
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
