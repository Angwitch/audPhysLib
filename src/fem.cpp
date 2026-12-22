#include "audphys/fem.hpp"
#include "audphys/sparse.hpp"
#include "audphys/special.hpp"
#include "audphys/tools.hpp"

#include <algorithm>
#include <cmath>
#include <deque>
#include <map>
#include <mutex>
#include <numbers>
#include <stdexcept>

namespace audphys::fem {

namespace {

const double PI = std::numbers::pi;
using linalg::Vector;
using linalg::SparseSymmetric;

// ---- Quadrature on a triangle: Gauss-Legendre on the square, collapsed onto the triangle ----------
struct QPoint { double l1, l2, l3, w; };  // barycentric coordinates; weights sum to 1

const std::vector<QPoint>& triangle_rule() {
	static const std::vector<QPoint> rule = [] {
		std::vector<double> x, w;
		gauss_legendre_nodes(5, x, w);  // exact to degree 9 in each direction
		std::vector<QPoint> r;
		for (std::size_t i = 0; i < x.size(); ++i)
			for (std::size_t j = 0; j < x.size(); ++j) {
				const double s = 0.5 * (x[i] + 1.0), t = 0.5 * (x[j] + 1.0);  // on [0, 1]
				const double xi = s, eta = t * (1.0 - s);
				r.push_back({ 1.0 - xi - eta, xi, eta, 2.0 * 0.25 * w[i] * w[j] * (1.0 - s) });
			}
		return r;
	}();
	return rule;
}

// ---- Quadratic polynomial elements defined by their degrees of freedom ----------------------------
//
// Six monomials in local coordinates u = (x - xc) / s, v = (y - yc) / s: 1, u, v, u^2, uv, v^2.
// Each degree of freedom is a linear functional (a value at a point, or a slope in a direction at a
// point). Writing every functional applied to every monomial gives a 6 x 6 matrix F; its inverse holds
// the shape functions' coefficients (column i = shape function i).
struct Quad6 {
	std::array<std::size_t, 6> dof;
	double xc, yc, s;
	double C[6][6];  // C[monomial][shape function]

	static void mono(double u, double v, double m[6]) { m[0] = 1; m[1] = u; m[2] = v; m[3] = u * u; m[4] = u * v; m[5] = v * v; }
	void shape(const Point& p, double N[6]) const {
		double m[6];
		mono((p.x - xc) / s, (p.y - yc) / s, m);
		for (int i = 0; i < 6; ++i) { N[i] = 0; for (int j = 0; j < 6; ++j) N[i] += C[j][i] * m[j]; }
	}
	void gradient(const Point& p, double Nx[6], double Ny[6]) const {
		const double u = (p.x - xc) / s, v = (p.y - yc) / s;
		const double mu[6] = { 0, 1, 0, 2 * u, v, 0 }, mv[6] = { 0, 0, 1, 0, u, 2 * v };
		for (int i = 0; i < 6; ++i) {
			Nx[i] = Ny[i] = 0;
			for (int j = 0; j < 6; ++j) { Nx[i] += C[j][i] * mu[j] / s; Ny[i] += C[j][i] * mv[j] / s; }
		}
	}
	// constant second derivatives: [w_xx, w_yy, 2 w_xy] per shape function
	void curvature(double B[3][6]) const {
		for (int i = 0; i < 6; ++i) {
			B[0][i] = 2.0 * C[3][i] / (s * s);
			B[1][i] = 2.0 * C[5][i] / (s * s);
			B[2][i] = 2.0 * C[4][i] / (s * s);
		}
	}
	void invert(double F[6][6]) {
		double A[6][12];
		for (int i = 0; i < 6; ++i) for (int j = 0; j < 12; ++j) A[i][j] = j < 6 ? F[i][j] : (j - 6 == i ? 1.0 : 0.0);
		for (int c = 0; c < 6; ++c) {
			int piv = c;
			for (int r = c + 1; r < 6; ++r) if (std::abs(A[r][c]) > std::abs(A[piv][c])) piv = r;
			if (std::abs(A[piv][c]) < 1e-13) throw std::runtime_error("fem: degenerate triangle");
			for (int j = 0; j < 12; ++j) std::swap(A[c][j], A[piv][j]);
			const double d = A[c][c];
			for (int j = 0; j < 12; ++j) A[c][j] /= d;
			for (int r = 0; r < 6; ++r)
				if (r != c && A[r][c] != 0.0) { const double f = A[r][c]; for (int j = 0; j < 12; ++j) A[r][j] -= f * A[c][j]; }
		}
		// F C = I with F[functional][monomial]  ->  C = F^{-1}[monomial][functional]
		for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) C[i][j] = A[i][6 + j];
	}
};

struct Edges {
	std::map<std::pair<std::size_t, std::size_t>, std::size_t> id;
	std::vector<std::array<std::size_t, 2>> list;
	std::size_t of(std::size_t a, std::size_t b) {
		const auto key = std::make_pair(std::min(a, b), std::max(a, b));
		auto it = id.find(key);
		if (it != id.end()) return it->second;
		id[key] = list.size();
		list.push_back({ key.first, key.second });
		return list.size() - 1;
	}
};

// Static deflections under a unit load on one equation (one column of K^-1), kept for reuse.
// A load at any point q is a weighted sum of loads on the few equations of q's element, so
//     G(p, q) = sum_i N_i(q) [K^-1 e_i](p)
// and every point in the same element shares the same columns: the cache is keyed by equation, not by
// point, so its size is bounded by the part (and capped at `cap` columns, oldest dropped first).
// A FEM ModalModel and all its copies share one cache, and the DAW uses copies on several threads at
// once: the lock guards the map; the solve itself runs outside it, and columns are handed out as
// shared_ptr, so dropping one from the cache never invalidates a column in use.
class ColumnCache {
public:
	std::shared_ptr<const Vector> column(long eq, const linalg::Factorization& K) const {
		{
			std::lock_guard<std::mutex> guard(lock);
			auto it = cols.find(eq);
			if (it != cols.end()) return it->second;
		}
		Vector f(K.size(), 0.0);
		f[std::size_t(eq)] = 1.0;
		auto x = std::make_shared<const Vector>(K.solve(f));
		std::lock_guard<std::mutex> guard(lock);
		const auto [it, inserted] = cols.emplace(eq, x);
		std::shared_ptr<const Vector> out = it->second;  // another thread may have stored it first
		if (inserted) {
			order.push_back(eq);
			if (order.size() > cap) { cols.erase(order.front()); order.pop_front(); }
		}
		return out;
	}
	std::size_t size() const { std::lock_guard<std::mutex> guard(lock); return cols.size(); }
	static constexpr std::size_t cap = 64;
private:
	mutable std::mutex lock;
	mutable std::map<long, std::shared_ptr<const Vector>> cols;
	mutable std::deque<long> order;
};

// A curved plate's triangle in space: its unit normal, and its corners in its own plane
struct Facet {
	Point e1, e2, normal;
	std::array<Point, 3> corner;  // (x, y) along e1, e2, from corner 0
};

double dot(const Point& a, const Point& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
Point minus(const Point& a, const Point& b) { return { a.x - b.x, a.y - b.y, a.z - b.z }; }
Point cross(const Point& a, const Point& b) { return { a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x }; }
Point unit(const Point& a) { const double L = std::sqrt(dot(a, a)); return { a.x / L, a.y / L, a.z / L }; }

Facet make_facet(const Point& a, const Point& b, const Point& c) {
	const Point ab = minus(b, a), ac = minus(c, a), n = cross(ab, ac);
	if (!(std::sqrt(dot(n, n)) > 1e-12 * (dot(ab, ab) + dot(ac, ac)))) throw std::invalid_argument("fem::Plate: surface folds a triangle flat or is not finite");
	Facet f;
	f.e1 = unit(ab);
	f.normal = unit(n);
	f.e2 = cross(f.normal, f.e1);
	f.corner = { Point{}, Point{ dot(ab, f.e1), 0.0, 0.0 }, Point{ dot(ac, f.e1), dot(ac, f.e2), 0.0 } };
	return f;
}

// The deflection at a point as a weighted sum of equations: sum_i N[i] x[eq[i]], eq -1 where held
struct Weights {
	int n = 0;
	long eq[12];
	double N[12];
	void add(long q, double w) { eq[n] = q; N[n++] = w; }
};

// Shared data behind a finite-element ModalModel (shapes, compliance)
struct Model2D {
	Mesh mesh;
	std::vector<Quad6> el;
	std::vector<Facet> facets;            // one per triangle for a curved plate, else empty
	std::vector<long> eq;                 // dof -> equation, -1 if held
	std::vector<std::vector<double>> u;   // per mode: value of every equation
	std::shared_ptr<linalg::Factorization> K;
	ColumnCache columns;

	bool weights(const Point& p, Weights& W) const {
		std::size_t t;
		std::array<double, 3> b;
		if (!mesh.locate(p, t, b)) return false;
		const auto& dof = el[t].dof;
		double N[6];
		if (facets.empty()) {
			el[t].shape(p, N);
			for (int i = 0; i < 6; ++i) W.add(eq[dof[i]], N[i]);
			return true;
		}
		// curved: the same place in the facet's plane; a corner's deflection is normal . displacement
		const Facet& f = facets[t];
		const auto& c = f.corner;
		el[t].shape({ b[0] * c[0].x + b[1] * c[1].x + b[2] * c[2].x, b[0] * c[0].y + b[1] * c[1].y + b[2] * c[2].y, 0 }, N);
		for (int i = 0; i < 3; ++i) {
			W.add(eq[dof[i]], N[i] * f.normal.x);
			W.add(eq[dof[i] + 1], N[i] * f.normal.y);
			W.add(eq[dof[i] + 2], N[i] * f.normal.z);
		}
		for (int i = 3; i < 6; ++i) W.add(eq[dof[i]], N[i]);
		return true;
	}
	static double value_at(const Vector& x, const Weights& W) {
		double s = 0.0;
		for (int i = 0; i < W.n; ++i) if (W.eq[i] >= 0) s += W.N[i] * x[std::size_t(W.eq[i])];
		return s;
	}
	double value(const Vector& x, const Point& p) const {
		Weights W;
		return weights(p, W) ? value_at(x, W) : 0.0;
	}
	double compliance(const Point& p, const Point& q) const {
		Weights Wp, Wq;
		if (!weights(p, Wp) || !weights(q, Wq)) return 0.0;
		double s = 0.0;
		for (int i = 0; i < Wq.n; ++i) {
			if (Wq.eq[i] < 0 || std::abs(Wq.N[i]) < 1e-12) continue;  // at a node only that node's columns are needed
			s += Wq.N[i] * value_at(*columns.column(Wq.eq[i], *K), Wp);
		}
		return s;
	}
};

std::vector<Edge> loop_edges(const std::vector<Edge>& e, const Mesh& m) {
	int loops = 0;
	for (int l : m.node_loop) loops = std::max(loops, l + 1);
	if (e.empty()) return std::vector<Edge>(std::size_t(loops), Edge::Free);
	if (e.size() == 1) return std::vector<Edge>(std::size_t(loops), e[0]);
	if (e.size() != std::size_t(loops)) throw std::invalid_argument("fem: one edge condition per boundary loop (or a single one for all)");
	return e;
}

// ---- Input checks (each names what is wrong) ----
void require(bool ok, const char* what) { if (!ok) throw std::invalid_argument(what); }
bool positive(double v) { return v > 0.0 && std::isfinite(v); }

void check_common(double omega_max, double eta, const std::vector<Support>& supports, const std::vector<PointMass>& masses) {
	require(positive(omega_max), "fem: omega_max must be > 0");
	require(eta >= 0.0 && std::isfinite(eta), "fem: loss factor must be >= 0");
	for (const auto& s : supports) require(s.stiffness >= 0.0, "fem: support stiffness must be >= 0 (infinite: held still)");
	for (const auto& m : masses) require(m.mass >= 0.0 && std::isfinite(m.mass), "fem: point mass must be >= 0");
}

void check_mesh(const Mesh& m) {
	require(!m.triangles.empty(), "fem: the mesh has no triangles");
	require(m.node_loop.size() == m.nodes.size(), "fem: mesh node_loop must have one entry per node");
	require(m.edge_loop.size() == m.boundary_edges.size(), "fem: mesh edge_loop must have one entry per boundary edge");
	for (const auto& t : m.triangles) for (std::size_t v : t) require(v < m.nodes.size(), "fem: a triangle refers to a node that does not exist");
}

void check_material(const PlateMaterial& mt) {
	require(positive(mt.density), "fem::Plate: density must be > 0");
	require(positive(mt.Ex) && positive(mt.Ey), "fem::Plate: Young's moduli Ex, Ey must be > 0");
	require(positive(mt.Gxy), "fem::Plate: shear modulus Gxy must be > 0");
	require(1.0 - mt.nu_xy * mt.nu_xy * mt.Ey / mt.Ex > 0.0, "fem::Plate: Poisson's ratio too large (need 1 - nu_xy nu_yx > 0)");
}

std::size_t node_at(const Mesh& m, const Point& p) {
	const std::size_t k = m.nearest_node(p);
	const double scale = std::sqrt(std::max(m.area(), 1e-300));
	if (std::hypot(m.nodes[k].x - p.x, m.nodes[k].y - p.y) > 1e-9 * scale)
		throw std::invalid_argument("fem: a support or mass is not at a mesh node (pass it to triangulate as an extra node)");
	return k;
}

// Solve K v = w^2 M v for the modes below omega_max, then package them.
struct Solved { std::vector<double> w; std::vector<Vector> v; bool rigid = false; };

Solved solve_modes(const SparseSymmetric& K, const SparseSymmetric& M, double omega_max, bool keep_rigid) {
	const double lmax = omega_max * omega_max;
	const std::size_t count = linalg::count_eigenvalues_below(K, M, lmax);
	Solved out;
	if (count == 0) return out;
	const auto modes = linalg::lowest_modes(K, M, count, -1e-3 * lmax, lmax);
	if (modes.worst_residual > 1e-6) throw std::runtime_error("fem: eigen-solver did not converge");
	for (std::size_t k = 0; k < modes.values.size(); ++k) {
		const double lam = modes.values[k];
		if (lam < 1e-9 * lmax) {
			out.rigid = true;
			if (!keep_rigid) continue;
		}
		out.w.push_back(std::sqrt(std::max(lam, 0.0)));
		out.v.push_back(modes.vectors[k]);
	}
	return out;
}

// The first nodes * comps dofs are the nodes' displacements, comps (1 or 3) to a node
ModalModel package2d(std::shared_ptr<Model2D> d, const SparseSymmetric& K, const SparseSymmetric& M, double omega_max,
                     double eta, bool keep_rigid, std::size_t comps) {
	if (!(eta >= 0.0)) throw std::invalid_argument("fem: loss factor must be >= 0");
	Solved s = solve_modes(K, M, omega_max, keep_rigid);
	std::vector<double> w, a, m;
	for (std::size_t k = 0; k < s.w.size(); ++k) {
		// scale: largest displacement at a node = 1 (vectors arrive M-normalized: modal mass 1)
		double big = 0.0;
		for (std::size_t nd = 0; nd < d->mesh.nodes.size(); ++nd) {
			double sq = 0.0;
			for (std::size_t c = 0; c < comps; ++c) { const long q = d->eq[comps * nd + c]; if (q >= 0) sq += s.v[k][std::size_t(q)] * s.v[k][std::size_t(q)]; }
			big = std::max(big, std::sqrt(sq));
		}
		if (!(big > 0.0)) big = 1.0;
		for (double& x : s.v[k]) x /= big;
		w.push_back(s.w[k]);
		a.push_back(0.5 * eta * s.w[k]);
		m.push_back(1.0 / (big * big));
	}
	d->u = std::move(s.v);
	{
		// Mesh::locate builds its search grid on first use, writing to the mesh; do it now, while only
		// this thread can see the mesh, so that later calls (from any thread) only read it
		std::size_t t;
		std::array<double, 3> b;
		if (!d->mesh.nodes.empty()) d->mesh.locate(d->mesh.nodes[0], t, b);
	}
	ModalModel model(std::move(w), std::move(a), std::move(m), [d](std::size_t n, const Point& p) { return d->value(d->u[n], p); });
	if (!s.rigid) {
		d->K = std::make_shared<linalg::Factorization>(K);
		model.set_static_compliance([d](const Point& p, const Point& q) { return d->compliance(p, q); });
	}
	return model;
}

} // namespace

// ---- Materials and sections ----------------------------------------------------------------------

PlateMaterial PlateMaterial::isotropic(double E, double nu, double rho) {
	return { rho, E, E, nu, E / (2.0 * (1.0 + nu)), 0.0 };
}
PlateMaterial PlateMaterial::orthotropic(double Ex, double Ey, double nu_xy, double Gxy, double rho, double angle) {
	return { rho, Ex, Ey, nu_xy, Gxy, angle };
}
std::array<double, 9> PlateMaterial::bending(double h) const {
	const double nyx = nu_xy * Ey / Ex, den = 1.0 - nu_xy * nyx;
	const double Q11 = Ex / den, Q22 = Ey / den, Q12 = nu_xy * Ey / den, Q66 = Gxy;
	const double c = std::cos(angle), s = std::sin(angle), c2 = c * c, s2 = s * s;
	const double q11 = Q11 * c2 * c2 + 2 * (Q12 + 2 * Q66) * s2 * c2 + Q22 * s2 * s2;
	const double q22 = Q11 * s2 * s2 + 2 * (Q12 + 2 * Q66) * s2 * c2 + Q22 * c2 * c2;
	const double q12 = (Q11 + Q22 - 4 * Q66) * s2 * c2 + Q12 * (s2 * s2 + c2 * c2);
	const double q66 = (Q11 + Q22 - 2 * Q12 - 2 * Q66) * s2 * c2 + Q66 * (s2 * s2 + c2 * c2);
	const double q16 = (Q11 - Q12 - 2 * Q66) * s * c2 * c + (Q12 - Q22 + 2 * Q66) * s2 * s * c;
	const double q26 = (Q11 - Q12 - 2 * Q66) * s2 * s * c + (Q12 - Q22 + 2 * Q66) * s * c2 * c;
	const double f = h * h * h / 12.0;
	return { f * q11, f * q12, f * q16, f * q12, f * q22, f * q26, f * q16, f * q26, f * q66 };
}

namespace {
void check_nu(double nu) {
	if (!(nu > -1.0 && nu < 0.5)) throw std::invalid_argument("fem::Section: Poisson's ratio must be in (-1, 0.5)");
}
}
Section Section::rectangle(double b, double h, double nu) {
	check_nu(nu);
	if (!(b > 0.0 && h > 0.0)) throw std::invalid_argument("fem::Section::rectangle: width and height must be > 0");
	return { b * h, b * h * h * h / 12.0, 10.0 * (1.0 + nu) / (12.0 + 11.0 * nu) };
}
Section Section::circle(double r, double nu) {
	check_nu(nu);
	if (!(r > 0.0)) throw std::invalid_argument("fem::Section::circle: radius must be > 0");
	return { PI * r * r, PI * r * r * r * r / 4.0, 6.0 * (1.0 + nu) / (7.0 + 6.0 * nu) };
}
Section Section::tube(double ro, double ri, double nu) {
	check_nu(nu);
	if (!(ro > 0.0 && ri >= 0.0 && ri < ro)) throw std::invalid_argument("fem::Section::tube: need 0 <= inner radius < outer radius");
	const double m = ri / ro, q = (1.0 + m * m) * (1.0 + m * m);
	return { PI * (ro * ro - ri * ri), PI * (ro * ro * ro * ro - ri * ri * ri * ri) / 4.0,
	         6.0 * (1.0 + nu) * q / ((7.0 + 6.0 * nu) * q + (20.0 + 12.0 * nu) * m * m) };
}

// ---- Membrane: 6-node triangles -------------------------------------------------------------------

ModalModel modal_model(const Membrane& mem, double omega_max, double eta, bool keep_rigid) {
	require(positive(mem.tension), "fem::Membrane: tension must be > 0");
	require(static_cast<bool>(mem.density), "fem::Membrane: needs a density");
	check_common(omega_max, eta, mem.supports, mem.masses);
	check_mesh(mem.mesh);
	auto d = std::make_shared<Model2D>();
	d->mesh = mem.mesh;
	const Mesh& msh = d->mesh;
	const std::size_t nn = msh.nodes.size();
	Edges edges;
	for (const auto& t : msh.triangles) for (int k = 0; k < 3; ++k) edges.of(t[k], t[(k + 1) % 3]);
	const std::size_t ndof = nn + edges.list.size();

	// held dofs
	std::vector<char> held(ndof, 0);
	const auto bc = loop_edges(mem.edges, msh);
	for (std::size_t k = 0; k < msh.boundary_edges.size(); ++k)
		if (bc[std::size_t(msh.edge_loop[k])] != Edge::Free) {
			const auto& e = msh.boundary_edges[k];
			held[e[0]] = held[e[1]] = 1;
			held[nn + edges.of(e[0], e[1])] = 1;
		}
	for (const auto& sp : mem.supports) if (std::isinf(sp.stiffness)) held[node_at(msh, sp.at)] = 1;
	d->eq.assign(ndof, -1);
	long neq = 0;
	for (std::size_t i = 0; i < ndof; ++i) if (!held[i]) d->eq[i] = neq++;

	SparseSymmetric K{ std::size_t(neq) }, M{ std::size_t(neq) };
	for (const auto& t : msh.triangles) {
		Quad6 e;
		const Point &a = msh.nodes[t[0]], &b = msh.nodes[t[1]], &c = msh.nodes[t[2]];
		e.xc = (a.x + b.x + c.x) / 3; e.yc = (a.y + b.y + c.y) / 3;
		e.s = std::sqrt(std::abs((b.x - a.x) * (c.y - a.y) - (c.x - a.x) * (b.y - a.y)));
		const Point pts[6] = { a, b, c, { 0.5 * (a.x + b.x), 0.5 * (a.y + b.y), 0 }, { 0.5 * (b.x + c.x), 0.5 * (b.y + c.y), 0 }, { 0.5 * (c.x + a.x), 0.5 * (c.y + a.y), 0 } };
		double F[6][6];
		for (int i = 0; i < 6; ++i) Quad6::mono((pts[i].x - e.xc) / e.s, (pts[i].y - e.yc) / e.s, F[i]);
		e.invert(F);
		e.dof = { t[0], t[1], t[2], nn + edges.of(t[0], t[1]), nn + edges.of(t[1], t[2]), nn + edges.of(t[2], t[0]) };
		const double A = 0.5 * e.s * e.s;
		double Ke[6][6] = {}, Me[6][6] = {};
		for (const auto& q : triangle_rule()) {
			const Point p{ q.l1 * a.x + q.l2 * b.x + q.l3 * c.x, q.l1 * a.y + q.l2 * b.y + q.l3 * c.y, 0 };
			double N[6], Nx[6], Ny[6];
			e.shape(p, N);
			e.gradient(p, Nx, Ny);
			const double rho = mem.density(p);
			require(positive(rho), "fem::Membrane: density must be > 0 everywhere");
			const double wT = q.w * A * mem.tension, wS = q.w * A * rho;
			for (int i = 0; i < 6; ++i)
				for (int j = 0; j < 6; ++j) { Ke[i][j] += wT * (Nx[i] * Nx[j] + Ny[i] * Ny[j]); Me[i][j] += wS * N[i] * N[j]; }
		}
		for (int i = 0; i < 6; ++i) {
			const long qi = d->eq[e.dof[i]];
			if (qi < 0) continue;
			for (int j = 0; j <= i; ++j) {
				const long qj = d->eq[e.dof[j]];
				if (qj < 0) continue;
				K.add(std::size_t(qi), std::size_t(qj), Ke[i][j]);
				M.add(std::size_t(qi), std::size_t(qj), Me[i][j]);
			}
		}
		d->el.push_back(e);
	}
	for (const auto& sp : mem.supports)
		if (!std::isinf(sp.stiffness)) { const long q = d->eq[node_at(msh, sp.at)]; if (q >= 0) K.add(std::size_t(q), std::size_t(q), sp.stiffness); }
	for (const auto& pm : mem.masses) { const long q = d->eq[node_at(msh, pm.at)]; if (q >= 0) M.add(std::size_t(q), std::size_t(q), pm.mass); }
	return package2d(d, K, M, omega_max, eta, keep_rigid, 1);
}

// ---- Plate: Morley triangles ---------------------------------------------------------------------
//
// Curved plates (see Plate in fem.hpp) use the same triangle in each facet's own plane, plus stretching.
// The slope unknown is the slope along  t x normal,  t the edge's direction from its lower- to its
// higher-numbered node. Turning by theta about t moves the point r by theta t x r, which gives that
// slope as -theta in any facet holding the edge: neighbours tilted differently share it as it stands.

namespace {
// Add a curved plate's triangle to K and M. Its 12 unknowns: (ux, uy, uz) at each corner, then the three
// edge slopes. Ke, Me: the bending triangle's matrices, whose corner unknowns are deflections normal . u.
// S: stretching stiffness, area x (force per width / strain). Mt: mass matrix of the linear functions.
void add_facet(const Facet& f, const std::array<std::size_t, 6>& dof, const std::vector<long>& eq, const double Ke[6][6],
               const double Me[6][6], const std::array<double, 9>& S, const double Mt[3][3], SparseSymmetric& K, SparseSymmetric& M) {
	const double nrm[3] = { f.normal.x, f.normal.y, f.normal.z }, e1[3] = { f.e1.x, f.e1.y, f.e1.z }, e2[3] = { f.e2.x, f.e2.y, f.e2.z };
	// bending unknown = T x (12 unknowns);  strains [e_x, e_y, g_xy] = B x (12 unknowns), constant
	double T[6][12] = {}, B[3][12] = {};
	const auto& c = f.corner;
	const double area2 = c[1].x * c[2].y;
	for (std::size_t i = 0; i < 3; ++i) {
		const Point &p = c[(i + 1) % 3], &q = c[(i + 2) % 3];
		const double Nx = (p.y - q.y) / area2, Ny = (q.x - p.x) / area2;  // slopes of corner i's linear function
		for (std::size_t r = 0; r < 3; ++r) {
			T[i][3 * i + r] = nrm[r];
			B[0][3 * i + r] = Nx * e1[r];
			B[1][3 * i + r] = Ny * e2[r];
			B[2][3 * i + r] = Ny * e1[r] + Nx * e2[r];
		}
		T[3 + i][9 + i] = 1.0;
	}
	for (std::size_t i = 0; i < 12; ++i) {
		const long qi = eq[i < 9 ? dof[i / 3] + i % 3 : dof[i - 6]];
		if (qi < 0) continue;
		for (std::size_t j = 0; j <= i; ++j) {
			const long qj = eq[j < 9 ? dof[j / 3] + j % 3 : dof[j - 6]];
			if (qj < 0) continue;
			const std::size_t bi = i < 9 ? i / 3 : i - 6, bj = j < 9 ? j / 3 : j - 6;  // the one bending unknown each feeds
			double k = T[bi][i] * Ke[bi][bj] * T[bj][j], m = T[bi][i] * Me[bi][bj] * T[bj][j];
			for (std::size_t r = 0; r < 3; ++r) for (std::size_t s = 0; s < 3; ++s) k += B[r][i] * S[3 * r + s] * B[s][j];
			if (i < 9) m += Mt[bi][bj] * (e1[i % 3] * e1[j % 3] + e2[i % 3] * e2[j % 3]);  // (j <= i: a corner too)
			K.add(std::size_t(qi), std::size_t(qj), k);
			M.add(std::size_t(qi), std::size_t(qj), m);
		}
	}
}
}

ModalModel modal_model(const Plate& pl, double omega_max, double eta, bool keep_rigid) {
	require(static_cast<bool>(pl.thickness), "fem::Plate: needs a thickness");
	check_material(pl.material);
	check_common(omega_max, eta, pl.supports, pl.masses);
	check_mesh(pl.mesh);
	auto d = std::make_shared<Model2D>();
	d->mesh = pl.mesh;
	const Mesh& msh = d->mesh;
	const std::size_t nn = msh.nodes.size();
	Edges edges;
	for (const auto& t : msh.triangles) for (int k = 0; k < 3; ++k) edges.of(t[k], t[(k + 1) % 3]);
	const bool curved = static_cast<bool>(pl.surface);
	const std::size_t comps = curved ? 3 : 1;  // displacements per node
	const std::size_t ne = comps * nn;         // the edges' slopes follow the nodes' displacements
	const std::size_t ndof = ne + edges.list.size();
	std::vector<Point> place;                  // the nodes in space
	if (curved) for (const Point& p : msh.nodes) place.push_back(pl.surface(p));

	std::vector<char> held(ndof, 0);
	const auto bc = loop_edges(pl.edges, msh);
	for (std::size_t k = 0; k < msh.boundary_edges.size(); ++k) {
		const Edge c = bc[std::size_t(msh.edge_loop[k])];
		const auto& e = msh.boundary_edges[k];
		if (c != Edge::Free) for (std::size_t i = 0; i < comps; ++i) held[comps * e[0] + i] = held[comps * e[1] + i] = 1;
		if (c == Edge::Clamped) held[ne + edges.of(e[0], e[1])] = 1;
	}
	for (const auto& sp : pl.supports)
		if (std::isinf(sp.stiffness)) for (std::size_t i = 0; i < comps; ++i) held[comps * node_at(msh, sp.at) + i] = 1;
	d->eq.assign(ndof, -1);
	long neq = 0;
	for (std::size_t i = 0; i < ndof; ++i) if (!held[i]) d->eq[i] = neq++;

	SparseSymmetric K{ std::size_t(neq) }, M{ std::size_t(neq) };
	for (const auto& t : msh.triangles) {
		Quad6 e;
		const Point &A0 = msh.nodes[t[0]], &B0 = msh.nodes[t[1]], &C0 = msh.nodes[t[2]];  // on the map
		PlateMaterial mt = pl.material;
		std::array<Point, 3> v{ A0, B0, C0 };  // in the triangle's own plane
		if (curved) {
			const Facet f = make_facet(place[t[0]], place[t[1]], place[t[2]]);
			v = f.corner;
			// the grain is drawn on the map: carry its direction to the facet
			const double det = (B0.x - A0.x) * (C0.y - A0.y) - (C0.x - A0.x) * (B0.y - A0.y), gx = std::cos(mt.angle), gy = std::sin(mt.angle);
			const double r = (gx * (C0.y - A0.y) - gy * (C0.x - A0.x)) / det, s = (gy * (B0.x - A0.x) - gx * (B0.y - A0.y)) / det;
			mt.angle = std::atan2(s * v[2].y, r * v[1].x + s * v[2].x);
			d->facets.push_back(f);
		}
		const Point &a = v[0], &b = v[1], &c = v[2];
		e.xc = (a.x + b.x + c.x) / 3; e.yc = (a.y + b.y + c.y) / 3;
		e.s = std::sqrt(std::abs((b.x - a.x) * (c.y - a.y) - (c.x - a.x) * (b.y - a.y)));
		double F[6][6];
		for (std::size_t i = 0; i < 3; ++i) Quad6::mono((v[i].x - e.xc) / e.s, (v[i].y - e.yc) / e.s, F[i]);
		for (std::size_t k = 0; k < 3; ++k) {
			// slope across edge (t[k], t[k+1]) at its midpoint, along the edge's global normal
			std::size_t g0 = k, g1 = (k + 1) % 3;
			if (t[g0] > t[g1]) std::swap(g0, g1);
			const Point &p0 = v[g0], &p1 = v[g1];
			const double L = std::hypot(p1.x - p0.x, p1.y - p0.y), tx = (p1.x - p0.x) / L, ty = (p1.y - p0.y) / L;
			const double nx = ty, ny = -tx;
			const double u = (0.5 * (p0.x + p1.x) - e.xc) / e.s, w = (0.5 * (p0.y + p1.y) - e.yc) / e.s;
			const double row[6] = { 0, nx, ny, 2 * u * nx, w * nx + u * ny, 2 * w * ny };
			for (int j = 0; j < 6; ++j) F[3 + k][j] = row[j] / e.s;
		}
		e.invert(F);
		e.dof = { comps * t[0], comps * t[1], comps * t[2], ne + edges.of(t[0], t[1]), ne + edges.of(t[1], t[2]), ne + edges.of(t[2], t[0]) };
		const double A = 0.5 * e.s * e.s;
		double B[3][6];
		e.curvature(B);
		std::array<double, 9> Dint{}, Sint{};  // bending and stretching stiffness, integrated
		double Me[6][6] = {}, Mt[3][3] = {};   // mass moving across the triangle, and along it
		for (const auto& q : triangle_rule()) {
			const Point p{ q.l1 * a.x + q.l2 * b.x + q.l3 * c.x, q.l1 * a.y + q.l2 * b.y + q.l3 * c.y, 0 };
			const double h = pl.thickness({ q.l1 * A0.x + q.l2 * B0.x + q.l3 * C0.x, q.l1 * A0.y + q.l2 * B0.y + q.l3 * C0.y, 0 });
			require(positive(h), "fem::Plate: thickness must be > 0 everywhere");
			const auto D = mt.bending(h);
			for (std::size_t i = 0; i < 9; ++i) { Dint[i] += q.w * A * D[i]; Sint[i] += q.w * A * D[i] * 12.0 / (h * h); }
			double N[6];
			e.shape(p, N);
			const double wm = q.w * A * pl.material.density * h;
			for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) Me[i][j] += wm * N[i] * N[j];
			const double l[3] = { q.l1, q.l2, q.l3 };
			for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) Mt[i][j] += wm * l[i] * l[j];
		}
		double Ke[6][6] = {};
		for (int i = 0; i < 6; ++i)
			for (int j = 0; j < 6; ++j)
				for (int r = 0; r < 3; ++r)
					for (int s = 0; s < 3; ++s) Ke[i][j] += B[r][i] * Dint[std::size_t(3 * r + s)] * B[s][j];
		if (curved) add_facet(d->facets.back(), e.dof, d->eq, Ke, Me, Sint, Mt, K, M);
		else
			for (int i = 0; i < 6; ++i) {
				const long qi = d->eq[e.dof[i]];
				if (qi < 0) continue;
				for (int j = 0; j <= i; ++j) {
					const long qj = d->eq[e.dof[j]];
					if (qj < 0) continue;
					K.add(std::size_t(qi), std::size_t(qj), Ke[i][j]);
					M.add(std::size_t(qi), std::size_t(qj), Me[i][j]);
				}
			}
		d->el.push_back(e);
	}
	for (const auto& sp : pl.supports)
		if (!std::isinf(sp.stiffness))
			for (std::size_t i = 0; i < comps; ++i) { const long q = d->eq[comps * node_at(msh, sp.at) + i]; if (q >= 0) K.add(std::size_t(q), std::size_t(q), sp.stiffness); }
	for (const auto& pm : pl.masses)
		for (std::size_t i = 0; i < comps; ++i) { const long q = d->eq[comps * node_at(msh, pm.at) + i]; if (q >= 0) M.add(std::size_t(q), std::size_t(q), pm.mass); }
	return package2d(d, K, M, omega_max, eta, keep_rigid, comps);
}

// ---- Shell of revolution: cubic elements along the profile ------------------------------------------
//
// Unknowns: u, v, w and their slopes d/dr at each element end (Hermite cubics). With s the length along the
// profile, ' = d/ds, k the profile's curvature, R the distance from the axis, N the radial part of the
// unit normal (-z', R'), and cos / sin (n t) taken out:
//     stretching    e_s = u' - k w,   e_t = (R' u + n v + N w) / R,   g = v' - (n u + R' v) / R
//     turning       b_s = w' + k u,   b_t = -(n w + N v) / R
//     curvature     k_s = -b_s',      k_t = -(n b_t + R' b_s) / R,
//                   k_st = -(b_t' - (n b_s + R' b_t) / R) + (N / R + k) (v' + (R' v + n u) / R) / 2
// (the last term is Sanders': without it a rigid tilt would count as twisting).

namespace {
struct Profile {  // the wall at one point: derivatives with respect to s, and ds/dr
	double R, dR, N, dN, k, dk, speed, dspeed;
};
Profile profile_at(const RoundShell& sh, double r) {
	const double d = 1e-3 * (sh.outer - sh.inner);
	double R[5], Z[5];
	for (int i = 0; i < 5; ++i) { const Point p = sh.profile(r + (i - 2) * d); R[i] = p.x; Z[i] = p.z; }
	auto curvature = [&](int i) {  // from three points round i
		const double r1 = (R[i + 1] - R[i - 1]) / (2 * d), z1 = (Z[i + 1] - Z[i - 1]) / (2 * d);
		const double r2 = (R[i + 1] - 2 * R[i] + R[i - 1]) / (d * d), z2 = (Z[i + 1] - 2 * Z[i] + Z[i - 1]) / (d * d);
		const double sp = std::hypot(r1, z1);
		return (r1 * z2 - z1 * r2) / (sp * sp * sp);
	};
	const double r1 = (R[3] - R[1]) / (2 * d), z1 = (Z[3] - Z[1]) / (2 * d);
	const double r2 = (R[3] - 2 * R[2] + R[1]) / (d * d), z2 = (Z[3] - 2 * Z[2] + Z[1]) / (d * d);
	Profile p;
	p.speed = std::hypot(r1, z1);
	require(positive(p.speed) && positive(R[2]), "fem::RoundShell: the profile must be finite, moving, and off the axis");
	p.dspeed = (r1 * r2 + z1 * z2) / p.speed;  // d(speed)/dr
	p.R = R[2];
	p.dR = r1 / p.speed;
	p.N = -z1 / p.speed;
	p.k = curvature(2);
	p.dN = -p.k * p.dR;
	p.dk = (curvature(3) - curvature(1)) / (2 * d) / p.speed;
	return p;
}
}

std::vector<RoundMode> round_modes(const RoundShell& sh, double omega_max) {
	require(positive(sh.inner) && sh.outer > sh.inner && std::isfinite(sh.outer), "fem::RoundShell: need 0 < inner < outer");
	require(static_cast<bool>(sh.profile) && static_cast<bool>(sh.thickness), "fem::RoundShell: needs a profile and a thickness");
	check_material(sh.material);
	check_common(omega_max, 0.0, {}, {});
	const double E = sh.material.Ex, nu = sh.material.nu_xy, rho = sh.material.density;
	require(sh.material.Ey == E && std::abs(sh.material.Gxy * 2.0 * (1.0 + nu) - E) < 1e-9 * E, "fem::RoundShell: the material must be isotropic");

	double length = 0.0, thinnest = 1e300, widest = 0.0;
	for (int i = 0; i < 200; ++i) {
		const double r = sh.inner + (i + 0.5) / 200.0 * (sh.outer - sh.inner), h = sh.thickness(r);
		require(positive(h), "fem::RoundShell: thickness must be > 0 everywhere");
		const Profile p = profile_at(sh, r);
		length += p.speed * (sh.outer - sh.inner) / 200.0;
		thinnest = std::min(thinnest, h);
		widest = std::max(widest, p.R);
	}
	const double bend = thinnest * std::sqrt(E / (12.0 * (1.0 - nu * nu) * rho));  // flat plate: w = bend k^2
	std::size_t ne = sh.elements;  // 10 to a bending wavelength at omega_max, at least 60
	if (ne == 0) ne = std::max<std::size_t>(60, std::size_t(std::ceil(10.0 * length * std::sqrt(omega_max / bend) / (2 * PI))));
	const double step = (sh.outer - sh.inner) / double(ne);

	// what does not depend on n, at 4 Gauss points per element
	struct Station { Profile p; double h, weight, H[4], H1[4], H2[4]; };  // H: value, slope at each end; d/ds, d2/ds2
	std::vector<double> g, gw;
	gauss_legendre_nodes(4, g, gw);
	std::vector<Station> stations;
	for (std::size_t e = 0; e < ne; ++e)
		for (std::size_t i = 0; i < g.size(); ++i) {
			const double x = 0.5 * (g[i] + 1.0), r = sh.inner + (double(e) + x) * step;
			Station s;
			s.p = profile_at(sh, r);
			s.h = sh.thickness(r);
			require(positive(s.h), "fem::RoundShell: thickness must be > 0 everywhere");
			s.weight = 0.5 * gw[i] * step * s.p.speed * s.p.R;
			const double H[4] = { 1 - 3 * x * x + 2 * x * x * x, step * (x - 2 * x * x + x * x * x), 3 * x * x - 2 * x * x * x, step * (x * x * x - x * x) };
			const double D[4] = { (6 * x * x - 6 * x) / step, 1 - 4 * x + 3 * x * x, (6 * x - 6 * x * x) / step, 3 * x * x - 2 * x };
			const double DD[4] = { (12 * x - 6) / (step * step), (6 * x - 4) / step, (6 - 12 * x) / (step * step), (6 * x - 2) / step };
			for (int j = 0; j < 4; ++j) {
				const double sp = s.p.speed;
				s.H[j] = H[j];
				s.H1[j] = D[j] / sp;
				s.H2[j] = DD[j] / (sp * sp) - D[j] * s.p.dspeed / (sp * sp * sp);
			}
			stations.push_back(s);
		}

	std::vector<RoundMode> out;
	for (std::size_t waves = 0;; ++waves) {
		const double n = double(waves);
		// unknown 6 i + 2 c + d: end i, component c (u, v, w), d = 0 value, 1 slope
		std::vector<char> held(6 * (ne + 1), 0);
		auto hold = [&](Edge edge, std::size_t i) {
			if (edge != Edge::Free) held[6 * i] = held[6 * i + 2] = held[6 * i + 4] = 1;
			if (edge == Edge::Clamped) held[6 * i + 5] = 1;
		};
		hold(sh.inner_edge, 0);
		hold(sh.outer_edge, ne);
		if (waves == 0) for (std::size_t i = 0; i <= ne; ++i) held[6 * i + 2] = held[6 * i + 3] = 1;  // no twisting
		std::vector<long> eq(held.size(), -1);
		long neq = 0;
		for (std::size_t i = 0; i < held.size(); ++i) if (!held[i]) eq[i] = neq++;
		SparseSymmetric K{ std::size_t(neq) }, M{ std::size_t(neq) };
		const double round = waves == 0 ? 2.0 * PI : PI;  // integral of cos^2 (n t)
		for (std::size_t e = 0; e < ne; ++e) {
			double Ke[12][12] = {}, Me[12][12] = {};
			for (std::size_t q = 0; q < g.size(); ++q) {
				const Station& s = stations[e * g.size() + q];
				const Profile& p = s.p;
				const double R = p.R;
				double B[6][12] = {};  // e_s, e_t, g, k_s, k_t, k_st
				for (std::size_t j = 0; j < 4; ++j) {
					const std::size_t U = (j / 2) * 6 + j % 2, V = U + 2, W = U + 4;
					const double H = s.H[j], H1 = s.H1[j], H2 = s.H2[j], mix = 0.5 * (p.N / R + p.k);
					B[0][U] = H1;               B[0][W] = -p.k * H;
					B[1][U] = p.dR / R * H;     B[1][V] = n / R * H;            B[1][W] = p.N / R * H;
					B[2][U] = -n / R * H;       B[2][V] = H1 - p.dR / R * H;
					const double bsU = p.k * H, bsW = H1, btV = -p.N / R * H, btW = -n / R * H;
					const double dbsU = p.k * H1 + p.dk * H, dbsW = H2;
					const double dbtV = -p.N / R * H1 - (p.dN / R - p.N * p.dR / (R * R)) * H, dbtW = -n / R * H1 + n * p.dR / (R * R) * H;
					B[3][U] = -dbsU;            B[3][W] = -dbsW;
					B[4][U] = -p.dR / R * bsU;  B[4][V] = -n / R * btV;         B[4][W] = -(n * btW + p.dR * bsW) / R;
					B[5][U] = n / R * bsU + mix * n / R * H;
					B[5][V] = -dbtV + p.dR / R * btV + mix * (H1 + p.dR / R * H);
					B[5][W] = -dbtW + (n * bsW + p.dR * btW) / R;
				}
				const double C = round * s.weight * E * s.h / (1.0 - nu * nu), D = C * s.h * s.h / 12.0, m = round * s.weight * rho * s.h;
				for (std::size_t i = 0; i < 12; ++i)
					for (std::size_t j = 0; j <= i; ++j) {
						auto energy = [&](int a) {
							return B[a][i] * B[a][j] + B[a + 1][i] * B[a + 1][j] + nu * (B[a][i] * B[a + 1][j] + B[a + 1][i] * B[a][j])
							       + 0.5 * (1.0 - nu) * B[a + 2][i] * B[a + 2][j];
						};
						Ke[i][j] += C * energy(0) + D * energy(3);
						if ((i % 6) / 2 == (j % 6) / 2) Me[i][j] += m * s.H[2 * (i / 6) + i % 2] * s.H[2 * (j / 6) + j % 2];
					}
			}
			for (std::size_t i = 0; i < 12; ++i)
				for (std::size_t j = 0; j <= i; ++j) {
					const long a = eq[6 * e + i], b = eq[6 * e + j];
					if (a < 0 || b < 0) continue;
					K.add(std::size_t(a), std::size_t(b), Ke[i][j]);
					M.add(std::size_t(a), std::size_t(b), Me[i][j]);
				}
		}
		const Solved s = solve_modes(K, M, omega_max, false);
		for (std::size_t k = 0; k < s.w.size(); ++k) {
			auto x = [&](std::size_t i) { return eq[i] < 0 ? 0.0 : s.v[k][std::size_t(eq[i])]; };
			double big = 0.0;
			for (std::size_t i = 0; i <= ne; ++i) big = std::max({ big, std::hypot(x(6 * i), x(6 * i + 4)), std::abs(x(6 * i + 2)) });
			RoundMode md{ waves, s.w[k], 1.0 / (big * big), sh.inner, step, {}, {} };
			for (std::size_t i = 0; i <= ne; ++i) { md.value.push_back(x(6 * i + 4) / big); md.slope.push_back(x(6 * i + 5) / big); }
			out.push_back(std::move(md));
		}
		// Curvature lets a few waves cost more than many, so an empty n does not end the search by itself:
		// go on until bending alone, at half its real strength, puts n waves above omega_max
		if (s.w.empty() && waves >= 2 && 0.5 * bend * (n * n - 1.0) / (widest * widest) > omega_max) break;
	}
	std::sort(out.begin(), out.end(), [](const RoundMode& a, const RoundMode& b) { return a.omega < b.omega; });
	return out;
}

double RoundMode::deflection(double r) const {
	const double x = (r - inner) / step, last = double(value.size() - 1);
	if (!(x >= -1e-9 && x <= last + 1e-9)) return 0.0;
	const std::size_t i = std::min(std::size_t(std::max(x, 0.0)), value.size() - 2);
	const double t = x - double(i);
	return value[i] * (1 - 3 * t * t + 2 * t * t * t) + slope[i] * step * (t - 2 * t * t + t * t * t)
	       + value[i + 1] * (3 * t * t - 2 * t * t * t) + slope[i + 1] * step * (t * t * t - t * t);
}

ModalModel modal_model(const std::vector<RoundMode>& modes, double eta) {
	require(eta >= 0.0 && std::isfinite(eta), "fem: loss factor must be >= 0");
	struct Part { std::shared_ptr<const std::vector<RoundMode>> modes; std::vector<std::pair<std::size_t, bool>> which; };  // (mode, sin partner)
	auto part = std::make_shared<Part>();
	part->modes = std::make_shared<const std::vector<RoundMode>>(modes);
	std::vector<double> w, a, m;
	for (std::size_t k = 0; k < modes.size(); ++k)
		for (bool sine : { false, true }) {
			if (sine && modes[k].waves == 0) continue;
			part->which.push_back({ k, sine });
			w.push_back(modes[k].omega);
			a.push_back(0.5 * eta * modes[k].omega);
			m.push_back(modes[k].modal_mass);
		}
	return ModalModel(std::move(w), std::move(a), std::move(m), [part](std::size_t i, const Point& p) {
		const auto [k, sine] = part->which[i];
		const RoundMode& md = (*part->modes)[k];
		const double turn = double(md.waves) * std::atan2(p.y, p.x);
		return md.deflection(std::hypot(p.x, p.y)) * (sine ? std::sin(turn) : std::cos(turn));
	});
}

// ---- Beam: 3-node Timoshenko elements --------------------------------------------------------------
//
// Deflection w and section rotation psi, both quadratic along each element. Energies:
//     bending  1/2 EI psi'^2  (3-point Gauss),   shear  1/2 kappa G A (w' - psi)^2  (2-point Gauss: the
//     reduced rule that keeps thin beams from locking),   kinetic  1/2 (rho A w'^2 + rho I psi'^2).

namespace {
struct BeamData {
	std::vector<double> x;                 // node positions (2 per element + 1)
	std::vector<long> eq;                  // dof (2 per node: w, psi) -> equation
	std::vector<std::vector<double>> u;
	std::shared_ptr<linalg::Factorization> K;
	ColumnCache columns;                   // static deflections per loaded equation (see Model2D)
	// quadratic weights of the three nodes of the element holding position p
	bool weights(double p, std::size_t& first, double N[3]) const {
		const double L = x.back();
		if (p < -1e-12 * L || p > L * (1 + 1e-12)) return false;
		const std::size_t ne = (x.size() - 1) / 2;
		std::size_t e = std::size_t(std::upper_bound(x.begin(), x.end(), p) - x.begin());
		e = (e == 0) ? 0 : (e - 1) / 2;
		if (e >= ne) e = ne - 1;
		first = 2 * e;
		const double a = x[first], b = x[first + 2], xi = 2.0 * (p - a) / (b - a) - 1.0;
		N[0] = 0.5 * xi * (xi - 1.0); N[1] = 1.0 - xi * xi; N[2] = 0.5 * xi * (xi + 1.0);
		return true;
	}
	double value_at(const Vector& v, std::size_t f, const double N[3]) const {
		double s = 0.0;
		for (int i = 0; i < 3; ++i) { const long q = eq[2 * (f + std::size_t(i))]; if (q >= 0) s += N[i] * v[std::size_t(q)]; }
		return s;
	}
	double value(const Vector& v, double p) const {
		std::size_t f;
		double N[3];
		if (!weights(p, f, N)) return 0.0;
		return value_at(v, f, N);
	}
	// G(p, q) = sum_i N_i(q) [K^-1 e_i](p), over the deflection equations of q's element
	double compliance(double p, double q) const {
		std::size_t fp, fq;
		double Np[3], Nq[3];
		if (!weights(p, fp, Np) || !weights(q, fq, Nq)) return 0.0;
		double s = 0.0;
		for (int i = 0; i < 3; ++i) {
			const long k = eq[2 * (fq + std::size_t(i))];
			if (k < 0 || std::abs(Nq[i]) < 1e-12) continue;
			s += Nq[i] * value_at(*columns.column(k, *K), fp, Np);
		}
		return s;
	}
};
}

ModalModel modal_model(const Beam& bm, double omega_max, double eta, bool keep_rigid) {
	require(positive(bm.length), "fem::Beam: length must be > 0");
	require(static_cast<bool>(bm.section), "fem::Beam: needs a section");
	require(positive(bm.E) && positive(bm.G), "fem::Beam: moduli E and G must be > 0");
	require(positive(bm.density), "fem::Beam: density must be > 0");
	check_common(omega_max, eta, bm.supports, bm.masses);
	auto check_section = [](const Section& s) {
		require(positive(s.area) && positive(s.inertia) && positive(s.shear_factor), "fem::Beam: section area, inertia and shear factor must be > 0 everywhere");
	};
	const double L = bm.length;
	std::size_t ne = bm.elements;
	if (ne == 0) {  // ~20 elements per bending wavelength at omega_max (thinnest section), at least 60
		double kmax = 0.0;
		for (int i = 0; i <= 20; ++i) {
			const Section s = bm.section(L * i / 20.0);
			check_section(s);
			kmax = std::max(kmax, std::pow(bm.density * s.area * omega_max * omega_max / (bm.E * s.inertia), 0.25));
		}
		ne = std::max<std::size_t>(60, std::size_t(std::ceil(L * kmax / (2 * PI) * 20.0)));
	}
	// element ends: uniform, plus every support and mass position
	std::vector<double> ends;
	for (std::size_t i = 0; i <= ne; ++i) ends.push_back(L * double(i) / double(ne));
	for (const auto& s : bm.supports) ends.push_back(s.at.x);
	for (const auto& m : bm.masses) ends.push_back(m.at.x);
	std::sort(ends.begin(), ends.end());
	std::vector<double> e2;
	for (double v : ends) {
		if (v < -1e-12 * L || v > L * (1 + 1e-12)) throw std::invalid_argument("fem::Beam: support or mass outside the beam");
		if (e2.empty() || v - e2.back() > 1e-3 * L / double(ne)) e2.push_back(std::clamp(v, 0.0, L));
		else if (v == L) e2.back() = L;
	}
	auto d = std::make_shared<BeamData>();
	for (std::size_t i = 0; i + 1 < e2.size(); ++i) { d->x.push_back(e2[i]); d->x.push_back(0.5 * (e2[i] + e2[i + 1])); }
	d->x.push_back(e2.back());
	const std::size_t nn = d->x.size(), nel = (nn - 1) / 2;
	auto node_of = [&](double p) {
		std::size_t best = 0;
		for (std::size_t i = 0; i < nn; i += 2) if (std::abs(d->x[i] - p) < std::abs(d->x[best] - p)) best = i;
		return best;
	};
	std::vector<char> held(2 * nn, 0);
	using BC = bars::BoundaryConditions;
	auto apply = [&](BC c, std::size_t node) {
		if (c == BC::Clamped || c == BC::Hinged) held[2 * node] = 1;
		if (c == BC::Clamped || c == BC::Sliding) held[2 * node + 1] = 1;
	};
	apply(bm.left, 0);
	apply(bm.right, nn - 1);
	for (const auto& s : bm.supports) if (std::isinf(s.stiffness)) held[2 * node_of(s.at.x)] = 1;
	d->eq.assign(2 * nn, -1);
	long neq = 0;
	for (std::size_t i = 0; i < 2 * nn; ++i) if (!held[i]) d->eq[i] = neq++;

	SparseSymmetric K{ std::size_t(neq) }, M{ std::size_t(neq) };
	std::vector<double> g3, w3, g2, w2;
	gauss_legendre_nodes(3, g3, w3);
	gauss_legendre_nodes(2, g2, w2);
	for (std::size_t e = 0; e < nel; ++e) {
		const std::size_t f = 2 * e;
		const double a = d->x[f], b = d->x[f + 2], Le = b - a, J = Le / 2.0;
		double Ke[6][6] = {}, Me[6][6] = {};  // order: w0 psi0 w1 psi1 w2 psi2
		auto shp = [&](double xi, double N[3], double dN[3]) {
			N[0] = 0.5 * xi * (xi - 1); N[1] = 1 - xi * xi; N[2] = 0.5 * xi * (xi + 1);
			dN[0] = (xi - 0.5) / J; dN[1] = -2 * xi / J; dN[2] = (xi + 0.5) / J;
		};
		for (std::size_t g = 0; g < g3.size(); ++g) {
			double N[3], dN[3];
			shp(g3[g], N, dN);
			const double xg = a + J * (g3[g] + 1.0);
			const Section s = bm.section(xg);
			check_section(s);
			const double wb = w3[g] * J;
			for (int i = 0; i < 3; ++i)
				for (int j = 0; j < 3; ++j) {
					Ke[2 * i + 1][2 * j + 1] += wb * bm.E * s.inertia * dN[i] * dN[j];
					Me[2 * i][2 * j] += wb * bm.density * s.area * N[i] * N[j];
					Me[2 * i + 1][2 * j + 1] += wb * bm.density * s.inertia * N[i] * N[j];
				}
		}
		for (std::size_t g = 0; g < g2.size(); ++g) {
			double N[3], dN[3];
			shp(g2[g], N, dN);
			const Section s = bm.section(a + J * (g2[g] + 1.0));
			check_section(s);
			const double ws = w2[g] * J * s.shear_factor * bm.G * s.area;
			double Bv[6];  // gamma = w' - psi
			for (int i = 0; i < 3; ++i) { Bv[2 * i] = dN[i]; Bv[2 * i + 1] = -N[i]; }
			for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) Ke[i][j] += ws * Bv[i] * Bv[j];
		}
		for (int i = 0; i < 6; ++i) {
			const long qi = d->eq[2 * f + std::size_t(i)];
			if (qi < 0) continue;
			for (int j = 0; j <= i; ++j) {
				const long qj = d->eq[2 * f + std::size_t(j)];
				if (qj < 0) continue;
				K.add(std::size_t(qi), std::size_t(qj), Ke[i][j]);
				M.add(std::size_t(qi), std::size_t(qj), Me[i][j]);
			}
		}
	}
	for (const auto& s : bm.supports)
		if (!std::isinf(s.stiffness)) { const long q = d->eq[2 * node_of(s.at.x)]; if (q >= 0) K.add(std::size_t(q), std::size_t(q), s.stiffness); }
	for (const auto& m : bm.masses) { const long q = d->eq[2 * node_of(m.at.x)]; if (q >= 0) M.add(std::size_t(q), std::size_t(q), m.mass); }

	Solved s = solve_modes(K, M, omega_max, keep_rigid);
	std::vector<double> w, al, mass;
	for (std::size_t k = 0; k < s.w.size(); ++k) {
		double big = 0.0;
		for (std::size_t i = 0; i < nn; ++i) { const long q = d->eq[2 * i]; if (q >= 0) big = std::max(big, std::abs(s.v[k][std::size_t(q)])); }
		if (!(big > 0.0)) big = 1.0;
		for (double& v : s.v[k]) v /= big;
		w.push_back(s.w[k]);
		al.push_back(0.5 * eta * s.w[k]);
		mass.push_back(1.0 / (big * big));
	}
	d->u = std::move(s.v);
	ModalModel model(std::move(w), std::move(al), std::move(mass), [d](std::size_t n, const Point& p) { return d->value(d->u[n], p.x); });
	if (!s.rigid) {
		d->K = std::make_shared<linalg::Factorization>(K);
		model.set_static_compliance([d](const Point& p, const Point& q) { return d->compliance(p.x, q.x); });
	}
	return model;
}

// ---- Radiation from a flat mesh ------------------------------------------------------------------

BaffledMesh::BaffledMesh(const ModalModel& model, const Mesh& mesh, Point origin, Air air_)
	: count(model.count()), air(air_) {
	// 6-point degree-4 rule (Dunavant) per triangle
	static const double R[6][4] = {
		{ 0.445948490915965, 0.445948490915965, 0.108103018168070, 0.223381589678011 },
		{ 0.445948490915965, 0.108103018168070, 0.445948490915965, 0.223381589678011 },
		{ 0.108103018168070, 0.445948490915965, 0.445948490915965, 0.223381589678011 },
		{ 0.091576213509771, 0.091576213509771, 0.816847572980459, 0.109951743655322 },
		{ 0.091576213509771, 0.816847572980459, 0.091576213509771, 0.109951743655322 },
		{ 0.816847572980459, 0.091576213509771, 0.091576213509771, 0.109951743655322 } };
	std::vector<Point> local;
	double A = 0, cx = 0, cy = 0;
	for (const auto& t : mesh.triangles) {
		const Point &a = mesh.nodes[t[0]], &b = mesh.nodes[t[1]], &c = mesh.nodes[t[2]];
		const double area = 0.5 * std::abs((b.x - a.x) * (c.y - a.y) - (c.x - a.x) * (b.y - a.y));
		for (const auto& r : R) {
			const Point p{ r[0] * a.x + r[1] * b.x + r[2] * c.x, r[0] * a.y + r[1] * b.y + r[2] * c.y, 0.0 };
			local.push_back(p);
			wts.push_back(r[3] * area);
			pts.push_back({ origin.x + p.x, origin.y + p.y, origin.z });
		}
		A += area;
		cx += area * (a.x + b.x + c.x) / 3;
		cy += area * (a.y + b.y + c.y) / 3;
	}
	ref = { origin.x + cx / A, origin.y + cy / A, origin.z };
	phi.assign(count, std::vector<double>(local.size()));
	for (std::size_t n = 0; n < count; ++n)
		for (std::size_t i = 0; i < local.size(); ++i) phi[n][i] = model.shape(n, local[i]);
}

// p(x) = j w rho / (2 pi) * sum phi_i e^{-jkR} / R dS_i   (twice the free-space source: the baffle)
void BaffledMesh::field(std::size_t n, double w, const Point& x, acoustics::Complex& p, std::array<acoustics::Complex, 3>& grad) const {
	using C = acoustics::Complex;
	if (!(x.z > ref.z)) throw std::invalid_argument("BaffledMesh: listening point must be in front of the baffle");
	const double k = w / air.get_c();
	C sp = 0.0, gx = 0.0, gy = 0.0, gz = 0.0;
	for (std::size_t i = 0; i < pts.size(); ++i) {
		const double dx = x.x - pts[i].x, dy = x.y - pts[i].y, dz = x.z - pts[i].z;
		const double R = std::sqrt(dx * dx + dy * dy + dz * dz);
		const C g = std::polar(1.0, -k * R) / R * (phi[n][i] * wts[i]);
		sp += g;
		const C dg = -g * C(1.0, k * R) / (R * R);  // d/dR (e^{-jkR}/R) / R
		gx += dg * dx; gy += dg * dy; gz += dg * dz;
	}
	const C f = C(0.0, w * air.get_rho() / (2.0 * PI));
	p = f * sp;
	grad = { f * gx, f * gy, f * gz };
}

acoustics::Complex far_field(const RoundShell& shell, const RoundMode& mode, double from_axis, const Air& air) {
	std::vector<double> x, wx;
	gauss_legendre_nodes(160, x, wx);
	const double k = mode.omega / air.get_c(), sin_a = std::sin(from_axis), cos_a = std::cos(from_axis), half = 0.5 * (shell.outer - shell.inner);
	acoustics::Complex sum = 0.0;
	for (std::size_t i = 0; i < x.size(); ++i) {
		const double r = shell.inner + (x[i] + 1.0) * half;
		sum += wx[i] * half * r * mode.deflection(r) * special::bessel(double(mode.waves), k * r * sin_a) * std::polar(1.0, k * cos_a * shell.profile(r).z);
	}
	const acoustics::Complex turn[4] = { 1.0, { 0, 1 }, -1.0, { 0, -1 } };
	return sum * acoustics::Complex(0.0, mode.omega * air.get_rho()) * turn[mode.waves % 4];
}

} // namespace audphys::fem
