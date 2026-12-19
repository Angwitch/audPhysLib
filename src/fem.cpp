#include "audphys/fem.hpp"
#include "audphys/sparse.hpp"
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

// Shared data behind a finite-element ModalModel (shapes, compliance)
struct Model2D {
	Mesh mesh;
	std::vector<Quad6> el;
	std::vector<long> eq;                 // dof -> equation, -1 if held
	std::vector<std::vector<double>> u;   // per mode: value of every equation
	std::shared_ptr<linalg::Factorization> K;
	ColumnCache columns;

	bool weights(const Point& p, std::size_t& e, double N[6]) const {
		std::size_t t;
		std::array<double, 3> b;
		if (!mesh.locate(p, t, b)) return false;
		e = t;
		el[t].shape(p, N);
		return true;
	}
	double value_at(const Vector& x, std::size_t e, const double N[6]) const {
		double s = 0.0;
		for (int i = 0; i < 6; ++i) { const long q = eq[el[e].dof[i]]; if (q >= 0) s += N[i] * x[std::size_t(q)]; }
		return s;
	}
	double value(const Vector& x, const Point& p) const {
		std::size_t e;
		double N[6];
		if (!weights(p, e, N)) return 0.0;
		return value_at(x, e, N);
	}
	double compliance(const Point& p, const Point& q) const {
		std::size_t ep, eq_;
		double Np[6], Nq[6];
		if (!weights(p, ep, Np) || !weights(q, eq_, Nq)) return 0.0;
		double s = 0.0;
		for (int i = 0; i < 6; ++i) {
			const long k = eq[el[eq_].dof[i]];
			if (k < 0 || std::abs(Nq[i]) < 1e-12) continue;  // at a node only that node's column is needed
			s += Nq[i] * value_at(*columns.column(k, *K), ep, Np);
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

ModalModel package2d(std::shared_ptr<Model2D> d, const SparseSymmetric& K, const SparseSymmetric& M, double omega_max,
                     double eta, bool keep_rigid, const std::vector<std::size_t>& node_dofs) {
	if (!(eta >= 0.0)) throw std::invalid_argument("fem: loss factor must be >= 0");
	Solved s = solve_modes(K, M, omega_max, keep_rigid);
	std::vector<double> w, a, m;
	for (std::size_t k = 0; k < s.w.size(); ++k) {
		// scale: largest deflection at a node = 1 (vectors arrive M-normalized: modal mass 1)
		double big = 0.0;
		for (std::size_t nd : node_dofs) { const long q = d->eq[nd]; if (q >= 0) big = std::max(big, std::abs(s.v[k][std::size_t(q)])); }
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
	std::vector<std::size_t> node_dofs(nn);
	for (std::size_t i = 0; i < nn; ++i) node_dofs[i] = i;
	return package2d(d, K, M, omega_max, eta, keep_rigid, node_dofs);
}

// ---- Plate: Morley triangles ---------------------------------------------------------------------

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
	const std::size_t ndof = nn + edges.list.size();

	std::vector<char> held(ndof, 0);
	const auto bc = loop_edges(pl.edges, msh);
	for (std::size_t k = 0; k < msh.boundary_edges.size(); ++k) {
		const Edge c = bc[std::size_t(msh.edge_loop[k])];
		const auto& e = msh.boundary_edges[k];
		if (c != Edge::Free) held[e[0]] = held[e[1]] = 1;
		if (c == Edge::Clamped) held[nn + edges.of(e[0], e[1])] = 1;
	}
	for (const auto& sp : pl.supports) if (std::isinf(sp.stiffness)) held[node_at(msh, sp.at)] = 1;
	d->eq.assign(ndof, -1);
	long neq = 0;
	for (std::size_t i = 0; i < ndof; ++i) if (!held[i]) d->eq[i] = neq++;

	SparseSymmetric K{ std::size_t(neq) }, M{ std::size_t(neq) };
	for (const auto& t : msh.triangles) {
		Quad6 e;
		const Point &a = msh.nodes[t[0]], &b = msh.nodes[t[1]], &c = msh.nodes[t[2]];
		e.xc = (a.x + b.x + c.x) / 3; e.yc = (a.y + b.y + c.y) / 3;
		e.s = std::sqrt(std::abs((b.x - a.x) * (c.y - a.y) - (c.x - a.x) * (b.y - a.y)));
		double F[6][6];
		const Point* v[3] = { &a, &b, &c };
		for (int i = 0; i < 3; ++i) Quad6::mono((v[i]->x - e.xc) / e.s, (v[i]->y - e.yc) / e.s, F[i]);
		for (int k = 0; k < 3; ++k) {
			// slope across edge (t[k], t[k+1]) at its midpoint, along the edge's global normal
			std::size_t g0 = t[k], g1 = t[(k + 1) % 3];
			if (g0 > g1) std::swap(g0, g1);
			const Point &p0 = msh.nodes[g0], &p1 = msh.nodes[g1];
			const double L = std::hypot(p1.x - p0.x, p1.y - p0.y), tx = (p1.x - p0.x) / L, ty = (p1.y - p0.y) / L;
			const double nx = ty, ny = -tx;
			const double u = (0.5 * (p0.x + p1.x) - e.xc) / e.s, w = (0.5 * (p0.y + p1.y) - e.yc) / e.s;
			const double row[6] = { 0, nx, ny, 2 * u * nx, w * nx + u * ny, 2 * w * ny };
			for (int j = 0; j < 6; ++j) F[3 + k][j] = row[j] / e.s;
		}
		e.invert(F);
		e.dof = { t[0], t[1], t[2], nn + edges.of(t[0], t[1]), nn + edges.of(t[1], t[2]), nn + edges.of(t[2], t[0]) };
		const double A = 0.5 * e.s * e.s;
		double B[3][6];
		e.curvature(B);
		std::array<double, 9> Dint{};
		double Me[6][6] = {};
		for (const auto& q : triangle_rule()) {
			const Point p{ q.l1 * a.x + q.l2 * b.x + q.l3 * c.x, q.l1 * a.y + q.l2 * b.y + q.l3 * c.y, 0 };
			const double h = pl.thickness(p);
			require(positive(h), "fem::Plate: thickness must be > 0 everywhere");
			const auto D = pl.material.bending(h);
			for (int i = 0; i < 9; ++i) Dint[std::size_t(i)] += q.w * A * D[std::size_t(i)];
			double N[6];
			e.shape(p, N);
			const double wm = q.w * A * pl.material.density * h;
			for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) Me[i][j] += wm * N[i] * N[j];
		}
		double Ke[6][6] = {};
		for (int i = 0; i < 6; ++i)
			for (int j = 0; j < 6; ++j)
				for (int r = 0; r < 3; ++r)
					for (int s = 0; s < 3; ++s) Ke[i][j] += B[r][i] * Dint[std::size_t(3 * r + s)] * B[s][j];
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
		if (!std::isinf(sp.stiffness)) { const long q = d->eq[node_at(msh, sp.at)]; if (q >= 0) K.add(std::size_t(q), std::size_t(q), sp.stiffness); }
	for (const auto& pm : pl.masses) { const long q = d->eq[node_at(msh, pm.at)]; if (q >= 0) M.add(std::size_t(q), std::size_t(q), pm.mass); }
	std::vector<std::size_t> node_dofs(nn);
	for (std::size_t i = 0; i < nn; ++i) node_dofs[i] = i;
	return package2d(d, K, M, omega_max, eta, keep_rigid, node_dofs);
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

} // namespace audphys::fem
