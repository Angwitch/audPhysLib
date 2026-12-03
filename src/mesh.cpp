// Triangulation of 2-D regions for the finite-element parts (fem.hpp).
//
// 1. Each boundary loop is cut into pieces of length ~h (polygon corners kept).
// 2. Interior points on a triangular lattice of spacing h, kept if they are inside the region and at
//    least 0.5 h from the boundary and from the extra nodes; jittered slightly so no four points are
//    exactly on one circle.
// 3. Delaunay triangulation of all points (Bowyer-Watson: insert points one by one, remove the
//    triangles whose circumcircle holds the new point, re-fill the hole as a fan).
// 4. Every boundary piece must be an edge of the triangulation; if one is missing, it is split in two
//    and step 3 repeats ("conforming" Delaunay).
// 5. Triangles whose centre lies outside the region are removed; interior nodes are smoothed toward
//    the average of their neighbours (never inverting a triangle).

#include "audphys/fem.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <numbers>
#include <random>
#include <set>
#include <stdexcept>

namespace audphys::fem {

namespace {
const double PI = std::numbers::pi;

using Poly = std::vector<Point>;

Poly sample(const Loop& loop, double h) {
	Poly out;
	if (!loop.corners.empty()) {
		const auto& c = loop.corners;
		for (std::size_t i = 0; i < c.size(); ++i) {
			const Point a = c[i], b = c[(i + 1) % c.size()];
			const double len = std::hypot(b.x - a.x, b.y - a.y);
			const std::size_t n = std::max<std::size_t>(1, std::size_t(std::ceil(len / h - 1e-9)));
			for (std::size_t k = 0; k < n; ++k) {
				const double t = double(k) / double(n);
				out.push_back({ a.x + t * (b.x - a.x), a.y + t * (b.y - a.y), 0.0 });
			}
		}
		return out;
	}
	if (!loop.curve) throw std::invalid_argument("fem::Loop: needs corners or a curve");
	const std::size_t fine = 4096;
	std::vector<Point> p(fine + 1);
	std::vector<double> s(fine + 1, 0.0);
	for (std::size_t i = 0; i <= fine; ++i) p[i] = loop.curve(double(i % fine) / double(fine));
	for (std::size_t i = 1; i <= fine; ++i) s[i] = s[i - 1] + std::hypot(p[i].x - p[i - 1].x, p[i].y - p[i - 1].y);
	const std::size_t n = std::max<std::size_t>(8, std::size_t(std::ceil(s[fine] / h)));
	std::size_t j = 0;
	for (std::size_t k = 0; k < n; ++k) {
		const double target = s[fine] * double(k) / double(n);
		while (j + 1 < fine && s[j + 1] < target) ++j;
		// arc-length position -> curve parameter by linear interpolation between fine samples
		const double t = (double(j) + (target - s[j]) / std::max(s[j + 1] - s[j], 1e-300)) / double(fine);
		out.push_back(loop.curve(t));
	}
	return out;
}

bool inside_poly(const Poly& P, double x, double y) {
	bool in = false;
	for (std::size_t i = 0, j = P.size() - 1; i < P.size(); j = i++) {
		if ((P[i].y > y) != (P[j].y > y) && x < (P[j].x - P[i].x) * (y - P[i].y) / (P[j].y - P[i].y) + P[i].x) in = !in;
	}
	return in;
}

double seg_dist(const Point& p, const Point& a, const Point& b) {
	const double dx = b.x - a.x, dy = b.y - a.y, L2 = dx * dx + dy * dy;
	double t = L2 > 0 ? ((p.x - a.x) * dx + (p.y - a.y) * dy) / L2 : 0.0;
	t = std::clamp(t, 0.0, 1.0);
	return std::hypot(p.x - a.x - t * dx, p.y - a.y - t * dy);
}

struct Tri { std::size_t v[3]; double cx, cy, r2; };

Tri make_tri(const std::vector<Point>& P, std::size_t a, std::size_t b, std::size_t c) {
	const double ax = P[a].x, ay = P[a].y, bx = P[b].x - ax, by = P[b].y - ay, cx = P[c].x - ax, cy = P[c].y - ay;
	const double d = 2.0 * (bx * cy - by * cx);
	const double ux = (cy * (bx * bx + by * by) - by * (cx * cx + cy * cy)) / d;
	const double uy = (bx * (cx * cx + cy * cy) - cx * (bx * bx + by * by)) / d;
	Tri t{ { a, b, c }, ax + ux, ay + uy, ux * ux + uy * uy };
	if (d < 0) std::swap(t.v[1], t.v[2]);  // counter-clockwise
	return t;
}

std::vector<std::array<std::size_t, 3>> delaunay(const std::vector<Point>& pts) {
	std::vector<Point> P = pts;
	double x0 = 1e300, y0 = 1e300, x1 = -1e300, y1 = -1e300;
	for (const auto& p : P) { x0 = std::min(x0, p.x); y0 = std::min(y0, p.y); x1 = std::max(x1, p.x); y1 = std::max(y1, p.y); }
	const double span = std::max(x1 - x0, y1 - y0), mx = 0.5 * (x0 + x1), my = 0.5 * (y0 + y1);
	const std::size_t n = P.size();
	P.push_back({ mx - 20 * span, my - 10 * span, 0 });
	P.push_back({ mx + 20 * span, my - 10 * span, 0 });
	P.push_back({ mx, my + 20 * span, 0 });
	std::vector<Tri> T{ make_tri(P, n, n + 1, n + 2) };
	// insert in a spatially coherent order (rows of a coarse grid, alternating direction)
	std::vector<std::size_t> order(n);
	for (std::size_t i = 0; i < n; ++i) order[i] = i;
	const double cell = span / std::max(1.0, std::sqrt(double(n)) / 2.0);
	std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
		const long ra = long((P[a].y - y0) / cell), rb = long((P[b].y - y0) / cell);
		if (ra != rb) return ra < rb;
		return (ra % 2 == 0) ? P[a].x < P[b].x : P[a].x > P[b].x;
	});
	std::vector<std::pair<std::size_t, std::size_t>> edges;
	for (std::size_t idx : order) {
		const double px = P[idx].x, py = P[idx].y;
		edges.clear();
		std::size_t keep = 0;
		for (std::size_t t = 0; t < T.size(); ++t) {
			const Tri& tr = T[t];
			const double dx = px - tr.cx, dy = py - tr.cy;
			if (dx * dx + dy * dy < tr.r2) {
				edges.push_back({ tr.v[0], tr.v[1] });
				edges.push_back({ tr.v[1], tr.v[2] });
				edges.push_back({ tr.v[2], tr.v[0] });
			} else {
				T[keep++] = tr;
			}
		}
		T.resize(keep);
		// boundary of the cavity: edges not shared by two removed triangles (a shared edge appears reversed)
		std::map<std::pair<std::size_t, std::size_t>, int> cnt;
		for (auto e : edges) ++cnt[{ std::min(e.first, e.second), std::max(e.first, e.second) }];
		for (auto e : edges)
			if (cnt[{ std::min(e.first, e.second), std::max(e.first, e.second) }] == 1) T.push_back(make_tri(P, e.first, e.second, idx));
	}
	std::vector<std::array<std::size_t, 3>> out;
	for (const Tri& t : T)
		if (t.v[0] < n && t.v[1] < n && t.v[2] < n) out.push_back({ t.v[0], t.v[1], t.v[2] });
	return out;
}

double signed_area(const Point& a, const Point& b, const Point& c) {
	return 0.5 * ((b.x - a.x) * (c.y - a.y) - (c.x - a.x) * (b.y - a.y));
}

} // namespace

// ---- Loops ---------------------------------------------------------------------------------------

Loop Loop::polygon(std::vector<Point> c) {
	if (c.size() < 3) throw std::invalid_argument("fem::Loop::polygon: need at least 3 corners");
	Loop l;
	l.corners = std::move(c);
	return l;
}
Loop Loop::rectangle(double lx, double ly, Point o) {
	return polygon({ o, { o.x + lx, o.y, 0 }, { o.x + lx, o.y + ly, 0 }, { o.x, o.y + ly, 0 } });
}
Loop Loop::circle(double r, Point c) { return ellipse(r, r, c); }
Loop Loop::ellipse(double ax, double by, Point c) {
	Loop l;
	l.curve = [=](double t) { return Point{ c.x + ax * std::cos(2 * PI * t), c.y + by * std::sin(2 * PI * t), 0.0 }; };
	return l;
}

bool Region::contains(const Point& p) const {
	auto fine = [](const Loop& l) {
		if (!l.corners.empty()) return l.corners;
		Poly q;
		for (int i = 0; i < 2048; ++i) q.push_back(l.curve(i / 2048.0));
		return q;
	};
	if (!inside_poly(fine(outer), p.x, p.y)) return false;
	for (const auto& hl : holes) if (inside_poly(fine(hl), p.x, p.y)) return false;
	return true;
}

// ---- Mesh ----------------------------------------------------------------------------------------

double Mesh::area() const {
	double A = 0;
	for (const auto& t : triangles) A += signed_area(nodes[t[0]], nodes[t[1]], nodes[t[2]]);
	return A;
}

double Mesh::min_angle() const {
	double m = PI;
	for (const auto& t : triangles)
		for (int k = 0; k < 3; ++k) {
			const Point &a = nodes[t[k]], &b = nodes[t[(k + 1) % 3]], &c = nodes[t[(k + 2) % 3]];
			const double ux = b.x - a.x, uy = b.y - a.y, vx = c.x - a.x, vy = c.y - a.y;
			m = std::min(m, std::acos(std::clamp((ux * vx + uy * vy) / (std::hypot(ux, uy) * std::hypot(vx, vy)), -1.0, 1.0)));
		}
	return m;
}

void Mesh::build_grid() const {
	double x0 = 1e300, y0 = 1e300, x1 = -1e300, y1 = -1e300;
	for (const auto& p : nodes) { x0 = std::min(x0, p.x); y0 = std::min(y0, p.y); x1 = std::max(x1, p.x); y1 = std::max(y1, p.y); }
	const double h = std::sqrt(std::max(area(), 1e-300) / std::max<double>(1.0, double(triangles.size()))) * 2.0;
	gx0 = x0 - h; gy0 = y0 - h; gh = h;
	gnx = std::size_t((x1 - x0) / h) + 3;
	gny = std::size_t((y1 - y0) / h) + 3;
	grid.assign(gnx * gny, {});
	for (std::size_t t = 0; t < triangles.size(); ++t) {
		double a0 = 1e300, b0 = 1e300, a1 = -1e300, b1 = -1e300;
		for (auto v : triangles[t]) { a0 = std::min(a0, nodes[v].x); b0 = std::min(b0, nodes[v].y); a1 = std::max(a1, nodes[v].x); b1 = std::max(b1, nodes[v].y); }
		for (std::size_t i = std::size_t((a0 - gx0) / gh); i <= std::size_t((a1 - gx0) / gh); ++i)
			for (std::size_t j = std::size_t((b0 - gy0) / gh); j <= std::size_t((b1 - gy0) / gh); ++j) grid[i * gny + j].push_back(t);
	}
}

bool Mesh::locate(const Point& p, std::size_t& tri, std::array<double, 3>& bary) const {
	if (grid.empty()) build_grid();
	if (p.x < gx0 || p.y < gy0) return false;
	const std::size_t i = std::size_t((p.x - gx0) / gh), j = std::size_t((p.y - gy0) / gh);
	if (i >= gnx || j >= gny) return false;
	const double tol = -1e-10;
	for (std::size_t t : grid[i * gny + j]) {
		const Point &a = nodes[triangles[t][0]], &b = nodes[triangles[t][1]], &c = nodes[triangles[t][2]];
		const double A = signed_area(a, b, c);
		const double l1 = signed_area(p, b, c) / A, l2 = signed_area(a, p, c) / A, l3 = 1.0 - l1 - l2;
		if (l1 >= tol && l2 >= tol && l3 >= tol) { tri = t; bary = { l1, l2, l3 }; return true; }
	}
	return false;
}

std::size_t Mesh::nearest_node(const Point& p) const {
	std::size_t best = 0;
	double bd = 1e300;
	for (std::size_t i = 0; i < nodes.size(); ++i) {
		const double d = std::hypot(nodes[i].x - p.x, nodes[i].y - p.y);
		if (d < bd) { bd = d; best = i; }
	}
	return best;
}

Mesh triangulate(const Region& region, double h, const std::vector<Point>& extra) {
	if (!(h > 0.0)) throw std::invalid_argument("fem::triangulate: spacing must be > 0");
	std::vector<Poly> loops{ sample(region.outer, h) };
	for (const auto& hl : region.holes) loops.push_back(sample(hl, h));
	auto in_region = [&](double x, double y) {
		if (!inside_poly(loops[0], x, y)) return false;
		for (std::size_t k = 1; k < loops.size(); ++k) if (inside_poly(loops[k], x, y)) return false;
		return true;
	};
	for (const auto& e : extra) if (!in_region(e.x, e.y)) throw std::invalid_argument("fem::triangulate: extra node outside the region");

	// interior lattice
	double x0 = 1e300, y0 = 1e300, x1 = -1e300, y1 = -1e300;
	for (const auto& p : loops[0]) { x0 = std::min(x0, p.x); y0 = std::min(y0, p.y); x1 = std::max(x1, p.x); y1 = std::max(y1, p.y); }
	std::vector<Point> interior;
	std::mt19937 rng(2024);
	std::uniform_real_distribution<double> J(-1.0, 1.0);
	const double dy = h * std::sqrt(3.0) / 2.0;
	for (std::size_t r = 0; y0 + double(r) * dy < y1; ++r)
		for (double x = x0 + ((r % 2) ? 0.5 * h : 0.0); x < x1; x += h) {
			const Point p{ x + 1e-3 * h * J(rng), y0 + double(r) * dy + 1e-3 * h * J(rng), 0.0 };
			if (!in_region(p.x, p.y)) continue;
			bool ok = true;
			for (const auto& L : loops) {
				for (std::size_t i = 0; i < L.size() && ok; ++i) if (seg_dist(p, L[i], L[(i + 1) % L.size()]) < 0.5 * h) ok = false;
				if (!ok) break;
			}
			for (const auto& e : extra) if (ok && std::hypot(e.x - p.x, e.y - p.y) < 0.5 * h) ok = false;
			if (ok) interior.push_back(p);
		}

	std::vector<std::array<std::size_t, 3>> tris;
	std::vector<Point> pts;
	std::vector<int> loop_of;
	for (int attempt = 0;; ++attempt) {
		pts.clear();
		loop_of.clear();
		std::vector<std::pair<std::size_t, std::size_t>> segs;
		for (std::size_t k = 0; k < loops.size(); ++k) {
			const std::size_t base = pts.size();
			for (const auto& p : loops[k]) { pts.push_back(p); loop_of.push_back(int(k)); }
			for (std::size_t i = 0; i < loops[k].size(); ++i) segs.push_back({ base + i, base + (i + 1) % loops[k].size() });
		}
		for (const auto& e : extra) { pts.push_back({ e.x, e.y, 0.0 }); loop_of.push_back(-1); }
		for (const auto& p : interior) { pts.push_back(p); loop_of.push_back(-1); }
		tris = delaunay(pts);
		std::set<std::pair<std::size_t, std::size_t>> have;
		for (const auto& t : tris)
			for (int k = 0; k < 3; ++k) have.insert({ std::min(t[k], t[(k + 1) % 3]), std::max(t[k], t[(k + 1) % 3]) });
		// split missing boundary pieces
		bool missing = false;
		std::size_t base = 0;
		for (auto& L : loops) {
			Poly next;
			for (std::size_t i = 0; i < L.size(); ++i) {
				next.push_back(L[i]);
				const std::size_t a = base + i, b = base + (i + 1) % L.size();
				if (!have.count({ std::min(a, b), std::max(a, b) })) {
					missing = true;
					const Point& q = L[(i + 1) % L.size()];
					next.push_back({ 0.5 * (L[i].x + q.x), 0.5 * (L[i].y + q.y), 0.0 });
				}
			}
			base += L.size();
			L = next;
		}
		if (!missing) break;
		if (attempt > 12) throw std::runtime_error("fem::triangulate: could not recover the boundary");
		// drop interior points that are now too close to the refined boundary pieces
		std::vector<Point> kept;
		for (const auto& p : interior) {
			bool ok = true;
			for (const auto& L : loops)
				for (std::size_t i = 0; i < L.size() && ok; ++i)
					if (seg_dist(p, L[i], L[(i + 1) % L.size()]) < 0.25 * h) ok = false;
			if (ok) kept.push_back(p);
		}
		interior = kept;
	}

	// keep triangles inside the region; renumber used nodes
	Mesh m;
	std::vector<std::size_t> id(pts.size(), std::size_t(-1));
	for (const auto& t : tris) {
		const double cx = (pts[t[0]].x + pts[t[1]].x + pts[t[2]].x) / 3.0, cy = (pts[t[0]].y + pts[t[1]].y + pts[t[2]].y) / 3.0;
		if (!in_region(cx, cy)) continue;
		std::array<std::size_t, 3> nt;
		for (int k = 0; k < 3; ++k) {
			if (id[t[k]] == std::size_t(-1)) { id[t[k]] = m.nodes.size(); m.nodes.push_back(pts[t[k]]); m.node_loop.push_back(loop_of[t[k]]); }
			nt[k] = id[t[k]];
		}
		m.triangles.push_back(nt);
	}
	const std::size_t n_fixed = [&] {  // boundary and extra nodes are not smoothed
		std::size_t c = 0;
		for (const auto& L : loops) c += L.size();
		return c + extra.size();
	}();
	std::vector<char> movable(m.nodes.size(), 0);
	for (std::size_t i = 0; i < pts.size(); ++i) if (id[i] != std::size_t(-1) && i >= n_fixed) movable[id[i]] = 1;

	// smoothing
	std::vector<std::vector<std::size_t>> nbr(m.nodes.size()), node_tris(m.nodes.size());
	for (std::size_t t = 0; t < m.triangles.size(); ++t)
		for (int k = 0; k < 3; ++k) {
			node_tris[m.triangles[t][k]].push_back(t);
			nbr[m.triangles[t][k]].push_back(m.triangles[t][(k + 1) % 3]);
			nbr[m.triangles[t][k]].push_back(m.triangles[t][(k + 2) % 3]);
		}
	for (int sweep = 0; sweep < 6; ++sweep)
		for (std::size_t i = 0; i < m.nodes.size(); ++i) {
			if (!movable[i]) continue;
			double sx = 0, sy = 0;
			for (auto j : nbr[i]) { sx += m.nodes[j].x; sy += m.nodes[j].y; }
			const Point old = m.nodes[i];
			m.nodes[i] = { sx / double(nbr[i].size()), sy / double(nbr[i].size()), 0.0 };
			for (auto t : node_tris[i]) {
				const auto& tr = m.triangles[t];
				if (signed_area(m.nodes[tr[0]], m.nodes[tr[1]], m.nodes[tr[2]]) <= 1e-3 * h * h) { m.nodes[i] = old; break; }
			}
		}

	// boundary edges: edges of exactly one triangle
	std::map<std::pair<std::size_t, std::size_t>, int> ec;
	for (const auto& t : m.triangles)
		for (int k = 0; k < 3; ++k) ++ec[{ std::min(t[k], t[(k + 1) % 3]), std::max(t[k], t[(k + 1) % 3]) }];
	for (const auto& [e, c] : ec)
		if (c == 1) {
			m.boundary_edges.push_back({ e.first, e.second });
			const int la = m.node_loop[e.first], lb = m.node_loop[e.second];
			if (la < 0 || lb < 0 || la != lb) throw std::runtime_error("fem::triangulate: a boundary edge left the boundary (spacing too coarse for the shape?)");
			m.edge_loop.push_back(la);
		}
	return m;
}

} // namespace audphys::fem
