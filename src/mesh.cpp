// Triangulation of 2-D regions for the finite-element parts (fem.hpp).
//
// 1. Each boundary loop is cut into pieces of length ~h (polygon corners kept). Extra nodes are merged
//    if they coincide; one on the boundary becomes a boundary node of its loop.
// 2. Interior points on a triangular lattice of spacing h, kept if they are inside the region and at
//    least 0.5 h from the boundary and from the extra nodes; jittered slightly so no four points are
//    exactly on one circle.
// 3. Delaunay triangulation of all points (Bowyer-Watson: insert points one by one, remove the
//    triangles whose circumcircle holds the new point, re-fill the hole as a fan). Triangles keep
//    their neighbours, so each point is found by a short walk instead of a test of every triangle.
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
#include <cstdio>
#include <set>
#include <stdexcept>
#include <string>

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

// Bowyer-Watson with a triangle adjacency list. Each triangle knows its three neighbours (nb[i] lies
// across the edge opposite corner i). A new point is located by walking from the last triangle made
// toward the point, crossing whichever edge the point lies beyond; the cavity (triangles whose
// circumcircle holds the point) is then grown from there through neighbours, and re-filled as a fan
// whose triangles are linked to each other and to the cavity's outside neighbours. With the points
// inserted in a spatially coherent order the walks are short: about O(n^1.5) in all, where testing
// every triangle for every point was O(n^2).
std::vector<std::array<std::size_t, 3>> delaunay(const std::vector<Point>& pts) {
	std::vector<Point> P = pts;
	double x0 = 1e300, y0 = 1e300, x1 = -1e300, y1 = -1e300;
	for (const auto& p : P) { x0 = std::min(x0, p.x); y0 = std::min(y0, p.y); x1 = std::max(x1, p.x); y1 = std::max(y1, p.y); }
	const double span = std::max(x1 - x0, y1 - y0), mx = 0.5 * (x0 + x1), my = 0.5 * (y0 + y1);
	const std::size_t n = P.size();
	P.push_back({ mx - 20 * span, my - 10 * span, 0 });
	P.push_back({ mx + 20 * span, my - 10 * span, 0 });
	P.push_back({ mx, my + 20 * span, 0 });

	const std::size_t NONE = std::size_t(-1);
	struct T2 { std::size_t v[3], nb[3]; double cx, cy, r2; bool alive; };
	std::vector<T2> T;
	auto orient = [&](std::size_t a, std::size_t b, double px, double py) {  // > 0: (px, py) left of a -> b
		return (P[b].x - P[a].x) * (py - P[a].y) - (P[b].y - P[a].y) * (px - P[a].x);
	};
	auto make = [&](std::size_t a, std::size_t b, std::size_t c) {  // a, b, c counter-clockwise
		const Tri tc = make_tri(P, a, b, c);  // for the circumcircle only (it may reorder corners)
		T.push_back({ { a, b, c }, { NONE, NONE, NONE }, tc.cx, tc.cy, tc.r2, true });
		return T.size() - 1;
	};
	if (orient(n, n + 1, P[n + 2].x, P[n + 2].y) > 0) make(n, n + 1, n + 2);
	else make(n, n + 2, n + 1);

	// insert in a spatially coherent order (rows of a coarse grid, alternating direction)
	std::vector<std::size_t> order(n);
	for (std::size_t i = 0; i < n; ++i) order[i] = i;
	const double cell = span / std::max(1.0, std::sqrt(double(n)) / 2.0);
	std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
		const long ra = long((P[a].y - y0) / cell), rb = long((P[b].y - y0) / cell);
		if (ra != rb) return ra < rb;
		return (ra % 2 == 0) ? P[a].x < P[b].x : P[a].x > P[b].x;
	});

	struct Border { std::size_t a, b, outside, from; };
	std::vector<std::size_t> cavity, stack, fresh;
	std::vector<Border> border;
	std::vector<std::size_t> stamp;
	std::size_t round = 0, last = 0;
	for (std::size_t idx : order) {
		const double px = P[idx].x, py = P[idx].y;
		++round;
		stamp.resize(T.size(), 0);
		auto inside_circle = [&](std::size_t t) { const double dx = px - T[t].cx, dy = py - T[t].cy; return dx * dx + dy * dy < T[t].r2; };
		// 1. walk to the triangle holding the point (starting edge rotated each step, so no cycle)
		std::size_t t = last, rot = 0;
		for (std::size_t steps = 0; steps < T.size(); ++steps) {
			std::size_t next = NONE;
			for (int k = 0; k < 3 && next == NONE; ++k) {
				const int i = int((k + rot) % 3);
				if (T[t].nb[i] != NONE && orient(T[t].v[(i + 1) % 3], T[t].v[(i + 2) % 3], px, py) < 0) next = T[t].nb[i];
			}
			if (next == NONE) break;
			t = next;
			++rot;
		}
		if (!inside_circle(t)) {  // the walk got lost (degenerate geometry): fall back to a search
			for (std::size_t s = 0; s < T.size(); ++s) if (T[s].alive && inside_circle(s)) { t = s; break; }
		}
		// 2. the cavity, grown through neighbours from the triangle holding the point
		cavity.assign(1, t);
		stack.assign(1, t);
		stamp[t] = round;
		while (!stack.empty()) {
			const std::size_t c = stack.back();
			stack.pop_back();
			for (std::size_t nbr : T[c].nb)
				if (nbr != NONE && stamp[nbr] != round && inside_circle(nbr)) { stamp[nbr] = round; cavity.push_back(nbr); stack.push_back(nbr); }
		}
		// 3. its border: edges whose other side is not in the cavity
		border.clear();
		for (std::size_t c : cavity) {
			for (int i = 0; i < 3; ++i) {
				const std::size_t o = T[c].nb[i];
				if (o == NONE || stamp[o] != round) border.push_back({ T[c].v[(i + 1) % 3], T[c].v[(i + 2) % 3], o, c });
			}
			T[c].alive = false;
		}
		// 4. the fan: triangle (a, b, point) for each border edge a -> b, linked all round
		fresh.clear();
		for (const Border& e : border) {
			const std::size_t nt = make(e.a, e.b, idx);
			T[nt].nb[2] = e.outside;  // across a -> b
			if (e.outside != NONE)
				for (std::size_t& back : T[e.outside].nb) if (back == e.from) { back = nt; break; }
			fresh.push_back(nt);
		}
		for (std::size_t f : fresh) {
			const std::size_t a = T[f].v[0], b = T[f].v[1];
			for (std::size_t g : fresh) {
				if (T[g].v[0] == b) T[f].nb[0] = g;  // across b -> point: the fan triangle starting at b
				if (T[g].v[1] == a) T[f].nb[1] = g;  // across point -> a: the one ending at a
			}
		}
		last = fresh.empty() ? last : fresh.back();
	}
	// In a fixed order (each triangle rotated to start at its smallest corner, the list sorted), so the
	// mesh numbering, and with it the smoothing below, does not depend on the order of insertion
	std::vector<std::array<std::size_t, 3>> out;
	for (const T2& tr : T)
		if (tr.alive && tr.v[0] < n && tr.v[1] < n && tr.v[2] < n) {
			std::array<std::size_t, 3> a{ tr.v[0], tr.v[1], tr.v[2] };
			std::rotate(a.begin(), std::min_element(a.begin(), a.end()), a.end());  // keeps counter-clockwise
			out.push_back(a);
		}
	std::sort(out.begin(), out.end());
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

Mesh triangulate(const Region& region, double h, const std::vector<Point>& extra_in) {
	if (!(h > 0.0)) throw std::invalid_argument("fem::triangulate: spacing must be > 0");
	std::vector<Poly> loops{ sample(region.outer, h) };
	for (const auto& hl : region.holes) loops.push_back(sample(hl, h));
	auto in_region = [&](double x, double y) {
		if (!inside_poly(loops[0], x, y)) return false;
		for (std::size_t k = 1; k < loops.size(); ++k) if (inside_poly(loops[k], x, y)) return false;
		return true;
	};

	// ---- Extra nodes: merged, and those on the boundary made boundary nodes ----
	// Samples that must stay where they are: polygon corners (sample() puts each corner in exactly)
	std::vector<std::vector<char>> pinned;
	{
		std::vector<const Loop*> src{ &region.outer };
		for (const auto& hl : region.holes) src.push_back(&hl);
		for (std::size_t k = 0; k < loops.size(); ++k) {
			std::vector<char> f(loops[k].size(), 0);
			for (std::size_t i = 0; i < loops[k].size(); ++i)
				for (const auto& c : src[k]->corners) if (loops[k][i].x == c.x && loops[k][i].y == c.y) { f[i] = 1; break; }
			pinned.push_back(std::move(f));
		}
	}
	double bx0 = 1e300, by0 = 1e300, bx1 = -1e300, by1 = -1e300;
	for (const auto& p : loops[0]) { bx0 = std::min(bx0, p.x); by0 = std::min(by0, p.y); bx1 = std::max(bx1, p.x); by1 = std::max(by1, p.y); }
	const double same = 1e-9 * std::max(bx1 - bx0, by1 - by0);  // closer than this: the same point
	auto where = [](const Point& p) {
		char s[64];
		std::snprintf(s, sizeof s, "(%g, %g)", p.x, p.y);
		return std::string(s);
	};
	// 1. merge duplicates (two supports at one place are one node)
	std::vector<Point> merged;
	for (const auto& e : extra_in) {
		bool dup = false;
		for (const auto& f : merged) if (std::hypot(e.x - f.x, e.y - f.y) <= same) { dup = true; break; }
		if (!dup) merged.push_back({ e.x, e.y, 0.0 });
	}
	// 2. on the boundary (within 0.02 h: polygon edges, and points on a curve, which the sampled chords
	//    miss by up to h^2 / 8R): the point itself becomes a boundary node of that loop, reusing a sample
	//    already there; unpinned samples within 0.5 h of it are dropped so no boundary piece is tiny.
	//    Inside but within 0.1 h of the boundary, or of another extra node, no mesh of this spacing can
	//    hold it without slivers (smallest angle below ~8 degrees), so that is refused with the reason.
	std::vector<Point> extra;  // the ones left inside
	for (const auto& e : merged) {
		double best = 1e300;
		std::size_t bk = 0, bi = 0;
		for (std::size_t k = 0; k < loops.size(); ++k)
			for (std::size_t i = 0; i < loops[k].size(); ++i) {
				const double d = seg_dist(e, loops[k][i], loops[k][(i + 1) % loops[k].size()]);
				if (d < best) { best = d; bk = k; bi = i; }
			}
		if (best <= 0.02 * h) {
			Poly& L = loops[bk];
			std::vector<char>& F = pinned[bk];
			std::size_t at = L.size();
			for (std::size_t i = 0; i < L.size(); ++i) if (std::hypot(L[i].x - e.x, L[i].y - e.y) <= same) { at = i; break; }
			if (at < L.size()) { F[at] = 1; continue; }  // already a sample (a corner, say)
			L.insert(L.begin() + long(bi) + 1, e);
			F.insert(F.begin() + long(bi) + 1, 1);
			Poly L2;
			std::vector<char> F2;
			for (std::size_t i = 0; i < L.size(); ++i) {
				if (!F[i] && std::hypot(L[i].x - e.x, L[i].y - e.y) < 0.5 * h && L.size() - (i - L2.size()) > 3) continue;
				L2.push_back(L[i]);
				F2.push_back(F[i]);
			}
			L = std::move(L2);
			F = std::move(F2);
			continue;
		}
		if (!in_region(e.x, e.y)) throw std::invalid_argument("fem::triangulate: extra node " + where(e) + " outside the region");
		if (best < 0.1 * h)
			throw std::invalid_argument("fem::triangulate: extra node " + where(e) +
			                            " is too close to the boundary for this spacing (put it on the boundary, at least 0.1 x spacing inside, or use a smaller spacing)");
		extra.push_back(e);
	}
	for (std::size_t i = 0; i < extra.size(); ++i)
		for (std::size_t j = i + 1; j < extra.size(); ++j)
			if (std::hypot(extra[i].x - extra[j].x, extra[i].y - extra[j].y) < 0.1 * h)
				throw std::invalid_argument("fem::triangulate: extra nodes " + where(extra[i]) + " and " + where(extra[j]) +
				                            " are too close together for this spacing (use a smaller spacing)");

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
