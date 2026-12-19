#include "audphys/sparse.hpp"

#include <algorithm>
#include <cmath>
#include <deque>
#include <numeric>
#include <random>
#include <stdexcept>

namespace audphys::linalg {

// ---- SparseSymmetric ----------------------------------------------------------------------------

void SparseSymmetric::add(std::size_t i, std::size_t j, double v) {
	if (i >= n || j >= n) throw std::out_of_range("SparseSymmetric::add: index out of range");
	if (!std::isfinite(v)) throw std::invalid_argument("SparseSymmetric::add: value is not finite");
	if (i < j) std::swap(i, j);
	ti.push_back(i);
	tj.push_back(j);
	tv.push_back(v);
}

void SparseSymmetric::compress() const {
	if (ti.empty()) {
		if (start.size() != n + 1) start.assign(n + 1, 0);
		return;
	}
	// merge existing entries with pending triplets
	for (std::size_t i = 0; i + 1 < start.size(); ++i)
		for (std::size_t k = start[i]; k < start[i + 1]; ++k) { ti.push_back(i); tj.push_back(col[k]); tv.push_back(val[k]); }
	std::vector<std::size_t> order(ti.size());
	std::iota(order.begin(), order.end(), std::size_t(0));
	std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return ti[a] != ti[b] ? ti[a] < ti[b] : tj[a] < tj[b]; });
	start.assign(n + 1, 0);
	col.clear();
	val.clear();
	std::size_t last_i = std::size_t(-1), last_j = std::size_t(-1);
	for (std::size_t k : order) {
		if (ti[k] == last_i && tj[k] == last_j) { val.back() += tv[k]; continue; }
		col.push_back(tj[k]);
		val.push_back(tv[k]);
		++start[ti[k] + 1];
		last_i = ti[k];
		last_j = tj[k];
	}
	for (std::size_t i = 0; i < n; ++i) start[i + 1] += start[i];
	ti.clear(); tj.clear(); tv.clear();
	ti.shrink_to_fit(); tj.shrink_to_fit(); tv.shrink_to_fit();
}

Vector SparseSymmetric::multiply(const Vector& x) const {
	compress();
	Vector y(n, 0.0);
	for (std::size_t i = 0; i < n; ++i)
		for (std::size_t k = start[i]; k < start[i + 1]; ++k) {
			const std::size_t j = col[k];
			y[i] += val[k] * x[j];
			if (j != i) y[j] += val[k] * x[i];
		}
	return y;
}

double SparseSymmetric::operator()(std::size_t i, std::size_t j) const {
	compress();
	if (i < j) std::swap(i, j);
	for (std::size_t k = start[i]; k < start[i + 1]; ++k) if (col[k] == j) return val[k];
	return 0.0;
}

// ---- Ordering ------------------------------------------------------------------------------------

std::vector<std::size_t> reverse_cuthill_mckee(const SparseSymmetric& A) {
	const std::size_t n = A.size();
	const auto& st = A.row_start();
	const auto& cl = A.columns();
	std::vector<std::vector<std::size_t>> adj(n);
	for (std::size_t i = 0; i < n; ++i)
		for (std::size_t k = st[i]; k < st[i + 1]; ++k)
			if (cl[k] != i) { adj[i].push_back(cl[k]); adj[cl[k]].push_back(i); }
	for (auto& a : adj) std::sort(a.begin(), a.end(), [&](std::size_t x, std::size_t y) { return adj[x].size() < adj[y].size(); });

	std::vector<std::size_t> order;
	order.reserve(n);
	std::vector<char> seen(n, 0);
	auto bfs = [&](std::size_t root, std::vector<std::size_t>* out) {  // returns last level's min-degree node
		std::vector<std::size_t> level{ root }, all{ root };
		std::vector<char> mark(n, 0);
		mark[root] = 1;
		std::vector<std::size_t> last = level;
		while (!level.empty()) {
			std::vector<std::size_t> next;
			for (std::size_t v : level)
				for (std::size_t w : adj[v]) if (!mark[w] && !seen[w]) { mark[w] = 1; next.push_back(w); }
			if (!next.empty()) last = next;
			level = next;
		}
		(void)out;
		std::size_t best = last[0];
		for (std::size_t v : last) if (adj[v].size() < adj[best].size()) best = v;
		return best;
	};
	for (std::size_t s = 0; s < n; ++s) {
		if (seen[s]) continue;
		// pseudo-peripheral start: two sweeps
		std::size_t root = bfs(bfs(s, nullptr), nullptr);
		std::deque<std::size_t> q{ root };
		seen[root] = 1;
		while (!q.empty()) {
			const std::size_t v = q.front();
			q.pop_front();
			order.push_back(v);
			for (std::size_t w : adj[v]) if (!seen[w]) { seen[w] = 1; q.push_back(w); }
		}
	}
	std::reverse(order.begin(), order.end());
	return order;
}

// ---- Factorization -------------------------------------------------------------------------------

Factorization::Factorization(const SparseSymmetric& A) : Factorization(A, SparseSymmetric(A.size()), 0.0) {}

Factorization::Factorization(const SparseSymmetric& A, const SparseSymmetric& B, double shift) : n(A.size()) {
	if (B.size() != n) throw std::invalid_argument("Factorization: size mismatch");
	perm = reverse_cuthill_mckee(A);
	inv.assign(n, 0);
	for (std::size_t k = 0; k < n; ++k) inv[perm[k]] = k;
	// envelope: first column of each new row
	first.assign(n, 0);
	for (std::size_t i = 0; i < n; ++i) first[i] = i;
	auto envelope = [&](const SparseSymmetric& S) {
		const auto& st = S.row_start();
		const auto& cl = S.columns();
		for (std::size_t i = 0; i < n; ++i)
			for (std::size_t k = st[i]; k < st[i + 1]; ++k) {
				std::size_t a = inv[i], b = inv[cl[k]];
				if (a < b) std::swap(a, b);
				first[a] = std::min(first[a], b);
			}
	};
	envelope(A);
	if (shift != 0.0) envelope(B);
	offset.assign(n + 1, 0);
	for (std::size_t i = 0; i < n; ++i) offset[i + 1] = offset[i] + (i - first[i]);
	L.assign(offset[n], 0.0);
	D.assign(n, 0.0);
	auto scatter = [&](const SparseSymmetric& S, double s) {
		const auto& st = S.row_start();
		const auto& cl = S.columns();
		const auto& vl = S.values();
		for (std::size_t i = 0; i < n; ++i)
			for (std::size_t k = st[i]; k < st[i + 1]; ++k) {
				std::size_t a = inv[i], b = inv[cl[k]];
				if (a < b) std::swap(a, b);
				if (a == b) D[a] += s * vl[k];
				else L[offset[a] + (b - first[a])] += s * vl[k];
			}
	};
	scatter(A, 1.0);
	if (shift != 0.0) scatter(B, -shift);
	factor();
}

// Row-by-row L D L^T in place. While row i is processed, L[i][j] temporarily holds g_ij = L_ij d_j.
void Factorization::factor() {
	negatives = 0;
	for (std::size_t i = 0; i < n; ++i) {
		double* gi = L.data() + offset[i];
		const std::size_t fi = first[i];
		for (std::size_t j = fi; j < i; ++j) {
			const std::size_t fj = first[j], k0 = std::max(fi, fj);
			const double* lj = L.data() + offset[j];
			double s = gi[j - fi];
			for (std::size_t k = k0; k < j; ++k) s -= gi[k - fi] * lj[k - fj];
			gi[j - fi] = s;
		}
		double d = D[i];
		for (std::size_t j = fi; j < i; ++j) {
			const double g = gi[j - fi], l = g / D[j];
			d -= g * l;
			gi[j - fi] = l;
		}
		if (d == 0.0 || !std::isfinite(d)) throw std::runtime_error("Factorization: zero pivot (singular matrix, or shift on an eigenvalue)");
		D[i] = d;
		if (d < 0.0) ++negatives;
	}
}

Vector Factorization::solve(const Vector& b) const {
	Vector y(n);
	for (std::size_t i = 0; i < n; ++i) y[i] = b[perm[i]];
	for (std::size_t i = 0; i < n; ++i) {
		const double* li = L.data() + offset[i];
		double s = y[i];
		for (std::size_t j = first[i]; j < i; ++j) s -= li[j - first[i]] * y[j];
		y[i] = s;
	}
	for (std::size_t i = 0; i < n; ++i) y[i] /= D[i];
	for (std::size_t i = n; i-- > 0;) {
		const double* li = L.data() + offset[i];
		const double yi = y[i];
		for (std::size_t j = first[i]; j < i; ++j) y[j] -= li[j - first[i]] * yi;
	}
	Vector x(n);
	for (std::size_t i = 0; i < n; ++i) x[perm[i]] = y[i];
	return x;
}

std::size_t count_eigenvalues_below(const SparseSymmetric& K, const SparseSymmetric& M, double lambda) {
	return Factorization(K, M, lambda).negative_pivots();
}

// ---- Tridiagonal eigenproblem (implicit QL, as in EISPACK tql2) ----------------------------------

void eigen_tridiagonal(Vector d, Vector e, Vector& values, Matrix& z) {
	const std::size_t n = d.size();
	z = Matrix::identity(n);
	e.resize(n, 0.0);
	for (std::size_t l = 0; l < n; ++l) {
		for (int iter = 0;; ++iter) {
			std::size_t m = l;
			for (; m + 1 < n; ++m) {
				const double dd = std::abs(d[m]) + std::abs(d[m + 1]);
				if (std::abs(e[m]) <= 1e-16 * dd) break;
			}
			if (m == l) break;
			if (iter > 200) throw std::runtime_error("eigen_tridiagonal: no convergence");
			double g = (d[l + 1] - d[l]) / (2.0 * e[l]);
			double r = std::hypot(g, 1.0);
			g = d[m] - d[l] + e[l] / (g + (g >= 0.0 ? r : -r));
			double s = 1.0, c = 1.0, p = 0.0;
			bool early = false;
			for (std::size_t i = m; i-- > l;) {
				double f = s * e[i], b = c * e[i];
				r = std::hypot(f, g);
				e[i + 1] = r;
				if (r == 0.0) { d[i + 1] -= p; e[m] = 0.0; early = true; break; }
				s = f / r;
				c = g / r;
				g = d[i + 1] - p;
				r = (d[i] - g) * s + 2.0 * c * b;
				p = s * r;
				d[i + 1] = g + p;
				g = c * r - b;
				for (std::size_t k = 0; k < n; ++k) {
					f = z(k, i + 1);
					z(k, i + 1) = s * z(k, i) + c * f;
					z(k, i) = c * z(k, i) - s * f;
				}
			}
			if (early) continue;
			d[l] -= p;
			e[l] = g;
			e[m] = 0.0;
		}
	}
	// sort ascending
	std::vector<std::size_t> idx(n);
	std::iota(idx.begin(), idx.end(), std::size_t(0));
	std::sort(idx.begin(), idx.end(), [&](std::size_t a, std::size_t b) { return d[a] < d[b]; });
	values.assign(n, 0.0);
	Matrix zs(n, n);
	for (std::size_t j = 0; j < n; ++j) {
		values[j] = d[idx[j]];
		for (std::size_t k = 0; k < n; ++k) zs(k, j) = z(k, idx[j]);
	}
	z = zs;
}

// ---- Lanczos -------------------------------------------------------------------------------------

namespace {
double dot(const Vector& a, const Vector& b) {
	double s = 0.0;
	for (std::size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
	return s;
}
}

// Operator T = (K - s M)^{-1} M is self-adjoint in the M inner product; its eigenvalues are
// theta = 1 / (lambda - s), largest for lambda just above s. Lanczos with full reorthogonalization
// (twice, "twice is enough") builds an M-orthonormal basis Q with T Q = Q H + residual, H tridiagonal.
Modes lowest_modes(const SparseSymmetric& K, const SparseSymmetric& M, std::size_t count, double shift, double upper) {
	const std::size_t n = K.size();
	Modes out;
	if (count == 0 || n == 0) return out;
	if (count > n) throw std::invalid_argument("lowest_modes: more modes than unknowns");
	const Factorization F(K, M, shift);
	// Sylvester: a negative pivot is an eigenvalue below the shift, which shift-invert would never return
	if (F.negative_pivots() > 0) throw std::invalid_argument("lowest_modes: shift lies above an eigenvalue; it must be below all of them");
	std::size_t steps = std::min(n, std::max(2 * count + 20, count + 40));
	std::mt19937 rng(12345);
	std::uniform_real_distribution<double> U(-1.0, 1.0);
	for (int attempt = 0; attempt < 6; ++attempt) {
		std::vector<Vector> Q, MQ;
		Vector alpha, beta;
		Vector r(n);
		for (double& x : r) x = U(rng);
		r = F.solve(M.multiply(r));  // start inside the range of T (no components on M's null space)
		Vector Mr = M.multiply(r);
		double b = std::sqrt(std::max(dot(r, Mr), 0.0));
		std::size_t built = 0;
		for (std::size_t j = 0; j < steps; ++j) {
			if (!(b > 0.0)) break;
			for (double& x : r) x /= b;
			for (double& x : Mr) x /= b;
			Q.push_back(r);
			MQ.push_back(Mr);
			if (j > 0) beta.push_back(b);
			Vector w = F.solve(Mr);
			const double a = dot(w, Mr);
			alpha.push_back(a);
			for (int pass = 0; pass < 2; ++pass)
				for (std::size_t k = 0; k < Q.size(); ++k) {
					const double h = dot(w, MQ[k]);
					for (std::size_t i = 0; i < n; ++i) w[i] -= h * Q[k][i];
				}
			Mr = M.multiply(w);
			b = std::sqrt(std::max(dot(w, Mr), 0.0));
			r = std::move(w);
			++built;
			if (b < 1e-14 * std::abs(a)) b = 0.0;  // invariant subspace found
		}
		const std::size_t m = built;
		Vector theta;
		Matrix S;
		eigen_tridiagonal(alpha, beta, theta, S);
		// largest theta first <-> lowest lambda first
		out = Modes{};
		std::size_t have = 0;
		bool all_ok = true;
		for (std::size_t q = m; q-- > 0 && have < count;) {
			if (!(theta[q] > 0.0)) break;
			Vector v(n, 0.0);
			for (std::size_t k = 0; k < m; ++k) {
				const double s = S(k, q);
				for (std::size_t i = 0; i < n; ++i) v[i] += s * Q[k][i];
			}
			const Vector Mv = M.multiply(v);
			const double nm = std::sqrt(dot(v, Mv));
			for (double& x : v) x /= nm;
			const double lambda = shift + 1.0 / theta[q];
			// Lanczos error bound in the transformed problem: |T x - theta x|_M = |b_m s_mq|
			const double rel = std::abs(b * S(m - 1, q)) / theta[q];
			if (rel > 1e-10) all_ok = false;
			if (!(lambda < upper)) all_ok = false;  // a missed eigenvalue below upper: this one took its place
			out.worst_residual = std::max(out.worst_residual, rel);
			out.values.push_back(lambda);
			out.vectors.push_back(std::move(v));
			++have;
		}
		if (have == count && all_ok) return out;
		if (steps == n) break;
		steps = std::min(n, steps * 2);
	}
	if (out.values.size() < count) throw std::runtime_error("lowest_modes: Lanczos did not find all requested modes");
	for (double v : out.values)
		if (!(v < upper)) throw std::runtime_error("lowest_modes: an eigenvalue below `upper` was missed (Lanczos could not resolve it)");
	return out;  // best effort; worst_residual tells the caller
}

} // namespace audphys::linalg
