#include "check.hpp"
#include "audphys/linalg.hpp"
#include "audphys/sparse.hpp"

#include <cmath>
#include <numbers>
#include <random>

using namespace audphys::linalg;

namespace {
// A 2-D grid Laplacian plus random symmetric perturbations: a stiffness-like sparse matrix; and a
// diagonally dominant mass-like matrix with the same pattern.
void test_pair(std::size_t nx, std::size_t ny, SparseSymmetric& K, SparseSymmetric& M, Matrix& Kd, Matrix& Md, bool singular) {
	const std::size_t n = nx * ny;
	K = SparseSymmetric(n);
	M = SparseSymmetric(n);
	Kd = Matrix(n, n);
	Md = Matrix(n, n);
	std::mt19937 rng(7);
	std::uniform_real_distribution<double> U(0.5, 1.5);
	auto edge = [&](std::size_t a, std::size_t b) {
		const double k = U(rng), m = 0.1 * U(rng);
		K.add(a, a, k); K.add(b, b, k); K.add(a, b, -k);
		M.add(a, a, 2 * m); M.add(b, b, 2 * m); M.add(a, b, m);
		Kd(a, a) += k; Kd(b, b) += k; Kd(a, b) -= k; Kd(b, a) -= k;
		Md(a, a) += 2 * m; Md(b, b) += 2 * m; Md(a, b) += m; Md(b, a) += m;
	};
	for (std::size_t i = 0; i < nx; ++i)
		for (std::size_t j = 0; j < ny; ++j) {
			const std::size_t a = i * ny + j;
			if (i + 1 < nx) edge(a, a + ny);
			if (j + 1 < ny) edge(a, a + 1);
		}
	if (!singular) { K.add(0, 0, 3.0); Kd(0, 0) += 3.0; }  // grounded: otherwise a rigid (constant) mode
}
}

TEST(sparse_assembly_and_multiply) {
	SparseSymmetric K, M;
	Matrix Kd, Md;
	test_pair(5, 4, K, M, Kd, Md, false);
	Vector x(20);
	for (std::size_t i = 0; i < 20; ++i) x[i] = std::sin(1.0 + i);
	const Vector y = K.multiply(x), yd = Kd * x;
	for (std::size_t i = 0; i < 20; ++i) CHECK_ABS(y[i], yd[i], 1e-13);
	CHECK_ABS(K(3, 7), Kd(3, 7), 0.0);
}

TEST(sparse_factorization_solves_and_counts) {
	SparseSymmetric K, M;
	Matrix Kd, Md;
	test_pair(12, 9, K, M, Kd, Md, false);
	const std::size_t n = K.size();
	Vector b(n);
	for (std::size_t i = 0; i < n; ++i) b[i] = std::cos(0.3 * i);
	const Vector x = Factorization(K).solve(b), xd = solve(Kd, b);
	for (std::size_t i = 0; i < n; ++i) CHECK_ABS(x[i], xd[i], 1e-10 * (1 + std::abs(xd[i])));
	// inertia: eigenvalues below lambda
	Vector vals;
	Matrix vecs;
	eigen_generalized(Kd, Md, vals, vecs);
	for (double lambda : { 0.5, 3.0, 10.0, 25.0 }) {
		std::size_t below = 0;
		for (double v : vals) if (v < lambda) ++below;
		CHECK(count_eigenvalues_below(K, M, lambda) == below);
	}
}

TEST(sparse_lanczos_matches_dense) {
	for (bool singular : { false, true }) {
		SparseSymmetric K, M;
		Matrix Kd, Md;
		test_pair(14, 11, K, M, Kd, Md, singular);
		Vector vals;
		Matrix vecs;
		eigen_generalized(Kd, Md, vals, vecs);
		const Modes modes = lowest_modes(K, M, 25, singular ? -0.5 : 0.0);
		CHECK(modes.values.size() == 25);
		CHECK(modes.worst_residual < 1e-9);
		for (std::size_t k = 0; k < 25; ++k) CHECK_ABS(modes.values[k], vals[k], 1e-9 * (1.0 + vals[k]));
		// M-orthonormal
		const Vector Mv = M.multiply(modes.vectors[3]);
		double s33 = 0, s35 = 0;
		for (std::size_t i = 0; i < Mv.size(); ++i) { s33 += Mv[i] * modes.vectors[3][i]; s35 += Mv[i] * modes.vectors[5][i]; }
		CHECK_ABS(s33, 1.0, 1e-10);
		CHECK_ABS(s35, 0.0, 1e-10);
	}
}

TEST(tridiagonal_eigen) {
	// the second-difference matrix: eigenvalues 2 - 2 cos(k pi / (n + 1))
	const std::size_t n = 30;
	Vector vals;
	Matrix z;
	eigen_tridiagonal(Vector(n, 2.0), Vector(n - 1, -1.0), vals, z);
	for (std::size_t k = 0; k < n; ++k) CHECK_ABS(vals[k], 2.0 - 2.0 * std::cos((k + 1) * std::numbers::pi / (n + 1)), 1e-13);
}

TEST(sparse_safeguards) {
	// K = diag(1, 2, 3, 4), M = I
	SparseSymmetric K(4), M(4);
	for (std::size_t i = 0; i < 4; ++i) { K.add(i, i, double(i + 1)); M.add(i, i, 1.0); }
	CHECK_THROWS(K.add(0, 1, std::nan("")));                 // a NaN is refused where it enters
	CHECK_THROWS(lowest_modes(K, M, 2, 1.5));                 // shift above an eigenvalue (1)
	const auto ok = lowest_modes(K, M, 2, 0.0, 2.5);          // the two below 2.5
	CHECK(ok.values.size() == 2);
	CHECK_NEAR(ok.values[1], 2.0, 1e-12);
	// asking for three below 2.5 (where only two lie): the third found is 3, above `upper`
	bool missed = false;
	try { lowest_modes(K, M, 3, 0.0, 2.5); } catch (const std::runtime_error&) { missed = true; }
	CHECK(missed);
	CHECK(count_eigenvalues_below(K, M, 2.5) == 2);
}
