#include "check.hpp"
#include "audphys/linalg.hpp"

#include <cmath>
#include <numbers>
#include <random>

using namespace audphys::linalg;
static const double PI = std::numbers::pi;

static Matrix random_matrix(std::size_t n, unsigned seed) {
	std::mt19937 gen(seed);
	std::uniform_real_distribution<double> u(-1.0, 1.0);
	Matrix A(n, n);
	for (std::size_t i = 0; i < n; ++i)
		for (std::size_t j = 0; j < n; ++j) A(i, j) = u(gen);
	return A;
}

TEST(linalg_solve_residual) {
	for (std::size_t n : { 1, 3, 10, 60 }) {
		const Matrix A = random_matrix(n, unsigned(n));
		Vector b(n);
		for (std::size_t i = 0; i < n; ++i) b[i] = std::sin(double(i));
		const Vector x = solve(A, b);
		const Vector r = A * x;
		for (std::size_t i = 0; i < n; ++i) CHECK_ABS(r[i], b[i], 1e-11);
	}
	Matrix S(2, 2);
	S(0, 0) = 1; S(0, 1) = 2; S(1, 0) = 2; S(1, 1) = 4;  // rank 1
	CHECK_THROWS(solve(S, { 1.0, 1.0 }));
}

TEST(linalg_determinant) {
	Matrix A(3, 3);
	const double v[3][3] = { { 2, -1, 0 }, { -1, 2, -1 }, { 0, -1, 2 } };
	for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) A(i, j) = v[i][j];
	CHECK_NEAR(determinant(A), 4.0, 1e-14);  // tridiag(-1, 2, -1) of size n has det n + 1
	Matrix P(2, 2);
	P(0, 1) = 1; P(1, 0) = 1;                // a single swap
	CHECK_NEAR(determinant(P), -1.0, 1e-15);
}

TEST(linalg_cholesky_reconstructs) {
	const Matrix B = random_matrix(8, 4);
	const Matrix A = B * B.transpose() + Matrix::identity(8);  // symmetric positive-definite
	const Matrix L = cholesky(A);
	const Matrix LLt = L * L.transpose();
	for (std::size_t i = 0; i < 8; ++i)
		for (std::size_t j = 0; j < 8; ++j) {
			CHECK_ABS(LLt(i, j), A(i, j), 1e-13);
			if (j > i) CHECK(L(i, j) == 0.0);
		}
	CHECK_THROWS(cholesky(-1.0 * A));
}

TEST(linalg_eigen_symmetric_known_spectrum) {
	// tridiag(-1, 2, -1), size n: eigenvalues 2 - 2 cos(k pi / (n + 1)), k = 1..n
	const std::size_t n = 12;
	Matrix A(n, n);
	for (std::size_t i = 0; i < n; ++i) {
		A(i, i) = 2.0;
		if (i + 1 < n) A(i, i + 1) = A(i + 1, i) = -1.0;
	}
	Vector lam;
	Matrix V;
	eigen_symmetric(A, lam, V);
	for (std::size_t k = 0; k < n; ++k) CHECK_NEAR(lam[k], 2.0 - 2.0 * std::cos((k + 1) * PI / (n + 1)), 1e-13);
	// A V = V diag(lam), V orthonormal
	const Matrix AV = A * V, VtV = V.transpose() * V;
	for (std::size_t i = 0; i < n; ++i)
		for (std::size_t j = 0; j < n; ++j) {
			CHECK_ABS(AV(i, j), V(i, j) * lam[j], 1e-13);
			CHECK_ABS(VtV(i, j), i == j ? 1.0 : 0.0, 1e-13);
		}
}

TEST(linalg_generalized_fem_string) {
	// A fixed-fixed string, tension T, density mu, cut into n+1 linear finite elements of length h:
	//     K = (T/h) tridiag(-1, 2, -1),   M = (mu h / 6) tridiag(1, 4, 1)
	// The discrete problem K v = w^2 M v has the exact solution
	//     w_k^2 = (6 T / (mu h^2)) (1 - cos t_k) / (2 + cos t_k),   t_k = k pi / (n + 1)
	// and as h -> 0 the low modes approach the continuous string, w_k = k pi c / L.
	const std::size_t n = 40;
	const double T = 70.0, mu = 5e-4, L = 0.65, h = L / (n + 1);
	Matrix K(n, n), M(n, n);
	for (std::size_t i = 0; i < n; ++i) {
		K(i, i) = 2.0 * T / h;
		M(i, i) = 4.0 * mu * h / 6.0;
		if (i + 1 < n) {
			K(i, i + 1) = K(i + 1, i) = -T / h;
			M(i, i + 1) = M(i + 1, i) = mu * h / 6.0;
		}
	}
	Vector lam;
	Matrix V;
	eigen_generalized(K, M, lam, V);
	for (std::size_t k = 0; k < n; ++k) {
		const double t = (k + 1) * PI / (n + 1);
		CHECK_NEAR(lam[k], 6.0 * T / (mu * h * h) * (1.0 - std::cos(t)) / (2.0 + std::cos(t)), 1e-12);
	}
	CHECK_NEAR(std::sqrt(lam[0]), PI * std::sqrt(T / mu) / L, 1e-3);  // FEM converges to the string
	const Matrix VtMV = V.transpose() * (M * V);
	for (std::size_t i = 0; i < n; ++i)
		for (std::size_t j = 0; j < n; ++j) CHECK_ABS(VtMV(i, j), i == j ? 1.0 : 0.0, 1e-12);
}

// An equation whose entries are all tiny or all huge is not singular for that
TEST(linalg_badly_scaled_rows_are_not_singular) {
	Matrix D(2, 2);
	D(0, 0) = 1e20; D(1, 1) = 1.0;
	const Vector x = solve(D, { 1e20, 3.0 });
	CHECK_NEAR(x[0], 1.0, 1e-14);
	CHECK_NEAR(x[1], 3.0, 1e-14);
	CHECK_NEAR(determinant(D), 1e20, 1e-14);
	Matrix R(2, 2);  // rows [1 1] and [1 2], the first scaled by 1e20
	R(0, 0) = 1e20; R(0, 1) = 1e20; R(1, 0) = 1.0; R(1, 1) = 2.0;
	const Vector y = solve(R, { 2e20, 3.0 });
	CHECK_NEAR(y[0], 1.0, 1e-12);
	CHECK_NEAR(y[1], 1.0, 1e-12);
	// still singular when it is: two equal rows, and equal rows up to rounding
	Matrix S(2, 2, 1.0);
	CHECK_THROWS(solve(S, { 1.0, 1.0 }));
	S(1, 1) = 1.0 + 1e-15;
	CHECK_THROWS(solve(S, { 1.0, 1.0 }));
}

TEST(linalg_symmetric_solvers_reject_unsymmetric) {
	Matrix A(2, 2);
	A(0, 1) = 1.0; A(1, 0) = -1.0;  // a rotation: eigenvalues +-i, which no symmetric solver can give
	Vector v;
	Matrix V;
	CHECK_THROWS(eigen_symmetric(A, v, V));
	CHECK_THROWS(eigen_generalized(A, Matrix::identity(2), v, V));
	A(1, 0) = 1.0 + 1e-14;  // symmetric to rounding: accepted
	eigen_symmetric(A, v, V);
	CHECK_NEAR(v[1], 1.0, 1e-12);
}
