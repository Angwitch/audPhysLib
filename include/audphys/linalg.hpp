#pragma once
// ---- Dense linear algebra ---------------------------------------------------------------------
//
// Small and medium matrices (up to a few hundred rows): element matrices for the finite-element
// work in Step 7, boundary-condition systems, least-squares fits, and reference solutions to test
// the large sparse solvers against. Large FEM systems will use sparse storage instead.
//
//   solve                  A x = b by LU factorization with partial pivoting
//   cholesky               A = L L^T for symmetric positive-definite A (mass and stiffness matrices)
//   eigen_symmetric        A v = lambda v, A symmetric, by cyclic Jacobi rotations
//   eigen_generalized      K v = lambda M v, K symmetric, M symmetric positive-definite: the
//                          vibration problem, with lambda = w^2 and v the mode shape

#include <cstddef>
#include <stdexcept>
#include <vector>

namespace audphys::linalg {

using Vector = std::vector<double>;

// Row-major dense matrix
class Matrix {
public:
	Matrix() = default;
	Matrix(std::size_t rows, std::size_t cols, double fill = 0.0) : r(rows), c(cols), a(rows * cols, fill) {}
	static Matrix identity(std::size_t n);

	std::size_t rows() const { return r; }
	std::size_t cols() const { return c; }
	double& operator()(std::size_t i, std::size_t j) { return a[i * c + j]; }
	double operator()(std::size_t i, std::size_t j) const { return a[i * c + j]; }

	Matrix transpose() const;
	Vector column(std::size_t j) const;

private:
	std::size_t r = 0, c = 0;
	std::vector<double> a;
};

Matrix operator*(const Matrix& A, const Matrix& B);
Vector operator*(const Matrix& A, const Vector& x);
Matrix operator+(const Matrix& A, const Matrix& B);
Matrix operator*(double s, const Matrix& A);

// Solve A x = b. Throws std::runtime_error if A is singular to working precision.
Vector solve(const Matrix& A, const Vector& b);
double determinant(const Matrix& A);

// Lower-triangular L with A = L L^T. Throws std::runtime_error if A is not positive-definite.
Matrix cholesky(const Matrix& A);

// Eigenvalues in ascending order; eigenvectors as the matching columns of `vectors`, orthonormal.
// The symmetric solvers throw std::invalid_argument for a matrix that is not symmetric.
void eigen_symmetric(const Matrix& A, Vector& values, Matrix& vectors);
// K v = lambda M v. Eigenvectors are M-orthonormal: v_i^T M v_j = delta_ij ("mass-normalized").
void eigen_generalized(const Matrix& K, const Matrix& M, Vector& values, Matrix& vectors);

} // namespace audphys::linalg
