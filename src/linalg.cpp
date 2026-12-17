#include "audphys/linalg.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <string>

namespace audphys::linalg {

namespace {

void require_square(const Matrix& A, const char* who) {
	if (A.rows() != A.cols()) throw std::invalid_argument(std::string(who) + ": matrix must be square");
}

// Symmetric to rounding: the symmetric solvers read both triangles and would quietly return
// meaningless eigenpairs for a matrix that is not
void require_symmetric(const Matrix& A, const char* who) {
	double top = 0.0;
	for (std::size_t i = 0; i < A.rows(); ++i)
		for (std::size_t j = 0; j < A.cols(); ++j) top = std::max(top, std::abs(A(i, j)));
	for (std::size_t i = 0; i < A.rows(); ++i)
		for (std::size_t j = i + 1; j < A.cols(); ++j)
			if (std::abs(A(i, j) - A(j, i)) > 1e-10 * top) throw std::invalid_argument(std::string(who) + ": matrix must be symmetric");
}

// LU factorization with partial pivoting, in place: A becomes L (unit diagonal, below) and U
// (on and above the diagonal); perm records the row swaps. Returns the sign of the permutation,
// or 0 if A is singular to working precision.
// Singular means a pivot lost to rounding against the size of its own row: an equation whose
// entries are all tiny (a row in other units, or scaled by 1e-20) is not singular for that.
int lu(Matrix& A, std::vector<std::size_t>& perm) {
	const std::size_t n = A.rows();
	perm.resize(n);
	std::iota(perm.begin(), perm.end(), 0);
	std::vector<double> row_scale(n, 0.0);
	for (std::size_t i = 0; i < n; ++i)
		for (std::size_t j = 0; j < n; ++j) row_scale[i] = std::max(row_scale[i], std::abs(A(i, j)));
	int sign = 1;
	for (std::size_t k = 0; k < n; ++k) {
		// Pivot: the largest entry in column k at or below the diagonal keeps the multipliers
		// |l_ik| <= 1, which is what keeps rounding error from growing
		std::size_t p = k;
		for (std::size_t i = k + 1; i < n; ++i) if (std::abs(A(i, k)) > std::abs(A(p, k))) p = i;
		if (std::abs(A(p, k)) <= 64.0 * std::numeric_limits<double>::epsilon() * row_scale[perm[p]]) return 0;
		if (p != k) {
			for (std::size_t j = 0; j < n; ++j) std::swap(A(p, j), A(k, j));
			std::swap(perm[p], perm[k]);
			sign = -sign;
		}
		for (std::size_t i = k + 1; i < n; ++i) {
			const double l = A(i, k) / A(k, k);
			A(i, k) = l;
			for (std::size_t j = k + 1; j < n; ++j) A(i, j) -= l * A(k, j);
		}
	}
	return sign;
}

} // namespace

Matrix Matrix::identity(std::size_t n) {
	Matrix I(n, n);
	for (std::size_t i = 0; i < n; ++i) I(i, i) = 1.0;
	return I;
}

Matrix Matrix::transpose() const {
	Matrix T(c, r);
	for (std::size_t i = 0; i < r; ++i)
		for (std::size_t j = 0; j < c; ++j) T(j, i) = (*this)(i, j);
	return T;
}

Vector Matrix::column(std::size_t j) const {
	Vector v(r);
	for (std::size_t i = 0; i < r; ++i) v[i] = (*this)(i, j);
	return v;
}

Matrix operator*(const Matrix& A, const Matrix& B) {
	if (A.cols() != B.rows()) throw std::invalid_argument("Matrix * Matrix: sizes do not match");
	Matrix C(A.rows(), B.cols());
	for (std::size_t i = 0; i < A.rows(); ++i)
		for (std::size_t k = 0; k < A.cols(); ++k) {
			const double aik = A(i, k);
			for (std::size_t j = 0; j < B.cols(); ++j) C(i, j) += aik * B(k, j);
		}
	return C;
}

Vector operator*(const Matrix& A, const Vector& x) {
	if (A.cols() != x.size()) throw std::invalid_argument("Matrix * Vector: sizes do not match");
	Vector y(A.rows(), 0.0);
	for (std::size_t i = 0; i < A.rows(); ++i)
		for (std::size_t j = 0; j < A.cols(); ++j) y[i] += A(i, j) * x[j];
	return y;
}

Matrix operator+(const Matrix& A, const Matrix& B) {
	if (A.rows() != B.rows() || A.cols() != B.cols()) throw std::invalid_argument("Matrix + Matrix: sizes do not match");
	Matrix C(A.rows(), A.cols());
	for (std::size_t i = 0; i < A.rows(); ++i)
		for (std::size_t j = 0; j < A.cols(); ++j) C(i, j) = A(i, j) + B(i, j);
	return C;
}

Matrix operator*(double s, const Matrix& A) {
	Matrix C = A;
	for (std::size_t i = 0; i < A.rows(); ++i)
		for (std::size_t j = 0; j < A.cols(); ++j) C(i, j) *= s;
	return C;
}

Vector solve(const Matrix& A_in, const Vector& b) {
	require_square(A_in, "solve");
	const std::size_t n = A_in.rows();
	if (b.size() != n) throw std::invalid_argument("solve: b has the wrong length");
	Matrix A = A_in;
	std::vector<std::size_t> perm;
	if (lu(A, perm) == 0) throw std::runtime_error("solve: matrix is singular");
	// L y = P b (forward substitution), then U x = y (back substitution)
	Vector x(n);
	for (std::size_t i = 0; i < n; ++i) {
		double s = b[perm[i]];
		for (std::size_t j = 0; j < i; ++j) s -= A(i, j) * x[j];
		x[i] = s;
	}
	for (std::size_t i = n; i-- > 0;) {
		double s = x[i];
		for (std::size_t j = i + 1; j < n; ++j) s -= A(i, j) * x[j];
		x[i] = s / A(i, i);
	}
	return x;
}

double determinant(const Matrix& A_in) {
	require_square(A_in, "determinant");
	Matrix A = A_in;
	std::vector<std::size_t> perm;
	const int sign = lu(A, perm);
	if (sign == 0) return 0.0;
	double d = sign;
	for (std::size_t i = 0; i < A.rows(); ++i) d *= A(i, i);
	return d;
}

Matrix cholesky(const Matrix& A) {
	require_square(A, "cholesky");
	const std::size_t n = A.rows();
	Matrix L(n, n);
	for (std::size_t j = 0; j < n; ++j) {
		double d = A(j, j);
		for (std::size_t k = 0; k < j; ++k) d -= L(j, k) * L(j, k);
		if (!(d > 0.0)) throw std::runtime_error("cholesky: matrix is not positive-definite");
		L(j, j) = std::sqrt(d);
		for (std::size_t i = j + 1; i < n; ++i) {
			double s = A(i, j);
			for (std::size_t k = 0; k < j; ++k) s -= L(i, k) * L(j, k);
			L(i, j) = s / L(j, j);
		}
	}
	return L;
}

// Cyclic Jacobi: repeatedly pick an off-diagonal entry a_pq and rotate rows/columns p and q by the
// angle that makes it zero. Each rotation lowers the sum of squares of the off-diagonal entries,
// which converges quadratically to zero, leaving the eigenvalues on the diagonal. Slower than
// tridiagonalization + QR for big matrices, but simple and accurate to full precision for every
// eigenvalue, small ones included.
void eigen_symmetric(const Matrix& A_in, Vector& values, Matrix& vectors) {
	require_square(A_in, "eigen_symmetric");
	require_symmetric(A_in, "eigen_symmetric");
	const std::size_t n = A_in.rows();
	Matrix A = A_in;
	Matrix V = Matrix::identity(n);
	for (int sweep = 0; sweep < 100; ++sweep) {
		double off = 0.0, total = 0.0;
		for (std::size_t i = 0; i < n; ++i)
			for (std::size_t j = 0; j < n; ++j) {
				total += A(i, j) * A(i, j);
				if (i != j) off += A(i, j) * A(i, j);
			}
		if (off <= 1e-30 * total) break;
		for (std::size_t p = 0; p + 1 < n; ++p)
			for (std::size_t q = p + 1; q < n; ++q) {
				const double apq = A(p, q);
				if (apq == 0.0) continue;
				// Rotation angle: tan(2 theta) = 2 a_pq / (a_qq - a_pp); t = tan(theta), the smaller root
				const double theta = (A(q, q) - A(p, p)) / (2.0 * apq);
				const double t = (theta >= 0.0 ? 1.0 : -1.0) / (std::abs(theta) + std::sqrt(theta * theta + 1.0));
				const double c = 1.0 / std::sqrt(t * t + 1.0), s = t * c;
				for (std::size_t k = 0; k < n; ++k) {  // columns p, q
					const double akp = A(k, p), akq = A(k, q);
					A(k, p) = c * akp - s * akq;
					A(k, q) = s * akp + c * akq;
				}
				for (std::size_t k = 0; k < n; ++k) {  // rows p, q
					const double apk = A(p, k), aqk = A(q, k);
					A(p, k) = c * apk - s * aqk;
					A(q, k) = s * apk + c * aqk;
				}
				for (std::size_t k = 0; k < n; ++k) {
					const double vkp = V(k, p), vkq = V(k, q);
					V(k, p) = c * vkp - s * vkq;
					V(k, q) = s * vkp + c * vkq;
				}
			}
	}
	// Sort ascending
	std::vector<std::size_t> order(n);
	std::iota(order.begin(), order.end(), 0);
	std::sort(order.begin(), order.end(), [&](std::size_t i, std::size_t j) { return A(i, i) < A(j, j); });
	values.assign(n, 0.0);
	vectors = Matrix(n, n);
	for (std::size_t k = 0; k < n; ++k) {
		values[k] = A(order[k], order[k]);
		for (std::size_t i = 0; i < n; ++i) vectors(i, k) = V(i, order[k]);
	}
}

// With M = L L^T, K v = lambda M v becomes the ordinary symmetric problem
//     C y = lambda y,   C = L^-1 K L^-T,   v = L^-T y
// and orthonormal y give M-orthonormal v.
void eigen_generalized(const Matrix& K, const Matrix& M, Vector& values, Matrix& vectors) {
	require_square(K, "eigen_generalized");
	if (M.rows() != K.rows() || M.cols() != K.cols()) throw std::invalid_argument("eigen_generalized: K and M differ in size");
	require_symmetric(K, "eigen_generalized");
	require_symmetric(M, "eigen_generalized");
	const std::size_t n = K.rows();
	const Matrix L = cholesky(M);
	// X = L^-1 K (forward substitution, column by column), then C = X L^-T = (L^-1 X^T)^T
	auto forward = [&](const Matrix& B) {
		Matrix X(n, B.cols());
		for (std::size_t c = 0; c < B.cols(); ++c)
			for (std::size_t i = 0; i < n; ++i) {
				double s = B(i, c);
				for (std::size_t k = 0; k < i; ++k) s -= L(i, k) * X(k, c);
				X(i, c) = s / L(i, i);
			}
		return X;
	};
	Matrix C = forward(forward(K).transpose());
	for (std::size_t i = 0; i < n; ++i)  // symmetrize away rounding
		for (std::size_t j = i + 1; j < n; ++j) C(i, j) = C(j, i) = 0.5 * (C(i, j) + C(j, i));
	Matrix Y;
	eigen_symmetric(C, values, Y);
	// v = L^-T y (back substitution)
	vectors = Matrix(n, n);
	for (std::size_t c = 0; c < n; ++c)
		for (std::size_t i = n; i-- > 0;) {
			double s = Y(i, c);
			for (std::size_t k = i + 1; k < n; ++k) s -= L(k, i) * vectors(k, c);
			vectors(i, c) = s / L(i, i);
		}
}

} // namespace audphys::linalg
