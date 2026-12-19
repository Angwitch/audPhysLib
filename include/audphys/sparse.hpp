#pragma once
// ---- Sparse symmetric matrices and the vibration eigenproblem ------------------------------------
//
// Finite-element stiffness K and mass M are large (thousands of unknowns) but each row touches only
// its neighbours. This module stores them sparsely and finds the lowest modes of K v = lambda M v.
//
//   SparseSymmetric     assembled by adding element contributions; only i >= j is stored
//   Factorization       A - s B = L D L^T, rows renumbered (reverse Cuthill-McKee) so that the
//                       nonzeros sit close to the diagonal ("skyline" storage: each row keeps the
//                       stretch from its first nonzero to the diagonal)
//                       The signs of D count eigenvalues: the number of negative entries of D equals
//                       the number of eigenvalues of (A, B) below s (Sylvester's law of inertia).
//   lowest_modes        shift-invert Lanczos with full reorthogonalization: builds a small
//                       tridiagonal matrix whose eigenvalues approach those of (K, M) nearest the shift,
//                       then checks every returned pair by its residual in that transformed problem

#include <cstddef>
#include <limits>
#include <vector>
#include "linalg.hpp"

namespace audphys::linalg {

class SparseSymmetric {
public:
	explicit SparseSymmetric(std::size_t n = 0) : n(n) {}
	std::size_t size() const { return n; }
	// A(i, j) += v and, for i != j, A(j, i) += v. Throws for an index out of range or a value that is
	// not finite (a NaN or inf here would only surface later, as a failed eigen-solve).
	void add(std::size_t i, std::size_t j, double v);
	// Merge duplicate entries. Called automatically by the operations below.
	void compress() const;
	Vector multiply(const Vector& x) const;
	double operator()(std::size_t i, std::size_t j) const;  // slow; for tests
	// Lower triangle by rows: for row i, columns cols[start[i]..start[i+1]) (ascending, last = i if present)
	const std::vector<std::size_t>& row_start() const { compress(); return start; }
	const std::vector<std::size_t>& columns() const { compress(); return col; }
	const std::vector<double>& values() const { compress(); return val; }
	std::size_t nonzeros() const { compress(); return val.size(); }

private:
	std::size_t n;
	mutable std::vector<std::size_t> ti, tj;  // pending triplets (row >= column)
	mutable std::vector<double> tv;
	mutable std::vector<std::size_t> start{ 0 }, col;
	mutable std::vector<double> val;
};

// Reverse Cuthill-McKee renumbering of the sparsity graph of A: perm[new] = old
std::vector<std::size_t> reverse_cuthill_mckee(const SparseSymmetric& A);

class Factorization {
public:
	// A - shift B. Throws std::runtime_error on an exactly zero pivot.
	Factorization(const SparseSymmetric& A, const SparseSymmetric& B, double shift);
	explicit Factorization(const SparseSymmetric& A);
	Vector solve(const Vector& b) const;
	std::size_t negative_pivots() const { return negatives; }
	std::size_t size() const { return n; }
	std::size_t stored() const { return L.size(); }  // skyline entries (memory use)

private:
	void factor();
	std::size_t n = 0, negatives = 0;
	std::vector<std::size_t> perm, inv, first, offset;  // row i holds columns first[i]..i-1 at L[offset[i]..]
	std::vector<double> L, D;
};

// Number of eigenvalues of K v = lambda M v below lambda (M positive-definite)
std::size_t count_eigenvalues_below(const SparseSymmetric& K, const SparseSymmetric& M, double lambda);

struct Modes {
	Vector values;                     // lambda, ascending
	std::vector<Vector> vectors;       // M-orthonormal
	double worst_residual = 0.0;       // max over modes of |T v - theta v|_M / theta, T = (K - s M)^-1 M, theta = 1/(lambda - s)
};

// The `count` lowest eigenpairs. `shift` must lie below every eigenvalue (and away from them); a small
// negative number works for structures with rigid-body modes (lambda = 0). Checked: the factorization
// at the shift must have no negative pivots (none of the eigenvalues lies below it), else
// std::invalid_argument.
// `upper`: when count came from count_eigenvalues_below(K, M, upper), pass that upper too. Every
// returned eigenvalue must then lie below it; one above it means Lanczos missed one (e.g. one copy of
// a repeated eigenvalue), so it restarts with more steps, and throws std::runtime_error if it cannot
// find them all.
Modes lowest_modes(const SparseSymmetric& K, const SparseSymmetric& M, std::size_t count, double shift,
                   double upper = std::numeric_limits<double>::infinity());

// Eigenvalues (ascending) and orthonormal eigenvectors of the symmetric tridiagonal matrix with diagonal
// d and off-diagonal e (e[i] couples i and i + 1): implicit QL with Wilkinson shifts.
void eigen_tridiagonal(Vector d, Vector e, Vector& values, Matrix& vectors);

} // namespace audphys::linalg
