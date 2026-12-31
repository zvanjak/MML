#ifndef MML_EIGEN_HESSENBERG_REDUCTION_H
#define MML_EIGEN_HESSENBERG_REDUCTION_H

#include <mml/MMLBase.h>
#include <mml/base/Vector/Vector.h>
#include <mml/base/Matrix/Matrix.h>
#include <mml/base/BaseUtils.h>
#include <algorithm>
#include <cmath>

namespace MML {
	// =========================================================================
	// HESSENBERG REDUCTION - Canonical implementation
	// MatrixAlg::ReduceToHessenberg() delegates to this
	// =========================================================================

	/// @struct HessenbergResult
	/// @brief Result of Hessenberg reduction: H = Q^T * A * Q
	struct HessenbergResult {
		Matrix<Real> H; // Upper Hessenberg matrix
		Matrix<Real> Q; // Orthogonal transformation matrix

		HessenbergResult(int n)
			: H(n, n)
			, Q(n, n) {}
	};

	/// Balance a square matrix in place: A := D^-1 A D with powers of two in D, so that no digits change.
	/// Rows and columns of very different size otherwise cost the QR iteration its small eigenvalues.
	/// Eigenvectors of the original matrix are D times those of the balanced one.
	/// Reference: Parlett and Reinsch (1969) with the 2-norm of James, Langou and Lowery (2014), LAPACK xGEBAL.
	/// @return The diagonal of D
	inline Vector<Real> BalanceMatrix(Matrix<Real>& A) {
		const int n = A.rows();
		Vector<Real> scale(n, Real(1));
		bool changed = true;
		while (changed) {
			changed = false;
			for (int i = 0; i < n; i++) {
				Real column = 0, row = 0;
				for (int j = 0; j < n; j++) {
					if (j == i) continue;
					column = std::hypot(column, A(j, i));
					row = std::hypot(row, A(i, j));
				}
				if (column == Real(0) || row == Real(0) || !std::isfinite(column) || !std::isfinite(row))
					continue;
				// column * f = row / f for the power of two nearest to f = sqrt(row / column)
				const int power = static_cast<int>(std::lround((std::log2(row) - std::log2(column)) / 2));
				const Real newColumn = std::scalbn(column, power), newRow = std::scalbn(row, -power);
				const Real newScale = std::scalbn(scale[i], power);
				if (power == 0 || !(newColumn + newRow < Real(0.95) * (column + row)) || !std::isnormal(newScale))
					continue;
				bool exact = true;
				for (int j = 0; j < n && exact; j++) {
					if (j == i) continue;
					const Real inColumn = std::scalbn(A(j, i), power), inRow = std::scalbn(A(i, j), -power);
					exact = (inColumn == Real(0) || std::isnormal(inColumn)) && (inColumn == Real(0)) == (A(j, i) == Real(0))
						&& (inRow == Real(0) || std::isnormal(inRow)) && (inRow == Real(0)) == (A(i, j) == Real(0));
				}
				if (!exact) continue;
				for (int j = 0; j < n; j++) {
					if (j == i) continue;
					A(j, i) = std::scalbn(A(j, i), power);
					A(i, j) = std::scalbn(A(i, j), -power);
				}
				scale[i] = newScale;
				changed = true;
			}
		}
		return scale;
	}

	/// Reduce matrix A to upper Hessenberg form using Householder reflections.
	///
	/// This is the CANONICAL implementation used by all eigen solvers.
	/// MatrixAlg::ReduceToHessenberg() delegates to this function.
	inline HessenbergResult ReduceToHessenberg(const Matrix<Real>& A) {
		if (A.rows() != A.cols())
			throw MatrixDimensionError("ReduceToHessenberg: matrix must be square", A.rows(), A.cols(), -1, -1);
		int n = A.rows();
		for (int i = 0; i < n; ++i)
			for (int j = 0; j < n; ++j)
				if (!std::isfinite(A(i, j)))
					throw MatrixNumericalError("ReduceToHessenberg: non-finite input matrix");
		HessenbergResult result(n);
		if (n == 0) return result;

		if (n <= 2) {
			result.H = A;
			result.Q = Matrix<Real>::Identity(n);
			return result;
		}

		// Copy A to H (we'll transform H in place)
		result.H = A;
		// Initialize Q as identity
		result.Q = Matrix<Real>::Identity(n);

		// Temporary storage for Householder vector
		Vector<Real> v(n);

		// For each column k, zero out elements below the subdiagonal
		for (int k = 0; k < n - 2; k++) {
			Real columnScale = 0;
			for (int i = k + 1; i < n; i++)
				columnScale = std::max(columnScale, std::abs(result.H(i, k)));

			if (columnScale == Real{0}) // tol-ok: exact structural zero; nonzero columns must be reduced at every scale.
				continue;

			// Dimensionless Householder construction (Golub & Van Loan, section 5.1).
			Real normSquared = 0;
			for (int i = k + 1; i < n; i++) {
				v[i] = result.H(i, k) / columnScale;
				normSquared += v[i] * v[i];
			}
			Real sigma = std::sqrt(normSquared);
			if (v[k + 1] > Real{0})
				sigma = -sigma;
			const Real subdiagonal = sigma * columnScale;
			if (!std::isfinite(subdiagonal))
				throw MatrixNumericalError("ReduceToHessenberg: transformed subdiagonal is not representable");

			v[k + 1] -= sigma;
			Real vNormSq = v[k + 1] * v[k + 1];
			for (int i = k + 2; i < n; i++)
				vNormSq += v[i] * v[i];
			const Real vNorm = std::sqrt(vNormSq);
			for (int i = k + 1; i < n; i++)
				v[i] /= vNorm;

			// Scale each projection and fuse the update so an intermediate need not fit in Real.
			for (int j = k + 1; j < n; j++) {
				Real scale = 0;
				for (int i = k + 1; i < n; i++)
					scale = std::max(scale, std::abs(result.H(i, j)));
				if (scale == Real{0}) // tol-ok: exact zero segment has no Householder projection.
					continue;
				Real dot = 0;
				for (int i = k + 1; i < n; i++)
					dot += v[i] * (result.H(i, j) / scale);

				for (int i = k + 1; i < n; i++) {
					result.H(i, j) = std::fma(-Real{2} * v[i] * dot, scale, result.H(i, j));
					if (!std::isfinite(result.H(i, j)))
						throw MatrixNumericalError("ReduceToHessenberg: left transformation is not representable");
				}
			}

			for (int i = 0; i < n; i++) {
				Real scale = 0;
				for (int j = k + 1; j < n; j++)
					scale = std::max(scale, std::abs(result.H(i, j)));
				if (scale == Real{0}) // tol-ok: exact zero segment has no Householder projection.
					continue;
				Real dot = 0;
				for (int j = k + 1; j < n; j++)
					dot += (result.H(i, j) / scale) * v[j];

				for (int j = k + 1; j < n; j++) {
					result.H(i, j) = std::fma(-Real{2} * dot * v[j], scale, result.H(i, j));
					if (!std::isfinite(result.H(i, j)))
						throw MatrixNumericalError("ReduceToHessenberg: right transformation is not representable");
				}
			}

			// Accumulate the same unit-vector reflection in Q.
			for (int i = 0; i < n; i++) {
				Real dot = 0.0;
				for (int j = k + 1; j < n; j++)
					dot += result.Q(i, j) * v[j];

				for (int j = k + 1; j < n; j++)
					result.Q(i, j) -= Real{2} * dot * v[j];
			}

			// After applying transformation, H(k+1, k) should be sigma
			// and H(k+2:n-1, k) should be 0
			// Clean up the zeros explicitly
			result.H(k + 1, k) = subdiagonal;
			for (int i = k + 2; i < n; i++)
				result.H(i, k) = 0.0;
		}

		return result;
	}


} // namespace MML

#endif // MML_EIGEN_HESSENBERG_REDUCTION_H
