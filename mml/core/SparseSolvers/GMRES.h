///////////////////////////////////////////////////////////////////////////////////////////
// GMRES.h - Generalized Minimal Residual solver for general sparse systems
///////////////////////////////////////////////////////////////////////////////////////////
// Part of MinimalMathLibrary - PDE Solver Module
//
// GMRES solves Ax = b for general sparse matrices by minimizing the residual
// norm over a Krylov subspace. It's more robust than BiCGSTAB for difficult
// problems but requires more memory.
//
// Algorithm: Restarted GMRES(m) with modified Gram-Schmidt
// 1. r₀ = b - Ax₀
// 2. v₁ = r₀ / ||r₀||
// 3. For j = 1, ..., m:
//    a. w = A * M⁻¹ * vⱼ
//    b. For i = 1, ..., j:
//       hᵢⱼ = (w, vᵢ)
//       w = w - hᵢⱼ * vᵢ
//    c. hⱼ₊₁,ⱼ = ||w||
//    d. vⱼ₊₁ = w / hⱼ₊₁,ⱼ
//    e. Apply Givens rotations to H
//    f. Check convergence
// 4. Solve Hy = g (upper triangular)
// 5. x = x₀ + M⁻¹ * V * y
// 6. If not converged, restart with new x₀ = x
//
// The preconditioner is on the right side, so the minimized residual is that of the system itself
// and the iteration stops by the documented criterion.
//
// Memory: O(n * m) for basis vectors
// Convergence: Guaranteed to converge in at most n iterations (without restart)
///////////////////////////////////////////////////////////////////////////////////////////

#ifndef MML_CORE_SPARSE_SOLVERS_GMRES_H
#define MML_CORE_SPARSE_SOLVERS_GMRES_H

#include "IterativeSolverBase.h"
#include <algorithm>
#include <cmath>

namespace MML::SparseSolvers {

template<MMLReal T>
class GMRES : public IterativeSolverBase<T> {
    using Base = IterativeSolverBase<T>;
    using Base::config_;
    using Base::callback_;
    using Base::preconditioner_;
    
    int restart_ = 30;  // Restart parameter (Krylov subspace dimension)
    
public:
    GMRES() = default;
    explicit GMRES(int restart) : restart_(restart) {}
    
    void setRestart(int m) { restart_ = m; }
    int restart() const { return restart_; }

	protected:
		const char* algorithmName() const noexcept override { return "GMRES"; }
		KrylovResult<T> solveImpl(const SparseMatrixCSR<T>& A, const Vector<T>& b, Vector<T>& x) override {
			KrylovResult<T> result;

			// Validate input
			if (!this->validateInput(A, b, x) || restart_ <= 0) {
				result.status = AlgorithmStatus::InvalidInput;
				result.error_message = "GMRES requires matching dimensions and a positive restart size";
				return result;
			}

			const int n = A.rows();
			const int m = std::min(restart_, n); // Krylov subspace dimension
			const T bnorm = norm2(b);

			if (config_.verbose) {
				std::cout << "GMRES: n=" << n << ", restart=" << restart_ << ", m=" << m << "\n";
			}

			// Handle zero RHS
			if (bnorm == T(0) || bnorm < config_.absTolerance) {
				std::fill(x.begin(), x.end(), T(0));
				result.status = AlgorithmStatus::Success;
				result.iterations_used = 0;
				result.residualNorm = T(0);
				result.relativeResidual = T(0);
				result.error_message = "Zero RHS";
				return result;
			}

			// Allocate Arnoldi vectors: V[0:m+1] vectors of size n
			std::vector<Vector<T>> V(m + 1, Vector<T>(n));

			// Hessenberg matrix H[0:m+1, 0:m]
			std::vector<Vector<T>> H(m + 1, Vector<T>(m, T(0)));

			// Givens rotation parameters
			Vector<T> cs(m); // Cosines
			Vector<T> sn(m); // Sines

			// RHS for least squares problem
			Vector<T> g(m + 1);

			// Solution in Krylov basis
			Vector<T> y(m);

			// Work vectors
			Vector<T> w(n);
			Vector<T> tmp(n);

			int totalIter = 0;
			T rnorm = T(0);

			// Outer restart loop
			while (true) {
				// Compute initial residual: r = b - Ax
				Vector<T> r = residual(A, x, b);
				rnorm = norm2(r);

				this->reportProgress(totalIter, rnorm);

				// Check if already converged
				if (this->checkConvergence(rnorm, bnorm)) {
					result.status = AlgorithmStatus::Success;
					result.iterations_used = totalIter;
					result.residualNorm = rnorm;
					result.relativeResidual = rnorm / bnorm;
					result.error_message = "Converged";
					return result;
				}
				if (totalIter >= config_.maxIterations)
					break;

				// v₁ = r / ||r||
				for (int i = 0; i < n; ++i) {
					V[0][i] = r[i] / rnorm;
				}

				// Initialize g = [||r||, 0, 0, ...]
				std::fill(g.begin(), g.end(), T(0));
				g[0] = rnorm;

				// Reset Hessenberg matrix
				for (auto& row : H) {
					std::fill(row.begin(), row.end(), T(0));
				}

				int j;
				bool singular = false;
				for (j = 0; j < m && totalIter < config_.maxIterations; ++j) {
					++totalIter;

					if (config_.verbose) {
						std::cout << "  j=" << j << ", m=" << m << "\n";
					}

					// Arnoldi step for the right-preconditioned operator AM⁻¹
					preconditioner_->apply(V[j], tmp);
					w = A * tmp;
					const T operatorVectorNorm = norm2(w);

					// Modified Gram-Schmidt orthogonalization
					for (int i = 0; i <= j; ++i) {
						H[i][j] = dot(w, V[i]);
						axpy(-H[i][j], V[i], w);
					}

					H[j + 1][j] = norm2(w);

					// Debug: Check orthogonality
					if (config_.verbose) {
						T ortho = T(0);
						for (int i = 0; i <= j; ++i) {
							ortho += std::abs(dot(w, V[i]));
						}
						std::cout << "  Orthogonality check: " << ortho << "\n";
						std::cout << "  H[" << j + 1 << "][" << j << "] = " << H[j + 1][j] << "\n";
					}

					// Check for breakdown (H[j+1][j] ≈ 0 means Krylov subspace exhausted)
					// This is "lucky breakdown" - exact solution lies in the current subspace
					// Arnoldi acts on unit vectors; its scale belongs to A M^-1, not the RHS.
					const T breakdown_tol = PrecisionValues<T>::KrylovBreakdownThreshold * operatorVectorNorm;
					if (H[j + 1][j] <= breakdown_tol) {
						if (config_.verbose) {
							std::cout << "  Breakdown: H[" << j + 1 << "][" << j << "] = " << H[j + 1][j] << " < " << breakdown_tol << "\n";
						}

						// Apply previous Givens rotations to column j of H
						for (int i = 0; i < j; ++i) {
							T temp = cs[i] * H[i][j] + sn[i] * H[i + 1][j];
							H[i + 1][j] = -sn[i] * H[i][j] + cs[i] * H[i + 1][j];
							H[i][j] = temp;
						}

						// For breakdown: H[j+1][j] is ~0, so Givens rotation for row j
						// is essentially identity (c=1, s=0 if H[j][j] > 0)
						// Just ensure H[j+1][j] is exactly 0
						H[j + 1][j] = T(0);

						if (!(std::abs(H[j][j]) > breakdown_tol)) {
							// The new column is zero up to rounding, so the operator is singular. Leave the
							// column out: dividing by H[j][j] would add a huge meaningless correction.
							singular = true;
							break;
						}
						cs[j] = T(1);
						sn[j] = T(0);
						// g[j+1] stays 0, no update needed

						if (config_.verbose) {
							std::cout << "  Lucky breakdown: including iteration j=" << j << "\n";
						}
						++j; // Include this iteration
						break;
					}

					// v[j+1] = w / H[j+1][j]
					for (int i = 0; i < n; ++i) {
						V[j + 1][i] = w[i] / H[j + 1][j];
					}

					// Apply previous Givens rotations to column j of H
					for (int i = 0; i < j; ++i) {
						T temp = cs[i] * H[i][j] + sn[i] * H[i + 1][j];
						H[i + 1][j] = -sn[i] * H[i][j] + cs[i] * H[i + 1][j];
						H[i][j] = temp;
					}

					// Compute Givens rotation for row j
					generateGivens(H[j][j], H[j + 1][j], cs[j], sn[j]);

					// Apply Givens rotation to column j
					H[j][j] = cs[j] * H[j][j] + sn[j] * H[j + 1][j];
					H[j + 1][j] = T(0);

					// Apply Givens rotation to g
					T temp = cs[j] * g[j] + sn[j] * g[j + 1];
					g[j + 1] = -sn[j] * g[j] + cs[j] * g[j + 1];
					g[j] = temp;

					// Residual estimate
					rnorm = std::abs(g[j + 1]);

					if (config_.verbose) {
						std::cout << "  After Givens: g[" << j + 1 << "] = " << g[j + 1] << "\n";
					}

					this->reportProgress(totalIter, rnorm);

					// Check convergence
					if (this->checkConvergence(rnorm, bnorm)) {
						if (config_.verbose) {
							std::cout << "  CONVERGED at j=" << j << ", rnorm=" << rnorm << "\n";
						}
						++j; // Include this iteration in solution
						break;
					}
				}

				if (config_.verbose) {
					std::cout << "  Exited inner loop: j=" << j << ", totalIter=" << totalIter << "\n";
				}

				// Solve upper triangular system Hy = g
				if (config_.verbose) {
					std::cout << "  H diagonal: [";
					for (int i = 0; i < j; ++i) {
						std::cout << H[i][i] << (i < j - 1 ? ", " : "");
					}
					std::cout << "]\n";
					std::cout << "  g = [";
					for (int i = 0; i < j; ++i) {
						std::cout << g[i] << (i < j - 1 ? ", " : "");
					}
					std::cout << "]\n";
				}

				for (int i = j - 1; i >= 0; --i) {
					y[i] = g[i];
					for (int k = i + 1; k < j; ++k) {
						y[i] -= H[i][k] * y[k];
					}
					T rowScale = T(0);
					for (int k = i; k < j; ++k)
						rowScale = std::max(rowScale, std::abs(H[i][k]));
					if (!std::isfinite(H[i][i]) ||
							std::abs(H[i][i]) <= PrecisionValues<T>::Eps * std::abs(rowScale)) {
						result.status = AlgorithmStatus::NumericalInstability;
						result.iterations_used = totalIter;
						result.error_message = "GMRES breakdown: singular projected triangular system";
						return result;
					}
					y[i] /= H[i][i];
				}

				if (config_.verbose) {
					std::cout << "  y = [";
					for (int i = 0; i < j; ++i) {
						std::cout << y[i] << (i < j - 1 ? ", " : "");
					}
					std::cout << "]\n";
				}

				// Update solution: x = x + M⁻¹ * (V * y)
				if (j > 0) {
					std::fill(w.begin(), w.end(), T(0));
					for (int i = 0; i < j; ++i) {
						axpy(y[i], V[i], w);
					}
					preconditioner_->apply(w, tmp);
					axpy(T(1), tmp, x);
				}

				// Check convergence (true residual)
				r = residual(A, x, b);
				rnorm = norm2(r);

				if (this->checkConvergence(rnorm, bnorm)) {
					result.status = AlgorithmStatus::Success;
					result.iterations_used = totalIter;
					result.residualNorm = rnorm;
					result.relativeResidual = rnorm / bnorm;
					result.error_message = "Converged";
					return result;
				}
				if (singular) {
					result.status = AlgorithmStatus::NumericalInstability;
					result.iterations_used = totalIter;
					result.residualNorm = rnorm;
					result.relativeResidual = rnorm / bnorm;
					result.error_message = "GMRES breakdown: the matrix or the preconditioner is singular";
					return result;
				}
			}

			// Did not converge
			result.status = AlgorithmStatus::MaxIterationsExceeded;
			result.iterations_used = totalIter;
			result.residualNorm = rnorm;
			result.relativeResidual = rnorm / bnorm;
			result.error_message = "Maximum iterations reached";
			return result;
		}

private:
    // Compute Givens rotation coefficients to zero out b
    // After rotation: [c  s; -s c] * [a; b] = [r; 0] where r = sqrt(a^2 + b^2) >= 0
    static void generateGivens(T a, T b, T& c, T& s) {
        if (b == T(0)) {
            c = (a >= T(0)) ? T(1) : T(-1);
            s = T(0);
        } else if (a == T(0)) {
            c = T(0);
            s = (b >= T(0)) ? T(1) : T(-1);
        } else if (std::abs(b) > std::abs(a)) {
            T tau = a / b;
            T temp = std::sqrt(T(1) + tau * tau);
            s = T(1) / temp;
            if (b < T(0)) s = -s;
            c = s * tau;
        } else {
            T tau = b / a;
            T temp = std::sqrt(T(1) + tau * tau);
            c = T(1) / temp;
            if (a < T(0)) c = -c;
            s = c * tau;
        }
    }
};

// Convenience function
template<MMLReal T>
KrylovResult<T> solveGMRES(const SparseMatrixCSR<T>& A, const Vector<T>& b, Vector<T>& x, int restart = 30,
													 const SolverConfig<T>& config = SolverConfig<T>()) {
	GMRES<T> solver(restart);
	solver.setConfig(config);
	return solver.solve(A, b, x);
}

template<MMLReal T, typename PrecType>
KrylovResult<T> solveGMRES(const SparseMatrixCSR<T>& A, const Vector<T>& b, Vector<T>& x, std::shared_ptr<PrecType> prec, int restart = 30,
													 const SolverConfig<T>& config = SolverConfig<T>()) {
	GMRES<T> solver(restart);
	solver.setConfig(config);
	solver.setPreconditioner(prec);
	return solver.solve(A, b, x);
}

} // namespace MML::SparseSolvers

#endif // MML_CORE_SPARSE_SOLVERS_GMRES_H
