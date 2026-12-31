///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        MMLSingularityHandling.h                                            ///
///  Description: Shared singularity policy and safe arithmetic helpers               ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see LICENSE.md)                                         ///
///                                                                                   ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_SINGULARITY_HANDLING_H
#define MML_SINGULARITY_HANDLING_H

#include <mml/MMLBase.h>
#include <mml/MMLExceptions.h>
#include <mml/MMLNumericValidation.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <utility>

namespace MML
{
	/// Policy for handling mathematical singularities.
	enum class SingularityPolicy
	{
		Throw,
		ReturnNaN,
		ReturnInf,
		Clamp,
		ReturnZero
	};

	inline const char* SingularityPolicyToString(SingularityPolicy policy) {
		switch (policy) {
			case SingularityPolicy::Throw:      return "Throw";
			case SingularityPolicy::ReturnNaN:  return "ReturnNaN";
			case SingularityPolicy::ReturnInf:  return "ReturnInf";
			case SingularityPolicy::Clamp:      return "Clamp";
			case SingularityPolicy::ReturnZero: return "ReturnZero";
			default:                            return "Unknown";
		}
	}

	namespace Singularity
	{
		/// Default tolerance for singularity detection, adapted to the Real type.
		static constexpr Real DEFAULT_SINGULARITY_TOL = Precision::NumericalZeroThreshold;

		/// Default behavior when a singular operation is encountered.
		static constexpr SingularityPolicy DEFAULT_POLICY = SingularityPolicy::Throw;

		inline void RequireMatrixPolicy(SingularityPolicy policy) {
			switch (policy) {
			case SingularityPolicy::Throw:
			case SingularityPolicy::ReturnNaN:
			case SingularityPolicy::ReturnInf:
			case SingularityPolicy::ReturnZero:
			case SingularityPolicy::Clamp:
				return;
			default:
				throw ArgumentError("Unknown singularity policy");
			}
		}

		template<int N, class TVector>
		void RequireFiniteCoordinates(const TVector& pos, const char* context) {
			for (int i = 0; i < N; ++i)
				if (!std::isfinite(pos[i]))
					throw DomainError(std::string(context) + ": nonfinite coordinates");
		}

		template<class TMatrix>
		void RequireFiniteMatrix(const TMatrix& matrix, const char* context) {
			for (int i = 0; i < matrix.rows(); ++i)
				for (int j = 0; j < matrix.cols(); ++j)
					if (!std::isfinite(matrix(i, j)))
						throw DomainError(std::string(context) + ": nonfinite matrix");
		}

		template<class TMatrix>
		void RequireSymmetricMatrix(const TMatrix& matrix, const char* context) {
			RequireFiniteMatrix(matrix, context);
			if (matrix.rows() != matrix.cols())
				throw DomainError(std::string(context) + ": matrix must be square");
			Real scale = 0;
			for (int i = 0; i < matrix.rows(); ++i)
				for (int j = 0; j < matrix.cols(); ++j)
					scale = std::max(scale, std::abs(matrix(i,j)));
			if (scale != 0)
				for (int i = 0; i < matrix.rows(); ++i)
					for (int j = i + 1; j < matrix.cols(); ++j)
						if (std::abs(matrix(i,j)/scale - matrix(j,i)/scale) > Precision::IsMatrixSymmetricTolerance)
							throw DomainError(std::string(context) + ": matrix must be symmetric");
		}

		/// Explicit sentinel for a singular fixed-size real matrix, never an inverse.
		/// Clamp cannot select a unique inverse and must not silently regularize geometry.
		template<class TMatrix>
		TMatrix MatrixAtSingularity(SingularityPolicy policy, const char* context) {
			Real value;
			switch (policy) {
			case SingularityPolicy::Throw:
				throw SingularMatrixError(context);
			case SingularityPolicy::Clamp:
				throw DomainError(std::string(context) + ": Clamp cannot define a singular matrix inverse");
			case SingularityPolicy::ReturnNaN:
				value = std::numeric_limits<Real>::quiet_NaN();
				break;
			case SingularityPolicy::ReturnInf:
				value = std::numeric_limits<Real>::infinity();
				break;
			case SingularityPolicy::ReturnZero:
				value = 0;
				break;
			default:
				throw ArgumentError("Unknown matrix singularity policy");
			}
			TMatrix result;
			for (int i = 0; i < result.rows(); ++i)
				for (int j = 0; j < result.cols(); ++j)
					result(i, j) = value;
			return result;
		}



		/// |det| = mantissa * 2^exponent; keeps every digit where the determinant itself would underflow or overflow.
		struct ScaledDeterminant
		{
			Real mantissa = 1;
			long exponent = 0;

			void Multiply(Real factor) {
				int factorExponent = 0, carry = 0;
				const Real factorMantissa = std::frexp(std::abs(factor), &factorExponent);
				mantissa = std::frexp(mantissa * factorMantissa, &carry);
				exponent += static_cast<long>(factorExponent) + carry;
			}
		};

		/// Absolute determinant via scaled partial-pivot elimination.
		/// Uses the LU determinant identity (Numerical Recipes, chapter 2).
		/// Avoids determinant underflow/overflow. Each pivot is compared with its own row, as in matrix inversion, so
		/// coordinates in different units do not make a metric singular.
		template<class TMatrix>
		ScaledDeterminant AbsDeterminant(const TMatrix& matrix) {
			RequireFiniteMatrix(matrix, "Metric determinant");
			const int n = matrix.rows();
			if (n != matrix.cols() || n == 0)
				throw ArgumentError("AbsDeterminant requires a nonempty square matrix");
			auto work = matrix;
			ScaledDeterminant result;
			for (int i = 0; i < n; ++i) {
				Real rowScale = 0;
				for (int j = 0; j < n; ++j)
					rowScale = std::max(rowScale, std::abs(matrix(i, j)));
				if (rowScale == 0)
					throw SingularMatrixError("Metric determinant: zero row");
				for (int j = 0; j < n; ++j)
					work(i, j) /= rowScale;
				result.Multiply(rowScale);
			}
			const Real cutoff = Precision::Eps * n;
			for (int col = 0; col < n; ++col) {
				int pivot = col;
				for (int row = col + 1; row < n; ++row)
					if (std::abs(work(row, col)) > std::abs(work(pivot, col)))
						pivot = row;
				if (!(std::abs(work(pivot, col)) > cutoff))
					throw SingularMatrixError("Metric determinant: rank-deficient or numerically singular matrix");
				if (pivot != col)
					for (int j = col; j < n; ++j)
						std::swap(work(col, j), work(pivot, j));
				result.Multiply(work(col, col));
				for (int row = col + 1; row < n; ++row) {
					const Real factor = work(row, col) / work(col, col);
					for (int j = col + 1; j < n; ++j)
						work(row, j) -= factor * work(col, j);
				}
			}
			return result;
		}

		template<class TMatrix>
		Real LogAbsDeterminant(const TMatrix& matrix) {
			const auto determinant = AbsDeterminant(matrix);
			return std::log(determinant.mantissa) + static_cast<Real>(determinant.exponent) * std::log(Real(2));
		}

		inline bool IsNearZero(Real value, Real tol = DEFAULT_SINGULARITY_TOL) {
			return std::abs(value) < tol;
		}

		// Runtime policy/tolerance checks are not followed by MSVC's zero-division analysis.
#if defined(_MSC_VER) && !defined(__clang__)
#pragma warning(push)
#pragma warning(disable: 4723)
#endif
		inline Real SafeDivide(Real numerator, Real denominator,
		                       SingularityPolicy policy = DEFAULT_POLICY,
		                       const char* context = nullptr,
		                       Real tol = DEFAULT_SINGULARITY_TOL)
		{
			RequireMatrixPolicy(policy);
			ValidateTolerance(tol, "SafeDivide");
			ValidateFinite(numerator, "SafeDivide numerator");
			ValidateFinite(denominator, "SafeDivide denominator");
			if (!IsNearZero(denominator, tol)) {
				return numerator / denominator;
			}

			switch (policy)
			{
				case SingularityPolicy::Throw: {
					std::string msg = "Division by near-zero denominator";
					if (context) {
						msg += " in ";
						msg += context;
					}
					msg += " (denominator = " + std::to_string(denominator) + ")";
					throw DomainError(msg);
				}

				case SingularityPolicy::ReturnNaN:
					return std::numeric_limits<Real>::quiet_NaN();

				case SingularityPolicy::ReturnInf:
					return std::signbit(numerator) != std::signbit(denominator) ?
						-std::numeric_limits<Real>::infinity() : std::numeric_limits<Real>::infinity();

				case SingularityPolicy::Clamp: {
					Real clampedDenom = std::copysign(tol, denominator);
					return numerator / clampedDenom;
				}

				case SingularityPolicy::ReturnZero:
					return Real(0);

				default:
					throw ArgumentError("Unknown singularity policy");
			}
		}
#if defined(_MSC_VER) && !defined(__clang__)
#pragma warning(pop)
#endif
	} // namespace Singularity
} // namespace MML

#endif // MML_SINGULARITY_HANDLING_H