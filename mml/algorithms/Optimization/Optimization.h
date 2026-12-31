///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        Optimization/Optimization.h                                         ///
///  Description: 1D optimization algorithms (Golden Section, Brent's method)         ///
///               Line search and bracketing utilities                                ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see LICENSE.md)                                         ///
///                                                                                   ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_OPTIMIZATION_H
#define MML_OPTIMIZATION_H

#include <mml/MMLBase.h>
#include <algorithm>
#include <mml/MMLExceptions.h>
#include <mml/base/AlgorithmTypes.h>
#include <mml/MMLNumericValidation.h>

#include <mml/interfaces/IFunction.h>
#include <mml/base/Function.h>
#include <mml/base/Function.h>

#include <cmath>
#include <limits>
#include <stdexcept>
#include <type_traits>

namespace MML {
	/// Custom exception for optimization algorithm failures.
	class OptimizationError : public NumericalMethodError {
		int _iterations;

	public:
		explicit OptimizationError(std::string inMessage, int iterations = 0)
				: NumericalMethodError(inMessage)
				, _iterations(iterations) {}

		int iterations() const noexcept { return _iterations; }
	};

	/******************************************************************************/
	/*****            1D Minimization Configuration                           *****/
	/******************************************************************************/

	/// Configuration for 1D minimization algorithms (Golden Section, Brent).
	///
	/// Provides user control over convergence criteria and iteration limits.
	/// All fields have sensible defaults.
	///
	/// @example
	/// Minimization1DConfig config;
	/// config.tolerance = 1e-12;        // Higher precision
	/// config.max_iterations = 200;     // Allow more iterations
	/// auto result = Minimization::BrentMinimize(func, bracket, config);
	struct Minimization1DConfig {
		/// Convergence tolerance for x (default: precision-aware, ~sqrt(eps))
		/// Algorithm converges when bracket width < tolerance
		Real tolerance = PrecisionValues<Real>::OptimizationTolerance;

		/// Maximum number of iterations (default: 100)
		int max_iterations = 100;

		/// Enable verbose output for debugging (default: false)
		bool verbose = false;

		/// Factory method for high-precision configuration
		static Minimization1DConfig HighPrecision() {
			Minimization1DConfig config;
			config.tolerance = PrecisionValues<Real>::OptimizationTolerance;
			config.max_iterations = 500;
			return config;
		}

		/// Factory method for fast (lower precision) configuration
		static Minimization1DConfig Fast() {
			Minimization1DConfig config;
			config.tolerance = Precision::CoarseTolerance;
			config.max_iterations = 30;
			return config;
		}
	};

	/// @brief Struct to hold results from minimization algorithms with diagnostics.
	///
	/// Contains the location of the minimum, the function value at that point,
	/// the number of iterations used, convergence status, and timing information.
	struct [[nodiscard]] Minimization1DResult : IterativeResultBase {
		// === Primary Output ===
		Real xmin = 0.0;		///< Location of the minimum
		Real fmin = 0.0;		///< Function value at the minimum

		// === Convergence Status ===
		int iterations = 0;		///< Number of iterations performed

		// === Diagnostics ===

		Minimization1DResult() = default;
		Minimization1DResult(Real x, Real f, int iter, bool conv = true)
				: xmin(x)
				, fmin(f)
				, iterations(iter) {
			iterations_used = iter;
			converged = conv;
			status = conv ? AlgorithmStatus::Success : AlgorithmStatus::MaxIterationsExceeded;
		}
	};

	/// @brief Struct to hold a bracket around a minimum.
	using MinimizationResult [[deprecated("use Minimization1DResult")]] = Minimization1DResult;

	///
	/// Contains three points (ax, bx, cx) and their function values (fa, fb, fc)
	/// such that bx is between ax and cx, and fb < min(fa, fc).
	/// This guarantees a minimum exists in the interval [ax, cx].
	struct MinimumBracket {
		Real ax, bx, cx; ///< Three points bracketing the minimum
		Real fa, fb, fc; ///< Function values at those points
		bool valid;		 ///< Whether a valid bracket was found

		MinimumBracket()
			: ax(0)
			, bx(0)
			, cx(0)
			, fa(0)
			, fb(0)
			, fc(0)
			, valid(false) {}
	};

	/// @brief Namespace containing function minimization algorithms.
	///
	/// Implements algorithms from Numerical Recipes Chapter 10:
	/// - BracketMinimum: Initially bracketing a minimum (§10.1)
	/// - GoldenSectionSearch: Golden section search in one dimension (§10.2)
	/// - BrentMinimize: Parabolic interpolation and Brent's method (§10.3)
	/// - BrentMinimizeWithDeriv: One-dimensional search with first derivatives (§10.4)
	///
	/// USAGE PATTERN:
	/// @code
	/// // 1. Define or create a function to minimize
	/// RealFunctionFromStdFunc func([](Real x) { return (x-2)*(x-2) + 1; });
	///
	/// // 2. Find initial bracket
	/// MinimumBracket bracket = Minimization::BracketMinimum(func, 0.0, 1.0);
	///
	/// // 3. Refine using Brent's method
	/// Minimization1DResult result = Minimization::BrentMinimize(func, bracket);
	///
	/// // Result: xmin ≈ 2.0, fmin ≈ 1.0
	/// @endcode
	namespace Minimization {
		namespace Detail {
			class CountingRealFunction final : public IRealFunction {
				const IRealFunction& _function;
				int& _evaluations;
			public:
				CountingRealFunction(const IRealFunction& function, int& evaluations)
					: _function(function), _evaluations(evaluations) {}

				Real operator()(Real x) const override {
					if (_evaluations == std::numeric_limits<int>::max())
						throw OptimizationError("1D minimization: function evaluation counter overflow");
					++_evaluations;
					return _function(x);
				}
			};
		}

		/// @brief Validate the positional geometry of a bracket (finite points, bx inside [ax, cx]).
		///
		/// Function values are intentionally not compared: golden-section and Brent only use the
		/// endpoints and the interior start point, which also permits a plain bounded search.
		static inline void ValidateMinimumBracketGeometry(const MinimumBracket& bracket, const char* context) {
			if (!bracket.valid)
				throw NumericInputError(std::string(context) + ": invalid bracket provided");
			if (!std::isfinite(bracket.ax) || !std::isfinite(bracket.bx) || !std::isfinite(bracket.cx))
				throw NumericInputError(std::string(context) + ": bracket points must be finite");
			if (bracket.ax == bracket.cx)
				throw NumericInputError(std::string(context) + ": bracket endpoints coincide");
			if (bracket.bx < std::min(bracket.ax, bracket.cx) || bracket.bx > std::max(bracket.ax, bracket.cx))
				throw NumericInputError(std::string(context) + ": bracket midpoint lies outside [ax, cx]");
		}

		/*********************************************************************/
		/*****                  10.1 Bracket Minimum                     *****/
		/*********************************************************************/
		/// @brief Find an initial bracket containing a minimum of a function.
		///
		/// Given an initial interval [a, b], this function searches for a triplet
		/// (ax, bx, cx) such that fb < fa and fb < fc, guaranteeing that a minimum
		/// exists between ax and cx (for a continuous function).
		///
		/// ALGORITHM:
		/// The algorithm uses the golden ratio (≈1.618) for geometric expansion and
		/// parabolic interpolation to efficiently find a bracketing triplet:
		///
		/// 1. Start with two points a, b and evaluate f(a) and f(b)
		/// 2. If f(b) > f(a), swap so we're going "downhill"
		/// 3. Use golden ratio to generate a third point c beyond b
		/// 4. While f(b) > f(c) (still going downhill):
		/// - Try parabolic extrapolation for next point
		/// - Apply various safeguards to prevent runaway expansion
		/// - Update triplet and continue
		/// 5. Return when f(b) < f(c), ensuring bracket is valid
		///
		/// GOLDEN RATIO:
		/// The golden ratio φ = (1 + √5)/2 ≈ 1.618034 is used because:
		/// - It provides optimal interval expansion rate
		/// - Parabolic interpolation through three points spaced by φ tends to
		/// converge well for smooth functions
		///
		/// PARABOLIC INTERPOLATION:
		/// When applicable, the algorithm fits a parabola through the three points
		/// and uses its minimum as the next guess. This can dramatically accelerate
		/// bracketing for smooth, unimodal functions.
		///
		/// SAFEGUARDS:
		/// - GLIMIT (100x interval) prevents unbounded expansion
		/// - TINY prevents division by zero in parabolic step (relative to the function values)
		/// - Various geometric checks ensure monotonic progress
		///
		/// COMPLEXITY:
		/// - Typically O(log(distance_to_minimum)) function evaluations
		/// - Worst case: function may evaluate many times if minimum is very far
		///
		/// @param func   Real function to minimize
		/// @param a      Initial left point of search interval
		/// @param b      Initial right point of search interval
		/// @return MinimumBracket containing the bracket (ax,bx,cx) with function values
		///
		/// POSTCONDITION (if valid):
		/// - bx is between ax and cx
		/// - fb <= fa and fb <= fc
		/// - A minimum exists in [ax, cx]
		///
		/// @note Based on Numerical Recipes §10.1 (mnbrak)
		/// @see GoldenSectionSearch, BrentMinimize for methods to refine the bracket
		static MinimumBracket BracketMinimum(const IRealFunction& func, Real a, Real b) {
			// Input validation
			ValidateBounds(a, b, "BracketMinimum");
			
			const Real GOLD = Constants::GoldenRatio; // Golden ratio (1 + sqrt(5)) / 2
			const Real GLIMIT = 100.0;	// Maximum magnification for parabolic step
			const Real TINY = Precision::DivisionSafetyThreshold;	// Relative size of q - r that counts as zero

			MinimumBracket result;
			result.ax = a;
			result.bx = b;

			result.fa = func(result.ax);
			ValidateFunctionValue(result.fa, "BracketMinimum: f(a)");
			result.fb = func(result.bx);
			ValidateFunctionValue(result.fb, "BracketMinimum: f(b)");

			// Ensure we're going downhill from ax to bx
			if (result.fb > result.fa) {
				std::swap(result.ax, result.bx);
				std::swap(result.fa, result.fb);
			}

			// First guess for cx using golden ratio
			result.cx = result.bx + GOLD * (result.bx - result.ax);
			if (!std::isfinite(result.cx))
				return result;
			result.fc = func(result.cx);
			ValidateFunctionValue(result.fc, "BracketMinimum: f(c)");

			Real fu;
			auto evaluate = [&](Real x) {
				if (!std::isfinite(x))
					return false;
				fu = func(x);
				ValidateFunctionValue(fu, "BracketMinimum: extrapolated function value");
				return true;
			};

			const int MAX_BRACKET_ITER = 200;
			int iter = 0;

			// Keep bracketing until we have fb < fc (minimum bracketed)
			while (result.fb > result.fc) {
				if (++iter > MAX_BRACKET_ITER) {
					result.valid = false;
					return result;
				}
				// Parabolic extrapolation to find potential minimum
				Real r = (result.bx - result.ax) * (result.fb - result.fc);
				Real q = (result.bx - result.cx) * (result.fb - result.fa);
				Real ulim = result.bx + GLIMIT * (result.cx - result.bx);
				Real u = result.cx + GOLD * (result.cx - result.bx);
				if (std::abs(q - r) > TINY * std::max(std::abs(q), std::abs(r)))
					u = result.bx - ((result.bx - result.cx) * (q / (q - r)) - (result.bx - result.ax) * (r / (q - r))) / MML::Real(2.0);

				// Test various possibilities for u
				if ((result.bx - u) * (u - result.cx) > 0.0) {
					// u is between bx and cx
					if (!evaluate(u)) return result;
					if (fu < result.fc) {
						// Minimum between bx and cx
						result.ax = result.bx;
						result.bx = u;
						result.fa = result.fb;
						result.fb = fu;
						result.valid = true;
						return result;
					} else if (fu > result.fb) {
						// Minimum between ax and u
						result.cx = u;
						result.fc = fu;
						result.valid = true;
						return result;
					}
					// Parabolic fit was useless, use golden section
					u = result.cx + GOLD * (result.cx - result.bx);
					if (!evaluate(u)) return result;
				} else if ((result.cx - u) * (u - ulim) > 0.0) {
					// u is between cx and limit
					if (!evaluate(u)) return result;
					if (fu < result.fc) {
						// Shift triplet
						result.bx = result.cx;
						result.cx = u;
						u = result.cx + GOLD * (result.cx - result.bx);
						result.fb = result.fc;
						result.fc = fu;
						if (!evaluate(u)) return result;
					}
				} else if ((u - ulim) * (ulim - result.cx) >= 0.0) {
					// u is beyond the limit
					u = ulim;
					if (!evaluate(u)) return result;
				} else {
					// Reject parabolic u, use golden section
					u = result.cx + GOLD * (result.cx - result.bx);
					if (!evaluate(u)) return result;
				}

				// Shift triplet (ax, bx, cx) <- (bx, cx, u)
				result.ax = result.bx;
				result.bx = result.cx;
				result.cx = u;
				result.fa = result.fb;
				result.fb = result.fc;
				result.fc = fu;
			}

			result.valid = true;
			return result;
		}

		template<RealFunctionCallable Function>
			requires (!std::derived_from<std::remove_cvref_t<Function>, IRealFunction>)
		static MinimumBracket BracketMinimum(Function&& func, Real a, Real b)
		{
			MML::Detail::RealFunctionCallableAdapter<Function> adapter(func);
			return BracketMinimum(adapter, a, b);
		}

		/*********************************************************************/
		/*****          10.2 Golden Section Search                       *****/
		/*********************************************************************/
		/// @brief Find minimum using golden section search.
		///
		/// Given a bracketing triplet (ax, bx, cx) where fb < fa and fb < fc,
		/// this algorithm successively narrows the bracket until the minimum
		/// is found to the desired tolerance.
		///
		/// ALGORITHM:
		/// Golden section search is based on dividing intervals using the golden ratio
		/// φ = (√5-1)/2 ≈ 0.618034. At each step:
		///
		/// 1. The largest interval is divided by the golden ratio
		/// 2. A new point is evaluated, creating two overlapping subintervals
		/// 3. The interval containing the minimum is kept
		/// 4. Process repeats until interval width < tolerance
		///
		/// WHY GOLDEN RATIO?
		/// The golden ratio has a unique property: if you divide an interval by φ,
		/// you can reuse one of the evaluation points in the next iteration.
		/// This means only ONE new function evaluation per iteration!
		///
		/// Alternative ratio (like bisection) would require TWO evaluations.
		/// Golden section achieves the same O(log N) convergence with half the work.
		///
		/// CONVERGENCE:
		/// - Linear convergence with ratio 0.618
		/// - After k iterations, interval reduced by factor φ^k
		/// - For 10^-8 tolerance: ~40 iterations needed
		/// - Each iteration requires exactly 1 function evaluation
		///
		/// COMPLEXITY:
		/// - O(log(1/tol)) function evaluations
		/// - Guaranteed convergence for any unimodal function
		///
		/// WHEN TO USE:
		/// - Function is expensive to evaluate
		/// - Derivatives not available
		/// - Function may not be smooth enough for Brent's method
		/// - Simplicity is more important than raw speed
		///
		/// @param func    Real function to minimize
		/// @param bracket Pre-computed bracket from BracketMinimum
		/// @param tol     Fractional tolerance (default: 3e-8, ≈ √(machine epsilon))
		/// @param maxIter Maximum number of interval reductions (default: 100)
		/// @return Minimization1DResult with xmin, fmin, and iteration count; `converged == false`
		///         with MaxIterationsExceeded when the budget runs out first
		/// @throws NumericInputError on an invalid bracket, tolerance, budget, or a nonfinite sample
		///
		/// @note Based on Numerical Recipes §10.2
		/// @see BracketMinimum to obtain initial bracket
		/// @see BrentMinimize for typically faster convergence
		static Minimization1DResult GoldenSectionSearch(const IRealFunction& func, const MinimumBracket& bracket,
																										Real tol = PrecisionValues<Real>::OptimizationTolerance, int maxIter = 100) {
			// Input validation
			ValidateTolerance(tol, "GoldenSectionSearch");
			ValidateMinimumBracketGeometry(bracket, "GoldenSectionSearch");
			if (maxIter <= 0)
				throw NumericInputError("GoldenSectionSearch: maxIter must be positive");
			
			const Real R = MML::Real(0.61803399); // Golden ratio conjugate (1 - φ) = (√5-1)/2
			const Real C = 1.0 - R;	   // = 1/φ = 2/(√5+1)
			const Real ZEPS = Precision::BrentZeroEpsilon; // absolute floor so a minimum at x = 0 terminates

			AlgorithmTimer timer;
			Minimization1DResult result;
			result.algorithm_name = "GoldenSectionSearch";
			result.converged = false;
			result.iterations = 0;
			Detail::CountingRealFunction counted(func, result.function_evaluations);

			Real x0 = bracket.ax;
			Real x3 = bracket.cx;
			Real x1, x2;

			// Make x0 to x3 the smaller segment
			if (std::abs(bracket.cx - bracket.bx) > std::abs(bracket.bx - bracket.ax)) {
				x1 = bracket.bx;
				x2 = bracket.bx + C * (bracket.cx - bracket.bx);
			} else {
				x2 = bracket.bx;
				x1 = bracket.bx - C * (bracket.bx - bracket.ax);
			}

			Real f1 = counted(x1);
			ValidateFunctionValue(f1, "GoldenSectionSearch: f(x1)");
			Real f2 = counted(x2);
			ValidateFunctionValue(f2, "GoldenSectionSearch: f(x2)");

			auto withinTolerance = [&]() {
				return std::abs(x3 - x0) <= tol * (std::abs(x1) + std::abs(x2)) + ZEPS;
			};

			// Main iteration loop (one new sample per reduction)
			while (!withinTolerance() && result.iterations < maxIter) {
				result.iterations++;
				result.iterations_used = result.iterations;

				if (f2 < f1) {
					// Minimum is in [x1, x3], narrow from left
					x0 = x1;
					x1 = x2;
					x2 = R * x2 + C * x3;
					f1 = f2;
					f2 = counted(x2);
					ValidateFunctionValue(f2, "GoldenSectionSearch: iteration sample");
				} else {
					// Minimum is in [x0, x2], narrow from right
					x3 = x2;
					x2 = x1;
					x1 = R * x1 + C * x0;
					f2 = f1;
					f1 = counted(x1);
					ValidateFunctionValue(f1, "GoldenSectionSearch: iteration sample");
				}
			}

			// Return best point found
			if (f1 < f2) {
				result.xmin = x1;
				result.fmin = f1;
			} else {
				result.xmin = x2;
				result.fmin = f2;
			}

			result.achieved_tolerance = std::abs(x3 - x0);
			result.converged = withinTolerance();
			if (!result.converged) {
				result.status = AlgorithmStatus::MaxIterationsExceeded;
				result.error_message = "GoldenSectionSearch: maximum iterations (" + std::to_string(maxIter)
					+ ") reached with bracket width " + std::to_string(static_cast<double>(result.achieved_tolerance));
			}
			result.elapsed_time_ms = timer.elapsed_ms();
			return result;
		}

		template<RealFunctionCallable Function>
		requires(!std::derived_from<std::remove_cvref_t<Function>, IRealFunction>) static Minimization1DResult
			GoldenSectionSearch(Function&& func, const MinimumBracket& bracket, Real tol = PrecisionValues<Real>::OptimizationTolerance,
								int maxIter = 100) {
			MML::Detail::RealFunctionCallableAdapter<Function> adapter(func);
			return GoldenSectionSearch(adapter, bracket, tol, maxIter);
		}

		/// @brief Convenience function combining bracketing and golden section search.
		///
		/// @param func    Real function to minimize
		/// @param a       Initial left search bound
		/// @param b       Initial right search bound
		/// @param tol     Fractional tolerance
		/// @param maxIter Maximum number of interval reductions
		/// @return Minimization1DResult with xmin, fmin, and iteration count
		static Minimization1DResult GoldenSectionSearch(const IRealFunction& func, Real a, Real b,
																										Real tol = PrecisionValues<Real>::OptimizationTolerance, int maxIter = 100) {
			// Input validation (bounds validated in BracketMinimum, tolerance here)
			ValidateTolerance(tol, "GoldenSectionSearch");
			if (maxIter <= 0)
				throw NumericInputError("GoldenSectionSearch: maxIter must be positive");
			int evaluations = 0;
			Detail::CountingRealFunction counted(func, evaluations);
			MinimumBracket bracket = BracketMinimum(counted, a, b);
			if (!bracket.valid) {
				Minimization1DResult result;
				result.function_evaluations = evaluations;
				result.status = AlgorithmStatus::AlgorithmSpecificFailure;
				result.error_message = "Failed to bracket minimum in GoldenSectionSearch";
				return result;
			}
			auto result = GoldenSectionSearch(counted, bracket, tol, maxIter);
			result.function_evaluations = evaluations;
			return result;
		}

		template<RealFunctionCallable Function>
		requires(!std::derived_from<std::remove_cvref_t<Function>, IRealFunction>) static Minimization1DResult
			GoldenSectionSearch(Function&& func, Real a, Real b, Real tol = PrecisionValues<Real>::OptimizationTolerance, int maxIter = 100) {
			MML::Detail::RealFunctionCallableAdapter<Function> adapter(func);
			return GoldenSectionSearch(adapter, a, b, tol, maxIter);
		}

		/*********************************************************************/
		/*****      10.3 Brent's Method (Parabolic Interpolation)        *****/
		/*********************************************************************/
		/// @brief Find minimum using Brent's method with parabolic interpolation.
		///
		/// Brent's method combines the reliability of golden section search with
		/// the speed of parabolic interpolation. It's the standard choice for
		/// one-dimensional minimization when derivatives are not available.
		///
		/// ALGORITHM:
		/// Brent's method maintains a bracketing interval [a,b] and tracks three
		/// points: x (best point so far), w (second best), v (previous w).
		///
		/// At each iteration:
		/// 1. Fit a parabola through x, w, v
		/// 2. If parabolic step is:
		/// - Within the bracket AND
		/// - Less than half the previous step AND
		/// - Not too close to endpoints
		/// → Accept parabolic step (fast quadratic convergence)
		/// 3. Otherwise:
		/// → Use golden section step (guaranteed progress)
		///
		/// CONVERGENCE:
		/// - Superlinear convergence when parabolic steps accepted
		/// - Near-quadratic for smooth functions
		/// - Falls back to linear (golden section) for difficult functions
		/// - Never worse than golden section
		///
		/// SAFEGUARDS:
		/// - Parabolic step must stay within bracket
		/// - Step must be decreasing (not just bouncing)
		/// - Minimum step size prevents infinite loops near tolerance
		/// - Track e (extent of movement) to detect stalling
		///
		/// WHY BRENT'S METHOD?
		/// - Best of both worlds: fast when possible, robust always
		/// - No function derivatives needed
		/// - Guaranteed convergence for continuous functions
		/// - Industry standard for 1D minimization
		///
		/// COMPLEXITY:
		/// - Best case: O(log log(1/tol)) for smooth unimodal functions
		/// - Worst case: O(log(1/tol)) - same as golden section
		/// - Typically 2-3x faster than pure golden section
		///
		/// @param func    Real function to minimize
		/// @param bracket Pre-computed bracket from BracketMinimum
		/// @param tol     Fractional tolerance (default: 3e-8)
		/// @param maxIter Maximum iterations (default: 100)
		/// @return Minimization1DResult with xmin, fmin, and iteration count
		///
		/// @throws OptimizationError if maximum iterations exceeded
		///
		/// @note Based on Numerical Recipes §10.3
		/// @see BracketMinimum to obtain initial bracket
		/// @see BrentMinimizeWithDeriv for version using derivatives
		static Minimization1DResult BrentMinimize(const IRealFunction& func, const MinimumBracket& bracket,
																							Real tol = PrecisionValues<Real>::OptimizationTolerance, int maxIter = 100) {
			// Input validation
			ValidateTolerance(tol, "BrentMinimize");
			ValidateMinimumBracketGeometry(bracket, "BrentMinimize");
			if (maxIter <= 0) {
				throw NumericInputError("BrentMinimize: maxIter must be positive");
			}
			
			const Real CGOLD = MML::Real(0.3819660); // Golden ratio for section (1 - 1/φ)
			const Real ZEPS = Precision::BrentZeroEpsilon;

			AlgorithmTimer timer;
			Minimization1DResult result;
			result.algorithm_name = "BrentMinimize";
			result.converged = false;
			result.iterations = 0;
			Detail::CountingRealFunction counted(func, result.function_evaluations);

			Real a, b, d = 0.0, etemp, fu, fv, fw, fx;
			Real p, q, r, tol1, tol2, u, v, w, x, xm;
			Real e = 0.0; // Distance moved on the step before last

			// a and b must be in ascending order
			a = (bracket.ax < bracket.cx) ? bracket.ax : bracket.cx;
			b = (bracket.ax > bracket.cx) ? bracket.ax : bracket.cx;

			// Initialize x, w, v to the best point (bx from bracket)
			x = w = v = bracket.bx;
			fw = fv = fx = counted(x);
			ValidateFunctionValue(fx, "BrentMinimize: initial sample");

			for (int iter = 0; iter < maxIter; iter++) {
				result.iterations++;
				result.iterations_used = result.iterations;
				xm = MML::Real(0.5) * (a + b); // Midpoint
				tol1 = tol * std::abs(x) + ZEPS;
				tol2 = MML::Real(2.0) * tol1;

				// Test for convergence
				if (std::abs(x - xm) <= (tol2 - 0.5 * (b - a))) {
					result.xmin = x;
					result.fmin = fx;
					result.converged = true;
					result.status = AlgorithmStatus::Success;
					result.elapsed_time_ms = timer.elapsed_ms();
					return result;
				}

				// Try parabolic interpolation
				if (std::abs(e) > tol1) {
					// Fit parabola
					r = (x - w) * (fx - fv);
					q = (x - v) * (fx - fw);
					p = (x - v) * q - (x - w) * r;
					q = MML::Real(2.0) * (q - r);
					if (q > 0.0)
						p = -p;
					q = std::abs(q);
					etemp = e;
					e = d;

					// Accept parabolic step?
					if (std::abs(p) >= std::abs(0.5 * q * etemp) || p <= q * (a - x) || p >= q * (b - x)) {
						// No, use golden section instead
						e = (x >= xm) ? a - x : b - x;
						d = CGOLD * e;
					} else {
						// Yes, take parabolic step
						d = p / q;
						u = x + d;
						// Don't step too close to boundaries
						if (u - a < tol2 || b - u < tol2)
							d = std::copysign(tol1, xm - x);
					}
				} else {
					// Golden section step
					e = (x >= xm) ? a - x : b - x;
					d = CGOLD * e;
				}

				// Function evaluation (never closer than tol1)
				u = (std::abs(d) >= tol1) ? x + d : x + std::copysign(tol1, d);
				fu = counted(u);
				ValidateFunctionValue(fu, "BrentMinimize: iteration sample");

				// Update bracket and best points
				if (fu <= fx) {
					if (u >= x)
						a = x;
					else
						b = x;
					// Shift (v, w, x) <- (w, x, u)
					v = w;
					w = x;
					x = u;
					fv = fw;
					fw = fx;
					fx = fu;
				} else {
					if (u < x)
						a = u;
					else
						b = u;
					if (fu <= fw || w == x) {
						v = w;
						w = u;
						fv = fw;
						fw = fu;
					} else if (fu <= fv || v == x || v == w) {
						v = u;
						fv = fu;
					}
				}
			}

			// Failed to converge
			result.xmin = x;
			result.fmin = fx;
			result.converged = false;
			result.status = AlgorithmStatus::MaxIterationsExceeded;
			result.error_message = "Maximum iterations exceeded in BrentMinimize";
			result.elapsed_time_ms = timer.elapsed_ms();
			return result;
		}

		template<RealFunctionCallable Function>
		requires(!std::derived_from<std::remove_cvref_t<Function>, IRealFunction>) static Minimization1DResult
			BrentMinimize(Function&& func, const MinimumBracket& bracket, Real tol = PrecisionValues<Real>::OptimizationTolerance,
										int maxIter = 100) {
			MML::Detail::RealFunctionCallableAdapter<Function> adapter(func);
			return BrentMinimize(adapter, bracket, tol, maxIter);
		}

		/// @brief Convenience function combining bracketing and Brent's method.
		///
		/// @param func    Real function to minimize
		/// @param a       Initial left search bound
		/// @param b       Initial right search bound
		/// @param tol     Fractional tolerance
		/// @param maxIter Maximum iterations
		/// @return Minimization1DResult with xmin, fmin, and iteration count
		/// @throws NumericInputError if inputs are invalid (NaN/Inf bounds, invalid tolerance)
		static Minimization1DResult BrentMinimize(const IRealFunction& func, Real a, Real b,
																							Real tol = PrecisionValues<Real>::OptimizationTolerance, int maxIter = 100) {
			// Validate inputs early for clear error messages
			ValidateTolerance(tol, "BrentMinimize");
			if (maxIter <= 0)
				throw NumericInputError("BrentMinimize: maxIter must be positive");
			// BracketMinimum validates bounds a and b
			
			int evaluations = 0;
			Detail::CountingRealFunction counted(func, evaluations);
			MinimumBracket bracket = BracketMinimum(counted, a, b);
			if (!bracket.valid) {
				Minimization1DResult result;
				result.function_evaluations = evaluations;
				result.status = AlgorithmStatus::AlgorithmSpecificFailure;
				result.error_message = "Failed to bracket minimum in BrentMinimize";
				return result;
			}
			auto result = BrentMinimize(counted, bracket, tol, maxIter);
			result.function_evaluations = evaluations;
			return result;
		}

		template<RealFunctionCallable Function>
		requires(!std::derived_from<std::remove_cvref_t<Function>, IRealFunction>) static Minimization1DResult
			BrentMinimize(Function&& func, Real a, Real b, Real tol = PrecisionValues<Real>::OptimizationTolerance, int maxIter = 100) {
			MML::Detail::RealFunctionCallableAdapter<Function> adapter(func);
			return BrentMinimize(adapter, a, b, tol, maxIter);
		}

		/*********************************************************************/
		/*****   10.4 One-Dimensional Search with First Derivatives      *****/
		/*********************************************************************/
		/// @brief Find minimum using Brent's method with derivative information.
		///
		/// When derivatives are available, this method can converge faster than
		/// standard Brent's method by using derivative information to guide
		/// the search direction and perform secant-like updates.
		///
		/// ALGORITHM:
		/// Similar to BrentMinimize but additionally tracks derivatives:
		///
		/// 1. Maintains bracket [a,b] and three points (x,w,v) with function
		/// values AND derivatives
		/// 2. Uses secant method with derivatives for extrapolation:
		/// - d1 = derivative-based step from (x,dx) and (w,dw)
		/// - d2 = derivative-based step from (x,dx) and (v,dv)
		/// 3. Takes smaller step if it's acceptable, else bisection
		/// 4. Uses sign of derivative to determine which half of bracket to keep
		///
		/// DERIVATIVE USAGE:
		/// - Derivative sign indicates direction to minimum
		/// - If f'(x) < 0: minimum is to the right of x
		/// - If f'(x) > 0: minimum is to the left of x
		/// - Secant update: x_new = x - f'(x) * (x - x_prev) / (f'(x) - f'(x_prev))
		///
		/// CONVERGENCE:
		/// - Superlinear (order ≈ 1.618) when secant steps accepted
		/// - Faster than derivative-free Brent for smooth functions
		/// - Falls back to bisection when needed
		///
		/// WHEN TO USE:
		/// - Derivative is cheap to compute (automatic differentiation, closed form)
		/// - Function is smooth with well-behaved derivative
		/// - Maximum speed is important
		///
		/// WHEN NOT TO USE:
		/// - Derivative is expensive (numerical differentiation)
		/// - Function has discontinuous derivatives
		/// - Simplicity is preferred over speed
		///
		/// @param func    Real function to minimize (must have operator())
		/// @param dfunc   Derivative function (df/dx)
		/// @param bracket Pre-computed bracket from BracketMinimum
		/// @param tol     Fractional tolerance (default: 3e-8)
		/// @param maxIter Maximum iterations (default: 100)
		/// @return Minimization1DResult with xmin, fmin, and iteration count
		///
		/// @throws OptimizationError if maximum iterations exceeded
		/// @throws NumericInputError if inputs are invalid
		///
		/// @note Based on Numerical Recipes §10.4 (dbrent)
		/// @see BrentMinimize for version without derivatives
		static Minimization1DResult BrentMinimizeWithDeriv(const IRealFunction& func, const IRealFunction& dfunc, const MinimumBracket& bracket,
																											 Real tol = PrecisionValues<Real>::OptimizationTolerance, int maxIter = 100) {
			// Validate inputs
			ValidateTolerance(tol, "BrentMinimizeWithDeriv");
			if (maxIter <= 0)
				throw NumericInputError("BrentMinimizeWithDeriv: maxIter must be positive");
			ValidateMinimumBracketGeometry(bracket, "BrentMinimizeWithDeriv");
			
			const Real ZEPS = Precision::BrentZeroEpsilon;

			AlgorithmTimer timer;
			Minimization1DResult result;
			result.algorithm_name = "BrentMinimizeWithDeriv";
			result.converged = false;
			result.iterations = 0;
			Detail::CountingRealFunction counted(func, result.function_evaluations);

			bool ok1, ok2;
			Real a, b, d = 0.0, d1, d2, du, dv, dw, dx, e = 0.0;
			Real fu, fv, fw, fx, olde, tol1, tol2, u, u1, u2, v, w, x, xm;

			// a and b must be in ascending order
			a = (bracket.ax < bracket.cx) ? bracket.ax : bracket.cx;
			b = (bracket.ax > bracket.cx) ? bracket.ax : bracket.cx;

			// Initialize x, w, v to the best point
			x = w = v = bracket.bx;
			fw = fv = fx = counted(x);
			ValidateFunctionValue(fx, "BrentMinimizeWithDeriv initial");
			dw = dv = dx = dfunc(x);
			ValidateFunctionValue(dx, "BrentMinimizeWithDeriv initial derivative");

			for (int iter = 0; iter < maxIter; iter++) {
				result.iterations++;
				xm = MML::Real(0.5) * (a + b);
				result.iterations_used = result.iterations;
				tol1 = tol * std::abs(x) + ZEPS;
				tol2 = MML::Real(2.0) * tol1;

				// Test for convergence
				if (std::abs(x - xm) <= (tol2 - 0.5 * (b - a))) {
					result.xmin = x;
					result.fmin = fx;
					result.converged = true;
					result.status = AlgorithmStatus::Success;
					result.elapsed_time_ms = timer.elapsed_ms();
					return result;
				}

				if (std::abs(e) > tol1) {
					// Use derivatives for secant extrapolation
					d1 = MML::Real(2.0) * (b - a);
					d2 = d1;

					if (dw != dx)
						d1 = (w - x) * dx / (dx - dw);
					if (dv != dx)
						d2 = (v - x) * dx / (dx - dv);

					u1 = x + d1;
					u2 = x + d2;

					// Check if either step is acceptable
					ok1 = (a - u1) * (u1 - b) > 0.0 && dx * d1 <= 0.0;
					ok2 = (a - u2) * (u2 - b) > 0.0 && dx * d2 <= 0.0;

					olde = e;
					e = d;

					if (ok1 || ok2) {
						// Choose the smaller step if both are okay
						if (ok1 && ok2)
							d = (std::abs(d1) < std::abs(d2)) ? d1 : d2;
						else if (ok1)
							d = d1;
						else
							d = d2;

						if (std::abs(d) <= std::abs(0.5 * olde)) {
							u = x + d;
							if (u - a < tol2 || b - u < tol2)
								d = std::copysign(tol1, xm - x);
						} else {
							// Bisection
							e = (dx >= 0.0) ? a - x : b - x;
							d = MML::Real(0.5) * e;
						}
					} else {
						// Bisection
						e = (dx >= 0.0) ? a - x : b - x;
						d = MML::Real(0.5) * e;
					}
				} else {
					// Bisection
					e = (dx >= 0.0) ? a - x : b - x;
					d = MML::Real(0.5) * e;
				}

				// Function evaluation
				if (std::abs(d) >= tol1) {
					u = x + d;
					fu = counted(u);
					ValidateFunctionValue(fu, "BrentMinimizeWithDeriv iteration");
				} else {
					u = x + std::copysign(tol1, d);
					fu = counted(u);
					ValidateFunctionValue(fu, "BrentMinimizeWithDeriv iteration");
					if (fu > fx) {
						// Minimum bracketed, return
						result.xmin = x;
						result.fmin = fx;
						result.converged = true;
						result.status = AlgorithmStatus::Success;
						result.elapsed_time_ms = timer.elapsed_ms();
						return result;
					}
				}

				du = dfunc(u);
				ValidateFunctionValue(du, "BrentMinimizeWithDeriv derivative");

				// Update bracket and best points
				if (fu <= fx) {
					if (u >= x)
						a = x;
					else
						b = x;
					// Shift (v,w,x) <- (w,x,u)
					v = w;
					fv = fw;
					dv = dw;
					w = x;
					fw = fx;
					dw = dx;
					x = u;
					fx = fu;
					dx = du;
				} else {
					if (u < x)
						a = u;
					else
						b = u;
					if (fu <= fw || w == x) {
						v = w;
						fv = fw;
						dv = dw;
						w = u;
						fw = fu;
						dw = du;
					} else if (fu < fv || v == x || v == w) {
						v = u;
						fv = fu;
						dv = du;
					}
				}
			}

			// Failed to converge
			result.xmin = x;
			result.fmin = fx;
			result.converged = false;
			result.status = AlgorithmStatus::MaxIterationsExceeded;
			result.error_message = "Maximum iterations exceeded in BrentMinimizeWithDeriv";
			result.elapsed_time_ms = timer.elapsed_ms();
			return result;
		}

		template<RealFunctionCallable Function, RealFunctionCallable DerivativeFunction>
		requires(!std::derived_from<std::remove_cvref_t<Function>, IRealFunction> &&
						 !std::derived_from<std::remove_cvref_t<DerivativeFunction>, IRealFunction>) static Minimization1DResult
			BrentMinimizeWithDeriv(Function&& func, DerivativeFunction&& dfunc, const MinimumBracket& bracket,
														 Real tol = PrecisionValues<Real>::OptimizationTolerance, int maxIter = 100) {
			MML::Detail::RealFunctionCallableAdapter<Function> adapter(func);
			MML::Detail::RealFunctionCallableAdapter<DerivativeFunction> derivativeAdapter(dfunc);
			return BrentMinimizeWithDeriv(adapter, derivativeAdapter, bracket, tol, maxIter);
		}

		/// @brief Convenience function combining bracketing and derivative-based Brent.
		///
		/// @param func    Real function to minimize
		/// @param dfunc   Derivative function
		/// @param a       Initial left search bound
		/// @param b       Initial right search bound
		/// @param tol     Fractional tolerance
		/// @param maxIter Maximum iterations
		/// @return Minimization1DResult with xmin, fmin, and iteration count
		/// @throws NumericInputError if inputs are invalid (NaN/Inf bounds, invalid tolerance)
		static inline Minimization1DResult BrentMinimizeWithDeriv(const IRealFunction& func, const IRealFunction& dfunc, Real a, Real b,
																											 Real tol = PrecisionValues<Real>::OptimizationTolerance, int maxIter = 100) {
			// Validate inputs early for clear error messages
			ValidateTolerance(tol, "BrentMinimizeWithDeriv");
			if (maxIter <= 0)
				throw NumericInputError("BrentMinimizeWithDeriv: maxIter must be positive");
			// BracketMinimum validates bounds a and b
			
			int evaluations = 0;
			Detail::CountingRealFunction counted(func, evaluations);
			MinimumBracket bracket = BracketMinimum(counted, a, b);
			if (!bracket.valid) {
				Minimization1DResult result;
				result.function_evaluations = evaluations;
				result.status = AlgorithmStatus::AlgorithmSpecificFailure;
				result.error_message = "Failed to bracket minimum in BrentMinimizeWithDeriv";
				return result;
			}
			auto result = BrentMinimizeWithDeriv(counted, dfunc, bracket, tol, maxIter);
			result.function_evaluations = evaluations;
			return result;
		}

		template<RealFunctionCallable Function, RealFunctionCallable DerivativeFunction>
		requires(!std::derived_from<std::remove_cvref_t<Function>, IRealFunction> &&
						 !std::derived_from<std::remove_cvref_t<DerivativeFunction>, IRealFunction>) static Minimization1DResult
			BrentMinimizeWithDeriv(Function&& func, DerivativeFunction&& dfunc, Real a, Real b,
														 Real tol = PrecisionValues<Real>::OptimizationTolerance, int maxIter = 100) {
			MML::Detail::RealFunctionCallableAdapter<Function> adapter(func);
			MML::Detail::RealFunctionCallableAdapter<DerivativeFunction> derivativeAdapter(dfunc);
			return BrentMinimizeWithDeriv(adapter, derivativeAdapter, a, b, tol, maxIter);
		}

		/*********************************************************************/
		/*****                 Maximization wrappers                     *****/
		/*********************************************************************/
		/// @brief Find maximum using golden section search (negates function).
		///
		/// @param func    Real function to maximize
		/// @param a       Initial left search bound
		/// @param b       Initial right search bound
		/// @param tol     Fractional tolerance
		/// @param maxIter Maximum number of interval reductions
		/// @return Minimization1DResult with xmax, fmax (note: fmax is actual max value)
		static inline Minimization1DResult GoldenSectionMaximize(const IRealFunction& func, Real a, Real b,
																											Real tol = PrecisionValues<Real>::OptimizationTolerance, int maxIter = 100) {
			// Negate function to turn maximum into minimum
			RealFunctionFromStdFunc negFunc([&func](Real x) { return -func(x); });
			Minimization1DResult result = GoldenSectionSearch(negFunc, a, b, tol, maxIter);
			result.fmin = -result.fmin; // Restore original function value
			return result;
		}

		template<RealFunctionCallable Function>
		requires(!std::derived_from<std::remove_cvref_t<Function>, IRealFunction>) static Minimization1DResult
			GoldenSectionMaximize(Function&& func, Real a, Real b, Real tol = PrecisionValues<Real>::OptimizationTolerance, int maxIter = 100) {
			MML::Detail::RealFunctionCallableAdapter<Function> adapter(func);
			return GoldenSectionMaximize(adapter, a, b, tol, maxIter);
		}

		/// @brief Find maximum using Brent's method (negates function).
		///
		/// @param func    Real function to maximize
		/// @param a       Initial left search bound
		/// @param b       Initial right search bound
		/// @param tol     Fractional tolerance
		/// @param maxIter Maximum iterations
		/// @return Minimization1DResult with xmax, fmax
		static inline Minimization1DResult BrentMaximize(const IRealFunction& func, Real a, Real b,
																							Real tol = PrecisionValues<Real>::OptimizationTolerance, int maxIter = 100) {
			RealFunctionFromStdFunc negFunc([&func](Real x) { return -func(x); });
			Minimization1DResult result = BrentMinimize(negFunc, a, b, tol, maxIter);
			result.fmin = -result.fmin;
			return result;
		}

		template<RealFunctionCallable Function>
		requires(!std::derived_from<std::remove_cvref_t<Function>, IRealFunction>) static Minimization1DResult
			BrentMaximize(Function&& func, Real a, Real b, Real tol = PrecisionValues<Real>::OptimizationTolerance, int maxIter = 100) {
			MML::Detail::RealFunctionCallableAdapter<Function> adapter(func);
			return BrentMaximize(adapter, a, b, tol, maxIter);
		}

		/*********************************************************************/
		/*****         Config-Based API (Standardized Interface)         *****/
		/*********************************************************************/

		/// @brief Find minimum using Golden Section Search with configuration object.
		///
		/// @param func   Real function to minimize
		/// @param a      Initial left search bound
		/// @param b      Initial right search bound
		/// @param config Configuration with tolerance and max iterations
		/// @return Minimization1DResult with xmin, fmin, diagnostics, and timing
		static inline Minimization1DResult GoldenSectionSearch(const IRealFunction& func, Real a, Real b, const Minimization1DConfig& config) {
			AlgorithmTimer timer;  // Starts automatically

			Minimization1DResult result = GoldenSectionSearch(func, a, b, config.tolerance, config.max_iterations);
			result.algorithm_name = "GoldenSection";
			result.elapsed_time_ms = timer.elapsed_ms();

			if (!result.converged && (result.status == AlgorithmStatus::Success || result.status == AlgorithmStatus::NotComputed)) {
				result.status = AlgorithmStatus::MaxIterationsExceeded;
				result.error_message = "Golden Section did not converge within " +
				                       std::to_string(config.max_iterations) + " iterations";
			}

			return result;
		}

		template<RealFunctionCallable Function>
		requires(!std::derived_from<std::remove_cvref_t<Function>, IRealFunction>) static Minimization1DResult
			GoldenSectionSearch(Function&& func, Real a, Real b, const Minimization1DConfig& config) {
			MML::Detail::RealFunctionCallableAdapter<Function> adapter(func);
			return GoldenSectionSearch(adapter, a, b, config);
		}

		/// @brief Find minimum using Brent's method with configuration object.
		///
		/// @param func   Real function to minimize
		/// @param a      Initial left search bound
		/// @param b      Initial right search bound
		/// @param config Configuration with tolerance and max iterations
		/// @return Minimization1DResult with xmin, fmin, diagnostics, and timing
		static inline Minimization1DResult BrentMinimize(const IRealFunction& func, Real a, Real b, const Minimization1DConfig& config) {
			AlgorithmTimer timer;  // Starts automatically

			Minimization1DResult result = BrentMinimize(func, a, b, config.tolerance, config.max_iterations);
			result.algorithm_name = "Brent";
			result.elapsed_time_ms = timer.elapsed_ms();

			if (!result.converged && (result.status == AlgorithmStatus::Success || result.status == AlgorithmStatus::NotComputed)) {
				result.status = AlgorithmStatus::MaxIterationsExceeded;
				result.error_message = "Brent method did not converge within " + 
				                       std::to_string(config.max_iterations) + " iterations";
			}

			return result;
		}

		template<RealFunctionCallable Function>
		requires(!std::derived_from<std::remove_cvref_t<Function>, IRealFunction>) static Minimization1DResult
			BrentMinimize(Function&& func, Real a, Real b, const Minimization1DConfig& config) {
			MML::Detail::RealFunctionCallableAdapter<Function> adapter(func);
			return BrentMinimize(adapter, a, b, config);
		}

		/// @brief Find minimum using Brent's method with derivatives, using configuration object.
		///
		/// @param func   Real function to minimize
		/// @param dfunc  Derivative of func
		/// @param a      Initial left search bound
		/// @param b      Initial right search bound
		/// @param config Configuration with tolerance and max iterations
		/// @return Minimization1DResult with xmin, fmin, diagnostics, and timing
		static inline Minimization1DResult BrentMinimizeWithDeriv(const IRealFunction& func, const IRealFunction& dfunc, Real a, Real b,
																											 const Minimization1DConfig& config) {
			AlgorithmTimer timer;  // Starts automatically

			Minimization1DResult result = BrentMinimizeWithDeriv(func, dfunc, a, b, config.tolerance, config.max_iterations);
			result.algorithm_name = "BrentWithDeriv";
			result.elapsed_time_ms = timer.elapsed_ms();

			if (!result.converged && (result.status == AlgorithmStatus::Success || result.status == AlgorithmStatus::NotComputed)) {
				result.status = AlgorithmStatus::MaxIterationsExceeded;
				result.error_message = "Brent method with derivatives did not converge within " + 
				                       std::to_string(config.max_iterations) + " iterations";
			}

			return result;
		}

		template<RealFunctionCallable Function, RealFunctionCallable DerivativeFunction>
		requires(!std::derived_from<std::remove_cvref_t<Function>, IRealFunction> &&
						 !std::derived_from<std::remove_cvref_t<DerivativeFunction>, IRealFunction>) static Minimization1DResult
			BrentMinimizeWithDeriv(Function&& func, DerivativeFunction&& dfunc, Real a, Real b, const Minimization1DConfig& config) {
			MML::Detail::RealFunctionCallableAdapter<Function> adapter(func);
			MML::Detail::RealFunctionCallableAdapter<DerivativeFunction> derivativeAdapter(dfunc);
			return BrentMinimizeWithDeriv(adapter, derivativeAdapter, a, b, config);
		}

		/// @brief Find maximum using Brent's method with configuration object.
		static inline Minimization1DResult BrentMaximize(const IRealFunction& func, Real a, Real b, const Minimization1DConfig& config) {
			AlgorithmTimer timer;

			RealFunctionFromStdFunc negFunc([&func](Real x) { return -func(x); });
			Minimization1DResult result = BrentMinimize(negFunc, a, b, config.tolerance, config.max_iterations);
			result.fmin = -result.fmin;
			result.algorithm_name = "BrentMaximize";
			result.elapsed_time_ms = timer.elapsed_ms();

			if (!result.converged && (result.status == AlgorithmStatus::Success || result.status == AlgorithmStatus::NotComputed)) {
				result.status = AlgorithmStatus::MaxIterationsExceeded;
				result.error_message = "Brent maximize did not converge within " + 
				                       std::to_string(config.max_iterations) + " iterations";
			}

			return result;
		}

		template<RealFunctionCallable Function>
		requires(!std::derived_from<std::remove_cvref_t<Function>, IRealFunction>) static Minimization1DResult
			BrentMaximize(Function&& func, Real a, Real b, const Minimization1DConfig& config) {
			MML::Detail::RealFunctionCallableAdapter<Function> adapter(func);
			return BrentMaximize(adapter, a, b, config);
		}

	} // namespace Minimization
} // namespace MML

#endif // MML_OPTIMIZATION_H
