///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        FunctionsAnalyzer.h                                                 ///
///  Description: Function analysis tools (zeros, extrema, inflection points)         ///
///               Asymptotes, periodicity, series expansion analysis                  ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see LICENSE.md)                                         ///
///                                                                                   ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_FUNCTION_ANALYZER_H
#define MML_FUNCTION_ANALYZER_H

#include <mml/MMLBase.h>
#include <algorithm>
#include <stdexcept>
#include <vector>

#include <mml/interfaces/IFunction.h>

#include <mml/base/Vector/VectorN.h>

#include <mml/core/Integration.h>
#include <mml/core/FunctionHelpers.h>
#include <mml/core/Fields/FieldOperations.h>

#include <mml/algorithms/RootFinding.h>
#include <mml/algorithms/Statistics.h>

namespace MML {
	/////////////////////////////////////////////////////////////////////////////////////
	///                      OVERFLOW PROTECTION UTILITIES                            ///
	/////////////////////////////////////////////////////////////////////////////////////

	/// @brief Result of a safe function evaluation with overflow detection
	struct SafeEvalResult {
		Real value;        ///< The computed value (may be NaN/Inf on failure)
		bool isValid;      ///< True if value is finite and well-defined
		bool isOverflow;   ///< True if computation resulted in overflow (Inf)
		bool isUnderflow;  ///< True if value is denormalized (potential underflow)
		bool isNaN;        ///< True if computation resulted in NaN
	};

	/// @brief Safely evaluate a function with overflow detection
	/// @param f The function to evaluate
	/// @param x The point at which to evaluate
	/// @param overflowThreshold Values larger than this are considered overflow
	/// @return SafeEvalResult with validation information
	inline SafeEvalResult SafeEvaluate(const IRealFunction& f, Real x, 
	                                   Real overflowThreshold = Precision::OverflowDetectionThreshold) {
		SafeEvalResult result;
		result.value = f(x);
		result.isNaN = std::isnan(result.value);
		result.isOverflow = std::isinf(result.value) || 
		                    (!result.isNaN && std::abs(result.value) > overflowThreshold);
		result.isUnderflow = !result.isNaN && !result.isOverflow && 
		                     std::abs(result.value) < std::numeric_limits<Real>::min() &&   // underflow detection
		                     result.value != 0.0;
		result.isValid = !result.isNaN && !result.isOverflow;
		return result;
	}

	/// @brief Safely compute the difference between two values with overflow protection
	/// @param a First value
	/// @param b Second value
	/// @return Absolute difference; infinity on overflow/infinite input, NaN on NaN input
	inline Real SafeDifference(Real a, Real b) {
		if (std::isnan(a) || std::isnan(b))
			return std::numeric_limits<Real>::quiet_NaN();
		if (std::isinf(a) || std::isinf(b))
			return std::numeric_limits<Real>::infinity();
		return std::abs(a - b);
	}

	// Critical point classification
	enum class CriticalPointType {
		LOCAL_MINIMUM,
		LOCAL_MAXIMUM,
		SADDLE_POINT // For 1D functions, this would be a point where f'=0 but f'' changes sign (rare)
	};

	struct CriticalPoint {
		Real x;
		CriticalPointType type;
		Real value; // f(x)
	};

	// Discontinuity classification
	// Protect only the deprecated spelling; restore the caller's macro immediately.
#pragma push_macro("INFINITE")
#undef INFINITE
	enum class DiscontinuityType {
		JUMP,		 // Left and right limits exist but differ (e.g., step function)
		REMOVABLE,	 // Limits exist and agree, but f(x) is different or undefined
		Infinite,	 // At least one limit is infinite (e.g., 1/x at x=0)
		INFINITE [[deprecated("use DiscontinuityType::Infinite")]] = Infinite,
		OSCILLATORY, // Limit does not exist due to oscillation (e.g., sin(1/x) at x=0)
		UNKNOWN		 // Unable to classify
	};
#pragma pop_macro("INFINITE")

	struct DiscontinuityPoint {
		Real x;
		DiscontinuityType type;
		Real leftLimit;	   // lim(x→a⁻) f(x)
		Real rightLimit;   // lim(x→a⁺) f(x)
		Real valueAtPoint; // f(a), may be NaN if undefined
		Real jumpSize;	   // |rightLimit - leftLimit| for jump discontinuities
	};

	/////////////////////////////////////////////////////////////////////////////////////
	///                      STRUCTURED ANALYSIS RESULTS                              ///
	/////////////////////////////////////////////////////////////////////////////////////

	/// Result of analyzing a function at a single point
	struct PointAnalysisResult {
		Real x;                    ///< The point analyzed
		Real value;                ///< f(x), may be NaN if undefined
		bool isDefined;            ///< Whether f(x) is defined (not NaN/Inf)
		bool isContinuous;         ///< Whether the local continuity probes passed (not a proof)
		bool isDerivativeDefined;  ///< Whether the numerical one-sided derivatives agree
		bool isInflectionPoint;    ///< Whether the numerical inflection-point test passed
		Real derivative;           ///< f'(x), may be NaN if undefined
		Real secondDerivative;     ///< f''(x), may be NaN if undefined
		Real tolerance = Precision::LooseTolerance;
	};

	/// Result of analyzing a function over an interval
	struct IntervalAnalysisResult {
		Real x1, x2;                          ///< Interval bounds
		int numPoints;                        ///< Number of sample points
		bool isDefinedEverywhere;             ///< Whether all sampled values are finite
		bool isContinuousEverywhere;          ///< Whether local probes passed at all sampled points
		bool isMonotonic;                     ///< Whether the monotonicity test passed on the grid
		Real minValue;                        ///< Minimum finite sampled value (not a global minimum)
		Real maxValue;                        ///< Maximum finite sampled value (not a global maximum)
		std::vector<Real> undefinedPoints;    ///< Points where f is undefined
		std::vector<Real> discontinuityPoints;///< Sample locations failing the continuity probes
		Real tolerance = Precision::LooseTolerance;
	};

	struct ContinuityAnalysisResult {
		Real x1, x2;
		int numSubintervals;
		Real tolerance;
		std::vector<DiscontinuityPoint> candidates;
	};

	/// @brief Sampling-based exploration aid for real functions.
	///
	/// **Every predicate and search in this class is a heuristic**, not a proof: the function is
	/// evaluated on a fixed grid (`numPoints`) and probed with finite-difference derivatives and
	/// absolute thresholds (`eps`). `IsMonotonicOnSamples`/`AppearsContinuous` returning `true` means "no
	/// counter-evidence was found at the sample points"; features narrower than the grid spacing are
	/// missed, and steep-but-continuous functions can be reported as discontinuous. Use it to get a
	/// first picture of an unfamiliar function, not as a correctness check inside an algorithm.
	class RealFunctionAnalyzer {
		const IRealFunction& _f;

		static void ValidateProbe(Real x, Real eps) {
			if (!std::isfinite(x) || !std::isfinite(eps) || eps <= 0)
				throw std::invalid_argument("Function analysis requires a finite point and positive finite tolerance");
		}

		static void ValidateSampling(Real x1, Real x2, int numPoints, Real eps = Precision::LooseTolerance) {
			ValidateProbe(x1, eps);
			if (!std::isfinite(x2) || x2 < x1 || numPoints <= 0)
				throw std::invalid_argument("Function analysis requires finite ordered bounds and a positive sampling count");
		}

		static Real SamplePoint(Real x1, Real x2, std::size_t index, int subdivisions) {
			if (index == 0)
				return x1;
			if (index == static_cast<std::size_t>(subdivisions))
				return x2;
			const Real step = (x2 - x1) / static_cast<Real>(subdivisions);
			if (std::isfinite(step))
				return x1 + static_cast<Real>(index) * step;
			const Real weight = static_cast<Real>(index) / static_cast<Real>(subdivisions);
			return (Real(1) - weight) * x1 + weight * x2;
		}

		static bool UpdateSampleDirection(Real previous, Real current, int& direction) {
			const int nextDirection = (current > previous) - (current < previous);
			if (nextDirection == 0)
				return true;
			if (direction != 0 && direction != nextDirection)
				return false;
			direction = nextDirection;
			return true;
		}

		Real ComputeOneSidedLimit(Real x, Real eps, int maxSteps, bool fromLeft) const {
			ValidateProbe(x, eps);
			Real h = eps * Real(100);
			if (!std::isfinite(h) || maxSteps <= 0)
				throw std::invalid_argument("Limit estimation requires a finite initial step and a positive iteration budget");
			Real previous = std::numeric_limits<Real>::quiet_NaN();
			int stableCount = 0;
			int divergenceCount = 0;

			for (int i = 0; i < maxSteps; ++i) {
				const Real testPoint = fromLeft ? x - h : x + h;
				if (!std::isfinite(testPoint) || testPoint == x)
					break;
				const Real value = _f(testPoint);
				if (std::isnan(value))
					return value;

				if (std::isfinite(value) && std::isfinite(previous)) {
					const Real difference = SafeDifference(value, previous);
					if (difference / std::max(Real(1), std::abs(value)) < eps) {
						if (++stableCount >= 3)
							return value;
					} else {
						stableCount = 0;
					}
				} else {
					stableCount = 0;
				}

				// A large constant is not a pole: require same-sign growth (or repeated infinity).
				if (!std::isnan(previous) && std::signbit(value) == std::signbit(previous) &&
				    std::abs(value) > Precision::InfiniteLimitThreshold &&
				    (std::abs(value) > std::abs(previous) || (std::isinf(value) && std::isinf(previous)))) {
					if (++divergenceCount >= 3)
						return std::copysign(std::numeric_limits<Real>::infinity(), value);
				} else {
					divergenceCount = 0;
				}
				previous = value;
				h /= Real(2);
			}
			return std::isfinite(previous) ? previous : std::numeric_limits<Real>::quiet_NaN();
		}

	public:
		explicit RealFunctionAnalyzer(const IRealFunction& f)
			: _f(f) {}

		/////////////////////////////////////////////////////////////////////////////////////
		///                      STRUCTURED ANALYSIS METHODS                              ///
		///                                                                               ///
		/// All methods are sampling-based. Per-point cost is O(1) function evaluations    ///
		/// for basic checks, plus O(1) derivative evaluations (~8 f-evals each for        ///
		/// 4th-order central differences) for derivative-related properties.              ///
		///                                                                               ///
		/// Interval methods: O(numPoints × per-point cost).                               ///
		/// For typical usage (numPoints=1000), expect ~10K-50K function evaluations.      ///
		/////////////////////////////////////////////////////////////////////////////////////

		/// Analyze function at a single point, returning structured results
		/// Complexity: O(1) — constant number of f-evals plus ~16 f-evals for derivatives.
		PointAnalysisResult AnalyzePoint(Real x, Real eps = Precision::LooseTolerance) const {
			ValidateProbe(x, eps);
			PointAnalysisResult result;
			result.tolerance = eps;
			result.x = x;
			result.isDefined = IsDefinedAtPoint(x);
			result.value = result.isDefined ? _f(x) : std::numeric_limits<Real>::quiet_NaN();
			result.isContinuous = result.isDefined && IsContinuousAtPoint(x, eps);
			result.isDerivativeDefined = result.isDefined && IsDerivativeDefinedAtPoint(x, eps);
			result.isInflectionPoint = result.isDefined && IsInflectionPoint(x, eps);
			result.derivative = result.isDerivativeDefined ? Derivation::NDer4(_f, x) : std::numeric_limits<Real>::quiet_NaN();
			result.secondDerivative = result.isDerivativeDefined ? Derivation::NSecDer4(_f, x) : std::numeric_limits<Real>::quiet_NaN();
			return result;
		}

		/// Analyze numPoints samples on [x1, x2), returning structured results.
		/// Complexity: O(numPoints) — samples the interval at numPoints positions,
		///            performing continuity and domain checks at each point.
		IntervalAnalysisResult AnalyzeInterval(Real x1, Real x2, int numPoints, Real eps = Precision::LooseTolerance) const {
			ValidateSampling(x1, x2, numPoints, eps);
			IntervalAnalysisResult result;
			result.tolerance = eps;
			result.x1 = x1;
			result.x2 = x2;
			result.numPoints = numPoints;
			result.isDefinedEverywhere = true;
			result.isContinuousEverywhere = true;
			result.isMonotonic = true;
			result.minValue = std::numeric_limits<Real>::max();
			result.maxValue = std::numeric_limits<Real>::lowest();
			bool foundFinite = false;
			Real previous = std::numeric_limits<Real>::quiet_NaN();
			int direction = 0;

			for (int i = 0; i < numPoints; i++) {
				Real x = SamplePoint(x1, x2, i, numPoints);
				const Real value = _f(x);
				if (!std::isfinite(value)) {
					result.isDefinedEverywhere = false;
					result.isContinuousEverywhere = false;
					result.isMonotonic = false;
					result.undefinedPoints.push_back(x);
					result.discontinuityPoints.push_back(x);
				} else {
					foundFinite = true;
					result.minValue = std::min(result.minValue, value);
					result.maxValue = std::max(result.maxValue, value);
					if (std::isfinite(previous) && !UpdateSampleDirection(previous, value, direction))
						result.isMonotonic = false;
					if (!IsContinuousAtPoint(x, eps)) {
						result.isContinuousEverywhere = false;
						result.discontinuityPoints.push_back(x);
					}
				}
				previous = value;
			}

			if (!foundFinite)
				result.minValue = result.maxValue = std::numeric_limits<Real>::quiet_NaN();
			return result;
		}

		/// Analyze numPoints samples on [x1, x2), returning detailed per-point results.
		std::vector<PointAnalysisResult> AnalyzePoints(Real x1, Real x2, int numPoints, Real eps = Precision::LooseTolerance) const {
			ValidateSampling(x1, x2, numPoints, eps);
			std::vector<PointAnalysisResult> results;
			results.reserve(numPoints);
			for (int i = 0; i < numPoints; i++) {
				Real x = SamplePoint(x1, x2, i, numPoints);
				results.push_back(AnalyzePoint(x, eps));
			}
			return results;
		}

		/// Roots found on a grid of 1000 subintervals: every sign change, and the smallest |f(x)| of each run
		/// of samples with |f(x)| < eps that has no sign change (a root of even order, or one at the boundary).
		std::vector<Real> GetRoots(Real x1, Real x2, Real eps) {
			ValidateSampling(x1, x2, 1000, eps);
			std::vector<Real> roots;
			const auto add = [&](Real root) {
				if (roots.empty() || std::abs(root - roots.back()) > eps)
					roots.push_back(root);
			};

			bool inRun = false, runHasRoot = false;
			Real runX = x1, runValue = 0;
			Real previousX = x1, previous = std::numeric_limits<Real>::quiet_NaN();
			for (int i = 0; i <= 1000; i++) {
				const Real x = SamplePoint(x1, x2, i, 1000);
				const Real value = _f(x);
				const bool signChange = std::isfinite(previous) && std::isfinite(value) && previous != 0 && value != 0 &&
				                        std::signbit(previous) != std::signbit(value);
				if (signChange) {
					// eps follows the scale of the function and can be far below the distance of neighbouring x values.
					// Then the bisection stops at that distance, and needs one step for each binary digit.
					RootFinding::RootFindingConfig config;
					config.tolerance = eps;
					config.x_tolerance = std::max(eps, Precision::FewRoundingErrors * std::max(std::abs(previousX), std::abs(x)));
					config.max_iterations = std::max<int>(Defaults::BisectionMaxSteps, 2 * std::numeric_limits<Real>::digits);
					const auto refined = RootFinding::FindRootBisectionDetailed(_f, previousX, x, config);
					if (!refined.converged)
						throw RootFindingError(refined.error_message);
					// A sample can be nearer to the root than the bisection, which stops at the width eps
					Real root = refined.root;
					Real residual = std::abs(_f(root));
					if (std::abs(previous) < residual) {
						root = previousX;
						residual = std::abs(previous);
					}
					add(std::abs(value) < residual ? x : root);
					runHasRoot = true;
				}
				if (std::abs(value) < eps) {
					if (!inRun) {
						inRun = true;
						runHasRoot = signChange;
						runX = x;
						runValue = std::abs(value);
					} else if (std::abs(value) < runValue) {
						runX = x;
						runValue = std::abs(value);
					}
				} else {
					if (inRun && !runHasRoot)
						add(runX);
					inRun = false;
				}
				previousX = x;
				previous = value;
			}
			if (inRun && !runHasRoot)
				add(runX);
			return roots;
		}
		Vector<Real> GetLocalOptimums(Real x1, Real x2, Real eps = Precision::LooseTolerance) {
			Vector<Real> optimums;

			// Create a wrapper for f'(x) to find critical points where f'(x) = 0
			std::function<Real(Real)> derivative = [this](Real x) -> Real { return Derivation::NDer4(_f, x); };
			RealFunctionFromStdFunc derivativeFunc(derivative);
			RealFunctionAnalyzer derivAnalyzer(derivativeFunc);

			// Find roots of f'(x) - these are potential critical points
			std::vector<Real> criticalPoints = derivAnalyzer.GetRoots(x1, x2, eps);

			// For each critical point, verify it's a local optimum using second derivative test
			for (Real x : criticalPoints) {
				if (IsLocalOptimum(x, eps)) {
					optimums.push_back(x);
				}
			}

			return optimums;
		}
		std::vector<CriticalPoint> GetLocalOptimumsClassified(Real x1, Real x2, Real eps = Precision::LooseTolerance) {
			std::vector<CriticalPoint> classified;

			// Create a wrapper for f'(x) to find critical points where f'(x) = 0
			std::function<Real(Real)> derivative = [this](Real x) -> Real { return Derivation::NDer4(_f, x); };
			RealFunctionFromStdFunc derivativeFunc(derivative);
			RealFunctionAnalyzer derivAnalyzer(derivativeFunc);

			// Find roots of f'(x) - these are potential critical points
			std::vector<Real> criticalPoints = derivAnalyzer.GetRoots(x1, x2, eps);

			// For each critical point, verify it's a local optimum and classify
			for (Real x : criticalPoints) {
				if (IsLocalOptimum(x, eps)) {
					CriticalPoint cp;
					cp.x = x;
					cp.value = _f(x);

					// IsLocalOptimum() has found the same sign of f'' on both sides. At x itself f'' can be zero, as for x^4.
					cp.type = Derivation::NSecDer4(_f, x + 4 * eps) > 0 ? CriticalPointType::LOCAL_MINIMUM
					                                                   : CriticalPointType::LOCAL_MAXIMUM;

					classified.push_back(cp);
				}
			}

			return classified;
		}
		Vector<Real> GetInflectionPoints(Real x1, Real x2, Real eps = Precision::LooseTolerance) {
			Vector<Real> inflection_points;

			// Create a wrapper for f''(x) to find inflection points where f''(x) = 0
			std::function<Real(Real)> secondDerivative = [this](Real x) -> Real { return Derivation::NSecDer4(_f, x); };
			RealFunctionFromStdFunc secondDerivFunc(secondDerivative);
			RealFunctionAnalyzer secDerivAnalyzer(secondDerivFunc);

			// Find roots of f''(x) - these are potential inflection points
			std::vector<Real> candidates = secDerivAnalyzer.GetRoots(x1, x2, eps);

			// For each candidate, verify it's an inflection point (concavity changes)
			for (Real x : candidates) {
				if (IsInflectionPoint(x, eps)) {
					inflection_points.push_back(x);
				}
			}

			return inflection_points;
		}

		bool IsDefinedAtPoint(Real x) const {
			Real y = _f(x);
			return !std::isnan(y) && !std::isinf(y);
		}
		bool IsDerivativeDefinedAtPoint(Real x, Real eps = Precision::LooseTolerance) const {
			ValidateProbe(x, eps);
			// Derivative exists at x if left and right derivatives exist and are equal
			// Left derivative:  lim (h→0-) [f(x+h) - f(x)] / h
			// Right derivative: lim (h→0+) [f(x+h) - f(x)] / h

			if (!IsDefinedAtPoint(x))
				return false;

			// Check if function is defined in a neighborhood
			Real h = eps * 10;
			if (!IsDefinedAtPoint(x - h) || !IsDefinedAtPoint(x + h))
				return false;

			// Compute left and right derivatives using NDer2
			Real leftDeriv = Derivation::NDer2Left(_f, x, eps);
			Real rightDeriv = Derivation::NDer2Right(_f, x, eps);

			// Check if both derivatives are defined (not NaN or Inf)
			if (std::isnan(leftDeriv) || std::isinf(leftDeriv) || std::isnan(rightDeriv) || std::isinf(rightDeriv))
				return false;

			// Check if left and right derivatives match (within tolerance)
			Real deriv_diff = std::abs(leftDeriv - rightDeriv);
			Real avg_deriv = (std::abs(leftDeriv) + std::abs(rightDeriv)) / MML::Real(2.0);

			// Use relative tolerance for large derivatives, absolute for small
			Real tolerance = eps * 100 + eps * 100 * avg_deriv;

			return deriv_diff < tolerance;
		}
		bool IsContinuousAtPoint(Real x, Real eps) const {
			ValidateProbe(x, eps);
			// Function is continuous at x if:
			// lim(h→0) f(x+h) = f(x) and lim(h→0) f(x-h) = f(x)
			//
			// We use epsilon-delta definition: for any eps > 0, there exists delta > 0
			// such that |x - y| < delta => |f(x) - f(y)| < eps

			if (!IsDefinedAtPoint(x))
				return false;

			// Use safe evaluation for the center point
			SafeEvalResult centerEval = SafeEvaluate(_f, x);
			if (!centerEval.isValid)
				return false;
			
			Real val = centerEval.value;

			// Adaptive tolerance: use absolute tolerance for small values,
			// relative tolerance for large values
			Real abs_tol = eps * 100; // Base absolute tolerance
			Real rel_tol = eps * 100; // Base relative tolerance

			// Test with progressively smaller h values
			// If function is continuous, |f(x±h) - f(x)| should decrease as h decreases
			Real h = eps * 10;
			Real prev_max_diff = std::numeric_limits<Real>::max();
			int overflowCount = 0;

			for (int i = 0; i < 5; i++) {
				// Use safe evaluation for neighboring points
				SafeEvalResult leftEval = SafeEvaluate(_f, x - h);
				SafeEvalResult rightEval = SafeEvaluate(_f, x + h);

				// Check if left and right values are valid (not overflow/NaN)
				if (!leftEval.isValid || !rightEval.isValid) {
					if (leftEval.isOverflow || rightEval.isOverflow) {
						overflowCount++;
						// If we consistently get overflow near x, it's discontinuous
						if (overflowCount >= 2)
							return false;
					}
					h /= 2.0;
					continue;
				}

				Real left = leftEval.value;
				Real right = rightEval.value;

				// Calculate differences with overflow protection
				Real diff_left = SafeDifference(left, val);
				Real diff_right = SafeDifference(right, val);
				
				// If difference computation overflowed, likely discontinuous
				if (std::isinf(diff_left) || std::isinf(diff_right)) {
					overflowCount++;
					if (overflowCount >= 2)
						return false;
					h /= 2.0;
					continue;
				}
				
				Real max_diff = std::max(diff_left, diff_right);

				// For continuity, the difference should be getting smaller
				// Use combined absolute and relative tolerance
				Real tolerance = abs_tol + rel_tol * std::abs(val);

				if (max_diff < tolerance)
					return true; // Close enough

				// If difference is not decreasing, it's likely discontinuous
				if (i > 0 && max_diff >= prev_max_diff * 0.9)
					return false;

				prev_max_diff = max_diff;
				h /= 2.0; // Try with smaller h
			}

			return false;
		}
		bool IsLocalOptimum(Real x, Real eps) const {
			ValidateProbe(x, eps);
			// For a local optimum:
			// 1. First derivative must be (approximately) zero: f'(x) ≈ 0, or no larger than it can be at
			//    the distance eps from the stationary point, which is eps * |f''(x)|
			// 2. Second derivative must be non-zero with consistent sign: f''(x) ≠ 0
			//    - f''(x) > 0 => local minimum
			//    - f''(x) < 0 => local maximum

			// Check first derivative is near zero
			Real first_der = Derivation::NDer4(_f, x);
			if (!std::isfinite(first_der))
				return false;

			// Check second derivative has consistent sign (non-zero)
			Real left_sec_der = Derivation::NSecDer4(_f, x - 4 * eps);
			Real right_sec_der = Derivation::NSecDer4(_f, x + 4 * eps);

			if (std::abs(first_der) > eps * std::max({Real(1), std::abs(left_sec_der), std::abs(right_sec_der)}))
				return false; // Not a stationary point

			// Both should have the same sign AND be non-zero
			return std::isfinite(left_sec_der) && std::isfinite(right_sec_der) &&
			       left_sec_der != 0 && right_sec_der != 0 &&
			       std::signbit(left_sec_der) == std::signbit(right_sec_der);
		}
		bool IsInflectionPoint(Real x, Real eps) const {
			ValidateProbe(x, eps);
			// Inflection point: second derivative changes sign (concavity changes)
			// Note: First derivative does NOT need to be zero (that's for stationary points)
			Real left_sec_der = Derivation::NSecDer4(_f, x - 4 * eps);
			Real right_sec_der = Derivation::NSecDer4(_f, x + 4 * eps);

			// Check if second derivatives have opposite signs (sign change)
			return std::isfinite(left_sec_der) && std::isfinite(right_sec_der) &&
			       left_sec_der != 0 && right_sec_der != 0 &&
			       std::signbit(left_sec_der) != std::signbit(right_sec_der);
		}
		bool AppearsContinuous(Real x1, Real x2, int numPoints, Real eps = Precision::LooseTolerance, std::vector<Real>* discontinuities = nullptr) const {
			ValidateSampling(x1, x2, numPoints, eps);
			// Multi-stage approach to detect discontinuities:
			// 1) Sample at numPoints
			// 2) Check continuity at each point using IsContinuousAtPoint()
			// 3) Adaptive refinement where suspicious behavior detected

			bool allContinuous = true;
			std::vector<Real> suspiciousPoints;

			// Stage 1: Initial sampling
			for (std::size_t i = 0; i <= static_cast<std::size_t>(numPoints); i++) {
				Real x = SamplePoint(x1, x2, i, numPoints);
				if (!IsContinuousAtPoint(x, eps)) {
					allContinuous = false;
					suspiciousPoints.push_back(x);
				}
			}

			// Stage 2: Check for sign changes in derivative (potential discontinuities)
			// Sample derivative at midpoints to catch jump discontinuities
			for (int i = 0; i < numPoints; i++) {
				Real x_left = SamplePoint(x1, x2, i, numPoints);
				Real x_right = SamplePoint(x1, x2, i + 1, numPoints);
				Real x_mid = SamplePoint(x_left, x_right, 1, 2);

				// Check for large derivative changes (potential discontinuity)
				Real der_left = Derivation::NDer2(_f, x_left);
				Real der_right = Derivation::NDer2(_f, x_right);

				// If derivative changes dramatically or function value jumps
				Real val_left = _f(x_left);
				Real val_right = _f(x_right);
				(void)_f(x_mid);

				// Check for non-smooth behavior (jump or cusp)
				bool potentialJump = std::abs(val_right - val_left) > 10 * eps * std::abs(val_left + val_right);
				bool derivativeJump = !std::isnan(der_left) && !std::isnan(der_right) && std::abs(der_right - der_left) > 100 * eps;

				if (potentialJump || derivativeJump) {
					// Refine search in this interval
					if (!IsContinuousAtPoint(x_mid, eps)) {
						allContinuous = false;
						// Avoid duplicates
						if (std::find(suspiciousPoints.begin(), suspiciousPoints.end(), x_mid) == suspiciousPoints.end()) {
							suspiciousPoints.push_back(x_mid);
						}
					}
				}
			}

			// Return discontinuity locations if requested
			if (discontinuities != nullptr) {
				*discontinuities = suspiciousPoints;
			}

			return allContinuous;
		}
		/// Non-strict ordering on numPoints subdivisions, including both endpoints.
		bool IsMonotonicOnSamples(Real x1, Real x2, int numPoints) const {
			ValidateSampling(x1, x2, numPoints);
			Real previous = _f(x1);
			if (!std::isfinite(previous))
				return false;
			int direction = 0;
			for (std::size_t i = 1; i <= static_cast<std::size_t>(numPoints); i++) {
				const Real current = _f(SamplePoint(x1, x2, i, numPoints));
				if (!std::isfinite(current) || !UpdateSampleDirection(previous, current, direction))
					return false;
				previous = current;
			}
			return true;
		}
		
		/// @brief Find minimum value in N sample points with overflow protection
		/// Complexity: O(N) function evaluations.
		/// @param x1 Start of interval
		/// @param x2 End of interval
		/// @param numPoints Positive subdivision count (both endpoints are sampled)
		/// @return Minimum value found (ignoring overflow/NaN values), or NaN if all invalid
		Real MinInNPoints(Real x1, Real x2, int numPoints) {
			ValidateSampling(x1, x2, numPoints);
			Real min = std::numeric_limits<Real>::max();
			bool foundValid = false;

			for (std::size_t i = 0; i <= static_cast<std::size_t>(numPoints); i++) {
				SafeEvalResult evalResult = SafeEvaluate(_f, SamplePoint(x1, x2, i, numPoints), std::numeric_limits<Real>::max());
				if (evalResult.isValid) {
					min = std::min(min, evalResult.value);
					foundValid = true;
				}
			}
			return foundValid ? min : std::numeric_limits<Real>::quiet_NaN();
		}
		
		/// @brief Find maximum value in N sample points with overflow protection
		/// Complexity: O(N) function evaluations.
		/// @param x1 Start of interval
		/// @param x2 End of interval
		/// @param numPoints Positive subdivision count (both endpoints are sampled)
		/// @return Maximum value found (ignoring overflow/NaN values), or NaN if all invalid
		Real MaxInNPoints(Real x1, Real x2, int numPoints) {
			ValidateSampling(x1, x2, numPoints);
			Real max = std::numeric_limits<Real>::lowest();
			bool foundValid = false;

			for (std::size_t i = 0; i <= static_cast<std::size_t>(numPoints); i++) {
				SafeEvalResult evalResult = SafeEvaluate(_f, SamplePoint(x1, x2, i, numPoints), std::numeric_limits<Real>::max());
				if (evalResult.isValid) {
					max = std::max(max, evalResult.value);
					foundValid = true;
				}
			}
			return foundValid ? max : std::numeric_limits<Real>::quiet_NaN();
		}

		//////////////////////////////////////////////////////////////////////////
		// CONTINUITY ANALYSIS METHODS
		//////////////////////////////////////////////////////////////////////////

		// Compute left limit: lim(x→a⁻) f(x)
		// With overflow protection for singularities
		Real ComputeLeftLimit(Real x, Real eps = Precision::LooseTolerance, int maxSteps = 20) const {
			return ComputeOneSidedLimit(x, eps, maxSteps, true);
		}

		// Compute right limit: lim(x→a⁺) f(x)
		// With overflow protection for singularities
		Real ComputeRightLimit(Real x, Real eps = Precision::LooseTolerance, int maxSteps = 20) const {
			return ComputeOneSidedLimit(x, eps, maxSteps, false);
		}

		// Classify a discontinuity at point x
		DiscontinuityPoint ClassifyDiscontinuity(Real x, Real eps = Precision::LooseTolerance) const {
			DiscontinuityPoint disc;
			disc.x = x;
			disc.valueAtPoint = IsDefinedAtPoint(x) ? _f(x) : std::numeric_limits<Real>::quiet_NaN();
			disc.leftLimit = ComputeLeftLimit(x, eps);
			disc.rightLimit = ComputeRightLimit(x, eps);
			disc.jumpSize = 0.0;

			// Classify discontinuity type
			if (std::isinf(disc.leftLimit) || std::isinf(disc.rightLimit)) {
				disc.type = DiscontinuityType::Infinite;
			} else if (std::isnan(disc.leftLimit) || std::isnan(disc.rightLimit)) {
				disc.type = DiscontinuityType::UNKNOWN;
			} else if (SafeDifference(disc.leftLimit, disc.rightLimit) > eps * 1000 * (Real(1) + std::abs(disc.leftLimit))) {
				// Limits exist but differ significantly - JUMP discontinuity
				disc.type = DiscontinuityType::JUMP;
				disc.jumpSize = SafeDifference(disc.rightLimit, disc.leftLimit);
			} else {
				// Limits exist and agree
				Real limitValue = disc.leftLimit / Real(2) + disc.rightLimit / Real(2);

				if (!IsDefinedAtPoint(x)) {
					disc.type = DiscontinuityType::REMOVABLE; // Undefined at point
				} else if (std::abs(_f(x) - limitValue) > eps * 1000 * (1.0 + std::abs(limitValue))) {
					disc.type = DiscontinuityType::REMOVABLE; // Value differs from limit
				} else {
					// This shouldn't happen - if we're here, it should be continuous
					disc.type = DiscontinuityType::UNKNOWN;
				}
			}

			return disc;
		}

		// Find all discontinuities in an interval
		std::vector<DiscontinuityPoint> FindDiscontinuityCandidates(Real x1, Real x2, int numPoints = 1000, Real eps = Precision::LooseTolerance) const {
			ValidateSampling(x1, x2, numPoints, eps);
			std::vector<DiscontinuityPoint> discontinuities;

			// Stage 1: Check each sample point for continuity
			std::vector<Real> candidates;
			for (std::size_t i = 0; i <= static_cast<std::size_t>(numPoints); i++) {
				Real x = SamplePoint(x1, x2, i, numPoints);
				if (!IsContinuousAtPoint(x, eps)) {
					candidates.push_back(x);
				}
			}

			// Stage 2: Check between sample points for rapid changes (potential jumps)
			for (int i = 0; i < numPoints; i++) {
				Real x_left = SamplePoint(x1, x2, i, numPoints);
				Real x_right = SamplePoint(x1, x2, i + 1, numPoints);
				Real x_mid = SamplePoint(x_left, x_right, 1, 2);
				Real step = x_right - x_left;

				if (!IsDefinedAtPoint(x_left) || !IsDefinedAtPoint(x_right)) {
					// If points aren't defined, check the midpoint
					if (!IsContinuousAtPoint(x_mid, eps)) {
						bool alreadyFound = false;
						for (const auto& candX : candidates) {
							if (std::abs(candX - x_mid) < step / 2.0) {
								alreadyFound = true;
								break;
							}
						}
						if (!alreadyFound)
							candidates.push_back(x_mid);
					}
					continue;
				}

				Real val_left = _f(x_left);
				Real val_right = _f(x_right);

				// Check for large jump between consecutive points
				// Use a more sensitive threshold for detecting jumps
				Real jumpThreshold = eps * 100; // More sensitive

				// Also check relative changes for functions with large values
				Real maxVal = std::max(std::abs(val_left), std::abs(val_right));
				if (maxVal > 1.0)
					jumpThreshold = std::max(jumpThreshold, maxVal * eps * 10);

				if (std::abs(val_right - val_left) > jumpThreshold) {
					// Potential discontinuity - check multiple points in this interval
					for (int j = 1; j <= 4; j++) {
						Real x_test = SamplePoint(x_left, x_right, j, 5);
						if (!IsContinuousAtPoint(x_test, eps)) {
							// Avoid duplicates
							bool alreadyFound = false;
							for (const auto& candX : candidates) {
								if (std::abs(candX - x_test) < step / 5.0) {
									alreadyFound = true;
									break;
								}
							}
							if (!alreadyFound)
								candidates.push_back(x_test);
						}
					}
				}
			}

			// Stage 3: Classify each candidate discontinuity
			for (Real x : candidates) {
				DiscontinuityPoint disc = ClassifyDiscontinuity(x, eps);
				discontinuities.push_back(disc);
			}

			// Sort by x coordinate
			std::sort(discontinuities.begin(), discontinuities.end(),
					  [](const DiscontinuityPoint& a, const DiscontinuityPoint& b) { return a.x < b.x; });

			return discontinuities;
		}

		/// Sampled candidates and search metadata; absence of candidates is not a continuity proof.
		ContinuityAnalysisResult AnalyzeContinuity(Real x1, Real x2, int numSubintervals = 1000,
		                                          Real eps = Precision::LooseTolerance) const {
			ValidateSampling(x1, x2, numSubintervals, eps);
			return {x1, x2, numSubintervals, eps, FindDiscontinuityCandidates(x1, x2, numSubintervals, eps)};
		}

		// If given a periodic function, calculates the average period of the roots
		// of the function in the given interval
		Real calcRootsPeriod(Real t1, Real t2, int numPoints) {
			Vector<Real> root_brack_x1(10), root_brack_x2(10);
			int numFoundRoots = RootFinding::FindRootBrackets(_f, t1, t2, numPoints, root_brack_x1, root_brack_x2);

			if (numFoundRoots == 0)
				return 0.0;

			Vector<Real> roots(numFoundRoots);
			Vector<Real> rootDiffs(numFoundRoots - 1);
			for (int i = 0; i < numFoundRoots; i++) {
				roots[i] = RootFinding::FindRootBisection(_f, root_brack_x1[i], root_brack_x2[i], Precision::ModerateTolerance);

				if (i > 0)
					rootDiffs[i - 1] = roots[i] - roots[i - 1];
			}

			if (numFoundRoots == 1)
				return 0.0; // only one root found, no period

			return Statistics::Avg(rootDiffs);
		}
		[[deprecated("use IsMonotonicOnSamples(); this is a sampling test, not a proof")]]
		bool IsMonotonic(Real x1, Real x2, int numPoints) const {
			return IsMonotonicOnSamples(x1, x2, numPoints);
		}
		[[deprecated("use AppearsContinuous(); this is a sampling heuristic, not a proof")]]
		bool IsContinuous(Real x1, Real x2, int numPoints, Real eps = Precision::LooseTolerance,
		                  std::vector<Real>* discontinuities = nullptr) const {
			return AppearsContinuous(x1, x2, numPoints, eps, discontinuities);
		}
		[[deprecated("use FindDiscontinuityCandidates(); classifications are numerical estimates")]]
		std::vector<DiscontinuityPoint> FindDiscontinuities(Real x1, Real x2, int numPoints = 1000,
		                                                  Real eps = Precision::LooseTolerance) const {
			return FindDiscontinuityCandidates(x1, x2, numPoints, eps);
		}

		// ---- Deprecated 2.0 spellings (CONTRACT_POLICY section 11: predicates are PascalCase) ----
		[[deprecated("use IsDefinedAtPoint()")]]
		bool isDefinedAtPoint(Real x) const { return IsDefinedAtPoint(x); }
		[[deprecated("use IsDerivativeDefinedAtPoint()")]]
		bool isDerivativeDefinedAtPoint(Real x, Real eps = Precision::LooseTolerance) const { return IsDerivativeDefinedAtPoint(x, eps); }
		[[deprecated("use IsContinuousAtPoint()")]]
		bool isContinuousAtPoint(Real x, Real eps) const { return IsContinuousAtPoint(x, eps); }
		[[deprecated("use IsLocalOptimum()")]]
		bool isLocalOptimum(Real x, Real eps) const { return IsLocalOptimum(x, eps); }
		[[deprecated("use IsInflectionPoint()")]]
		bool isInflectionPoint(Real x, Real eps) const { return IsInflectionPoint(x, eps); }
		[[deprecated("use AppearsContinuous()")]]
		bool isContinuous(Real x1, Real x2, int numPoints, Real eps = Precision::LooseTolerance, std::vector<Real>* discontinuities = nullptr) const { return AppearsContinuous(x1, x2, numPoints, eps, discontinuities); }
		[[deprecated("use IsMonotonicOnSamples()")]]
		bool isMonotonic(Real x1, Real x2, int numPoints) const { return IsMonotonicOnSamples(x1, x2, numPoints); }

	};

	class RealFunctionComparer {
		IRealFunction& _f1;
		IRealFunction& _f2;

		static Real SampleStep(Real a, Real b, int numPoints) {
			if (!std::isfinite(a) || !std::isfinite(b) || numPoints <= 0)
				throw std::invalid_argument("Function comparison requires finite bounds and a positive number of points");
			return (b - a) / numPoints;
		}
		/// The larger value; an undefined (NaN) difference is kept, not skipped.
		static Real Larger(Real max, Real value) { return value > max || std::isnan(value) ? value : max; }
		Real AbsDiff(Real x) const { return std::abs(_f1(x) - _f2(x)); }
		Real RelDiff(Real x) const {
			const Real value = _f1(x);
			return value != 0 ? std::abs(value - _f2(x)) / std::abs(value) : Real(0);
		}

	public:
		RealFunctionComparer(IRealFunction& f1, IRealFunction& f2)
			: _f1(f1)
			, _f2(f2) {}

		/// Sums and averages use the numPoints samples a + i * (b - a) / numPoints for 0 <= i < numPoints.
		/// The maxima also include b. Relative differences skip the points where the first function is zero.
		Real getAbsDiffSum(Real a, Real b, int numPoints) const {
			const Real step = SampleStep(a, b, numPoints);
			Real sum = 0.0;
			for (int i = 0; i < numPoints; i++)
				sum += AbsDiff(a + i * step);
			return sum;
		}
		Real getAbsDiffAvg(Real a, Real b, int numPoints) const { return getAbsDiffSum(a, b, numPoints) / numPoints; }
		Real getAbsDiffMax(Real a, Real b, int numPoints) const {
			const Real step = SampleStep(a, b, numPoints);
			Real max = AbsDiff(b);
			for (int i = 0; i < numPoints; i++)
				max = Larger(max, AbsDiff(a + i * step));
			return max;
		}
		Real getRelDiffSum(Real a, Real b, int numPoints) const {
			const Real step = SampleStep(a, b, numPoints);
			Real sum = 0.0;
			for (int i = 0; i < numPoints; i++)
				sum += RelDiff(a + i * step);
			return sum;
		}
		Real getRelDiffAvg(Real a, Real b, int numPoints) const { return getRelDiffSum(a, b, numPoints) / numPoints; }
		Real getRelDiffMax(Real a, Real b, int numPoints) const {
			const Real step = SampleStep(a, b, numPoints);
			Real max = RelDiff(b);
			for (int i = 0; i < numPoints; i++)
				max = Larger(max, RelDiff(a + i * step));
			return max;
		}

		///////////                  Integration measures                /////////
		Real getIntegratedDiff(Real a, Real b, IntegrationMethod method = IntegrationMethod::TRAP) {
			return getIntegratedDiff(_f1, _f2, a, b, method);
		}
		static Real getIntegratedDiff(IRealFunction& f1, IRealFunction& f2, Real a, Real b,
									  IntegrationMethod method = IntegrationMethod::TRAP) {
			RealFuncDiff helper(f1, f2);

			switch (method) {
			case IntegrationMethod::SIMPSON:
				return IntegrateSimpson(helper, a, b);
			case IntegrationMethod::ROMBERG:
				return IntegrateRomberg(helper, a, b);
			default:
				return IntegrateTrap(helper, a, b);
			}
		}

		Real getIntegratedAbsDiff(Real a, Real b, IntegrationMethod method = IntegrationMethod::TRAP) {
			return getIntegratedAbsDiff(_f1, _f2, a, b, method);
		}
		static Real getIntegratedAbsDiff(IRealFunction& f1, IRealFunction& f2, Real a, Real b,
										 IntegrationMethod method = IntegrationMethod::TRAP) {
			RealFuncAbsDiff helper(f1, f2);

			switch (method) {
			case IntegrationMethod::SIMPSON:
				return IntegrateSimpson(helper, a, b);
			case IntegrationMethod::ROMBERG:
				return IntegrateRomberg(helper, a, b);
			default:
				return IntegrateTrap(helper, a, b);
			}
		}

		Real getIntegratedSqrDiff(Real a, Real b, IntegrationMethod method = IntegrationMethod::TRAP) {
			return getIntegratedSqrDiff(_f1, _f2, a, b, method);
		}
		static Real getIntegratedSqrDiff(IRealFunction& f1, IRealFunction& f2, Real a, Real b,
										 IntegrationMethod method = IntegrationMethod::TRAP) {
			RealFuncDiffSqr helper(f1, f2);

			switch (method) {
			case IntegrationMethod::SIMPSON:
				return IntegrateSimpson(helper, a, b);
			case IntegrationMethod::ROMBERG:
				return IntegrateRomberg(helper, a, b);
			default:
				return IntegrateTrap(helper, a, b);
			}
		}
	};
} // namespace MML
#endif