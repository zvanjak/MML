///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        RootFindingMethods.h                                                ///
///  Description: Advanced root finding algorithms                                    ///
///               Newton-Raphson, Secant, Ridders, and Brent methods                  ///
///                                                                                   ///
///  REFERENCES:                                                                      ///
///    [NR3]  Press et al., Numerical Recipes 3rd ed., Ch. 9                         ///
///    [B73]  Brent, R.P. (1973). Algorithms for Minimization without Derivatives    ///
///    [R79]  Ridders, C.J.F. (1979). IEEE Trans. Circ. Syst. 26(11), pp. 979-980   ///
///    [D01]  Dekker, T.J. (1969). Constructive Aspects Fund. Thm. Algebra, pp.37-48///
///                                                                                   ///
///  See references/book_references.md and references/paperes_references.md          ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see LICENSE.md)                                         ///
///                                                                                   ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_ROOTFINDING_METHODS_H
#define MML_ROOTFINDING_METHODS_H

#include <mml/MMLBase.h>
#include <mml/MMLNumericValidation.h>

#include <mml/interfaces/IFunction.h>

#include <mml/core/Derivation.h>

#include <mml/algorithms/RootFinding/RootFindingBase.h>

namespace MML {
	namespace RootFinding {

		/*********************************************************************/
		/*****           Forward Declarations                            *****/
		/*********************************************************************/
		// Config-based overloads declared here so simple versions can call them
		static RootFindingResult FindRootNewtonDetailed(const IRealFunction& func, Real x1, Real x2,
												const RootFindingConfig& config);
		static RootFindingResult FindRootSecantDetailed(const IRealFunction& func, Real x1, Real x2,
												const RootFindingConfig& config);
		static RootFindingResult FindRootRiddersDetailed(const IRealFunction& func, Real x1, Real x2,
												 const RootFindingConfig& config);
		static RootFindingResult FindRootBrentDetailed(const IRealFunction& func, Real x1, Real x2,
											   const RootFindingConfig& config);

		/*********************************************************************/
		/*****           Newton-Raphson method                           *****/
		/*********************************************************************/
		/// Find root using the Newton-Raphson method (Newton's method).
		///
		/// Newton-Raphson is the premier method for root finding when speed matters:
		/// it exhibits quadratic convergence near roots, doubling the number of correct
		/// digits each iteration. On its own it can diverge; this implementation is the
		/// SAFEGUARDED variant (Numerical Recipes rtsafe, §9.4): every Newton step is checked
		/// against the bracket and falls back to bisection when it would leave the bracket,
		/// would not converge fast enough, or the derivative is zero/non-finite. The
		/// derivative is computed numerically (4-point stencil); an overload taking an
		/// analytic derivative is also provided.
		///
		/// ALGORITHM:
		/// - Maintain a bracket [xl, xh] with f(xl) < 0 < f(xh); start at the midpoint
		/// - At each step:
		/// 1. Evaluate f(x) and f'(x) at current point
		/// 2. If the Newton step x - f/f' stays inside the bracket and |2f| <= |dx_old f'|
		///    take it; otherwise take a bisection step x = (xl + xh)/2
		/// 3. Update the bracket with the sign of f(x_new)
		/// 4. Continue until |dx| < xacc or |f| below the function tolerance
		///
		/// DERIVATIVE:
		/// - Uses 4-point central difference formula (NDer4)
		/// - Accuracy: O(h^4) where h is step size
		/// - No analytical derivative needed
		///
		/// CONVERGENCE:
		/// - Near root: QUADRATIC convergence
		/// - Error decreases as e_{n+1} ≈ e_n² (doubles correct digits each step)
		/// - Typical: 3-6 iterations for machine precision
		/// - Far from the root or at stationary points: bisection steps, always convergent
		///
		/// ADVANTAGES:
		/// - Extremely fast convergence near roots
		/// - Cannot fail on a bracketed continuous function (bisection safeguard)
		/// - Well-suited for smooth functions
		///
		/// DISADVANTAGES:
		/// - Needs a bracket (as does FindRootSecant in MML)
		/// - Needs derivative (here computed numerically: 4 extra evaluations per step)
		///
		/// ROBUSTNESS FEATURES:
		/// - Bracket is maintained and shrunk at every iteration
		/// - Zero / non-finite derivative -> bisection step instead of failure
		/// - Maximum iteration limit
		///
		/// ERROR HANDLING (simple overload):
		/// - Throws RootFindingError if the root is not bracketed, if f is non-finite,
		///   or if the maximum number of iterations is exhausted
		/// - The config overload returns the same conditions as status codes
		///
		/// USE CASES:
		/// - When you need high precision quickly
		/// - For smooth, well-behaved functions
		/// - When you have good initial bracket
		/// - Problems where function evaluation is cheap
		///
		/// @param func  Real function implementing IRealFunction interface
		/// @param x1    Left endpoint of initial bracket
		/// @param x2    Right endpoint of initial bracket
		/// @param xacc  Absolute accuracy tolerance (typical: 1e-10 to 1e-15)
		/// @return Root estimate accurate to within xacc
		///
		/// POSTCONDITION:
		/// - |func(root)| typically ~1e-15 (machine precision) even if xacc larger
		/// - Number of iterations typically 3-6
		///
		/// Based on Numerical Recipes §9.4
		/// @see FindRootNewtonDetailed(const IRealFunction&, Real, Real, const RootFindingConfig&)
		static inline Real FindRootNewton(const IRealFunction& func, Real x1, Real x2, Real xacc) {
			RootFindingConfig config;
			config.tolerance = xacc;
			config.max_iterations = 0;  // Use default from Defaults namespace
			
			auto result = FindRootNewtonDetailed(func, x1, x2, config);
			if (!result.converged)
				throw RootFindingError(result.error_message);
			return result.root;
		}

		template<RealFunctionCallable Function>
			requires (!std::derived_from<std::remove_cvref_t<Function>, IRealFunction>)
		static Real FindRootNewton(Function&& func, Real x1, Real x2, Real xacc)
		{
			MML::Detail::RealFunctionCallableAdapter<Function> adapter(func);
			return FindRootNewton(adapter, x1, x2, xacc);
		}

		namespace Detail {
			/// Safeguarded Newton-Raphson on a bracket (Numerical Recipes rtsafe, §9.4).
			///
			/// Keeps a bracket [xl, xh] with f(xl) < 0 < f(xh) at all times. A Newton step is taken
			/// only if it stays inside the bracket and at least halves the previous step length;
			/// otherwise (including a zero or non-finite derivative) a bisection step is taken.
			/// Convergence is therefore guaranteed for any continuous f with a sign change, while
			/// retaining quadratic convergence near a simple root.
			template<typename DerivativeFn>
			RootFindingResult FindRootNewtonSafeguarded(const IRealFunction& func, DerivativeFn&& derivative,
														Real x1, Real x2, const RootFindingConfig& userConfig,
														const char* algorithmName) {
				RootFindingResult result;
				RootFindingResultFinalizer finalizer(result, algorithmName);
				if (!IsValidConfig(userConfig) || !AreValidEndpoints(x1, x2)) {
					result.status = AlgorithmStatus::InvalidInput;
					result.error_message = "Invalid configuration or endpoints in FindRootNewton";
					return result;
				}

				Real f1 = EvaluateFunction(func, x1, result.function_evaluations);
				Real f2 = EvaluateFunction(func, x2, result.function_evaluations);
				if (!IsFunctionValueValid(f1) || !IsFunctionValueValid(f2)) {
					result.status = AlgorithmStatus::NumericalInstability;
					result.error_message = "Non-finite endpoint value in FindRootNewton";
					return result;
				}
				const RootFindingConfig config = ScaleFunctionTolerance(userConfig, f1, f2);
				if (AcceptEndpointRoot(result, config, x1, f1, x2, f2)) return result;
				if (!HaveOppositeSigns(f1, f2)) {
					result.status = AlgorithmStatus::InvalidInput;
					result.error_message = "Root must be bracketed for Newton-Raphson method";
					return result;
				}

				// Orient the bracket so that f(xl) < 0 < f(xh)
				Real xl, xh;
				if (f1 < 0.0) { xl = x1; xh = x2; }
				else          { xl = x2; xh = x1; }

				Real rts = MML::Real(0.5) * (x1 + x2);
				Real dxold = std::abs(x2 - x1);
				Real dx = dxold;
				Real f = EvaluateFunction(func, rts, result.function_evaluations);
				result.root = rts;
				result.function_value = f;
				result.x_error = NoEstimate;
				if (!IsFunctionValueValid(f)) {
					result.status = AlgorithmStatus::NumericalInstability;
					result.error_message = "Non-finite midpoint value in FindRootNewton";
					return result;
				}
				if (std::abs(f) <= EffectiveFTolerance(config)) {
					result.converged = true;
					result.achieved_tolerance = std::abs(f);
					return result;
				}
				int bisectionSteps = 0;

				int maxIter = (config.max_iterations > 0) ? config.max_iterations : Defaults::NewtonRaphsonMaxSteps;
				for (int j = 0; j < maxIter; j++) {
					const Real df = derivative(rts);
					// Newton step leaves the bracket, is not converging fast enough, or the derivative is unusable -> bisect
					const bool usableDerivative = IsFunctionValueValid(df) && df != 0.0; // tol-ok: IEEE zero-denominator guard; tiny slopes remain usable.
					const Real newtonStep = usableDerivative ? f / df : NoEstimate;
					const Real candidate = rts - newtonStep;
					const bool newtonOutOfBracket = !IsFunctionValueValid(candidate)
						|| candidate < std::min(xl, xh) || candidate > std::max(xl, xh);
					const bool newtonTooSlow = std::abs(newtonStep) > MML::Real(0.5) * std::abs(dxold);
					if (!usableDerivative || newtonOutOfBracket || newtonTooSlow) {
						dxold = dx;
						dx = MML::Real(0.5) * (xh - xl);
						rts = xl + dx;
						++bisectionSteps;
					} else {
						dxold = dx;
						dx = newtonStep;
						rts = candidate;
					}

					f = EvaluateFunction(func, rts, result.function_evaluations);
					result.root = rts;
					result.function_value = f;
					result.iterations_used = j + 1;
					result.achieved_tolerance = std::abs(dx);
					result.x_error = std::abs(dx);
					if (!IsFunctionValueValid(f)) {
						result.status = AlgorithmStatus::NumericalInstability;
						result.error_message = "Non-finite function value in FindRootNewton";
						return result;
					}

					if (config.verbose && config.verboseStream) {
						*config.verboseStream << algorithmName << " iter " << j << ": x=" << rts
							<< ", f(x)=" << f << ", dx=" << dx << (bisectionSteps > 0 ? " (bisection used)" : "") << std::endl;
					}
					if (MeetsConvergence(config, rts, std::abs(dx), f)) {
						result.converged = true;
						return result;
					}

					// Maintain the bracket
					if (f < 0.0) xl = rts;
					else         xh = rts;
				}

				result.root = rts;
				result.function_value = f;
				result.iterations_used = maxIter;
				result.achieved_tolerance = std::abs(dx);
				result.x_error = std::abs(dx);
				result.status = AlgorithmStatus::MaxIterationsExceeded;
				result.error_message = "Maximum number of iterations exceeded in FindRootNewton";
				return result;
			}
		} // namespace Detail

		/// Find root using the safeguarded Newton-Raphson method with configurable parameters.
		///
		/// Numerical Recipes rtsafe (§9.4): Newton steps while they stay inside the bracket and
		/// converge, bisection steps otherwise - so a zero derivative or a wild Newton jump can
		/// never make the method fail on a bracketed continuous function. The derivative is
		/// computed numerically with Derivation::NDer4; use the overload taking a derivative
		/// function when an analytic f' is available.
		///
		/// @param func   Real function implementing IRealFunction interface
		/// @param x1     Left endpoint of initial bracket
		/// @param x2     Right endpoint of initial bracket
		/// @param config Configuration parameters (tolerance, max_iterations, etc.)
		/// @return RootFindingResult with root value and convergence diagnostics
		static RootFindingResult FindRootNewtonDetailed(const IRealFunction& func, Real x1, Real x2,
												const RootFindingConfig& config) {
			int derivativeEvaluations = 0;
			auto result = Detail::FindRootNewtonSafeguarded(func,
				[&](Real x) {
					return Derivation::NDer4([&](Real sample) {
						return Detail::EvaluateFunction(func, sample, derivativeEvaluations);
					}, x);
				}, x1, x2, config, "Newton");
			if (derivativeEvaluations > std::numeric_limits<int>::max() - result.function_evaluations)
				throw RootFindingError("Newton: function evaluation counter overflow");
			result.function_evaluations += derivativeEvaluations;
			return result;
		}

		template<RealFunctionCallable Function>
			requires (!std::derived_from<std::remove_cvref_t<Function>, IRealFunction>)
		static RootFindingResult FindRootNewtonDetailed(Function&& func, Real x1, Real x2,
										const RootFindingConfig& config)
		{
			MML::Detail::RealFunctionCallableAdapter<Function> adapter(func);
			return FindRootNewtonDetailed(adapter, x1, x2, config);
		}

		/// Safeguarded Newton-Raphson with an analytic derivative (Numerical Recipes rtsafe).
		///
		/// @param func   Function f
		/// @param dfunc  Its derivative f'
		/// @param x1,x2  Bracket with f(x1) f(x2) < 0
		/// @param config Configuration parameters
		static RootFindingResult FindRootNewtonDetailed(const IRealFunction& func, const IRealFunction& dfunc,
												Real x1, Real x2, const RootFindingConfig& config) {
			return Detail::FindRootNewtonSafeguarded(func,
				[&dfunc](Real x) { return dfunc(x); }, x1, x2, config, "NewtonAnalytic");
		}

		/// Safeguarded Newton-Raphson with an analytic derivative; throws RootFindingError on failure.
		static inline Real FindRootNewton(const IRealFunction& func, const IRealFunction& dfunc, Real x1, Real x2, Real xacc) {
			RootFindingConfig config;
			config.tolerance = xacc;
			config.max_iterations = 0;
			auto result = FindRootNewtonDetailed(func, dfunc, x1, x2, config);
			if (!result.converged)
				throw RootFindingError(result.error_message);
			return result.root;
		}

		/*********************************************************************/
		/*****           Secant method                                   *****/
		/*********************************************************************/
		/// Find root using the secant method.
		///
		/// The secant method is a derivative-free variant of Newton's method that approximates
		/// the derivative using a finite difference. This implementation requires the two
		/// initial points to bracket the root (f(x1) and f(x2) must have opposite signs).
		/// The method exhibits superlinear convergence with order φ ≈ 1.618 (the golden ratio).
		///
		/// ALGORITHM:
		/// - Start with two initial guesses x0, x1
		/// - Iteration formula: x_{n+1} = x_n - f(x_n) * (x_n - x_{n-1}) / (f(x_n) - f(x_{n-1}))
		/// - Update: x_{n-1} ← x_n, x_n ← x_{n+1}
		/// - Continue until |x_{n+1} - x_n| < tolerance
		///
		/// DERIVATIVE APPROXIMATION:
		/// - Approximates f'(x_n) ≈ (f(x_n) - f(x_{n-1})) / (x_n - x_{n-1})
		/// - No analytical derivative needed
		/// - Only one new function evaluation per iteration (vs two for Newton with numerical derivative)
		///
		/// CONVERGENCE:
		/// - Superlinear convergence: order φ = (1 + √5)/2 ≈ 1.618
		/// - Error: e_{n+1} ≈ C * e_n^φ
		/// - Faster than bisection or false position
		/// - Slower than Newton (which is quadratic)
		/// - More efficient than Newton when derivatives are expensive
		///
		/// ADVANTAGES:
		/// - No derivative needed (unlike Newton)
		/// - Superlinear convergence
		/// - Only one function evaluation per iteration
		/// - Simple to implement
		///
		/// DISADVANTAGES:
		/// - May diverge with poor initial guesses
		/// - No bracket maintenance (can jump away from root)
		/// - Slower than Newton for smooth functions
		/// - Can fail if f(x_n) = f(x_{n-1})
		///
		/// ROBUSTNESS:
		/// - Requires a sign change on [x1, x2] and starts from the endpoint with smaller |f|
		/// - Iterates are NOT clamped to the initial bracket (no bracket maintenance);
		///   use Ridders or Brent when guaranteed bracketing is needed
		///
		/// USE CASES:
		/// - When derivatives are expensive or unavailable
		/// - For smooth functions where you have good initial guesses
		/// - When Newton is overkill but bisection is too slow
		/// - In multi-dimensional optimization as component
		///
		/// @param func  Real function implementing IRealFunction interface
		/// @param x1    First initial guess (used for bracket if needed)
		/// @param x2    Second initial guess
		/// @param xacc  Absolute accuracy tolerance (typical: 1e-8 to 1e-12)
		/// @return Root estimate
		///
		/// POSTCONDITION:
		/// - |func(root)| typically << xacc due to superlinear convergence
		/// - Typical iterations: 5-10 for machine precision
		///
		/// Based on Numerical Recipes §9.2
		/// @see FindRootSecantDetailed(const IRealFunction&, Real, Real, const RootFindingConfig&)
		static inline Real FindRootSecant(const IRealFunction& func, Real x1, Real x2, Real xacc) {
			RootFindingConfig config;
			config.tolerance = xacc;
			config.max_iterations = 0;
			
			auto result = FindRootSecantDetailed(func, x1, x2, config);
			if (!result.converged)
				throw RootFindingError(result.error_message);
			return result.root;
		}

		template<RealFunctionCallable Function>
			requires (!std::derived_from<std::remove_cvref_t<Function>, IRealFunction>)
		static Real FindRootSecant(Function&& func, Real x1, Real x2, Real xacc)
		{
			MML::Detail::RealFunctionCallableAdapter<Function> adapter(func);
			return FindRootSecant(adapter, x1, x2, xacc);
		}

		/// Find root using secant method with configurable parameters.
		static RootFindingResult FindRootSecantDetailed(const IRealFunction& func, Real x1, Real x2,
												const RootFindingConfig& userConfig) {
			RootFindingResult result;
			RootFindingResultFinalizer finalizer(result, "Secant");
			if (!IsValidConfig(userConfig) || !AreValidEndpoints(x1, x2)) {
				result.status = AlgorithmStatus::InvalidInput;
				result.error_message = "Invalid configuration or endpoints in FindRootSecant";
				return result;
			}
			Real f1 = Detail::EvaluateFunction(func, x1, result.function_evaluations);
			Real f2 = Detail::EvaluateFunction(func, x2, result.function_evaluations);

			if (!IsFunctionValueValid(f1) || !IsFunctionValueValid(f2)) {
				result.status = AlgorithmStatus::NumericalInstability;
				result.error_message = "Non-finite function values in FindRootSecant";
				return result;
			}
			const RootFindingConfig config = ScaleFunctionTolerance(userConfig, f1, f2);
			if (AcceptEndpointRoot(result, config, x1, f1, x2, f2)) return result;

			if (!Detail::HaveOppositeSigns(f1, f2)) {
				result.status = AlgorithmStatus::InvalidInput;
				result.error_message = "Root must be bracketed for Secant method";
				return result;
			}

			if (std::abs(f1) < std::abs(f2)) {
				std::swap(x1, x2);
				std::swap(f1, f2);
			}

			int maxIter = (config.max_iterations > 0) ? config.max_iterations : Defaults::NewtonRaphsonMaxSteps;
			Real dx = 0.0;

			for (int j = 0; j < maxIter; j++) {
				dx = (x2 - x1) * Detail::ScaledSecantFraction(f2, f1);

				if (!IsFinite(dx)) {
					result.status = AlgorithmStatus::NumericalInstability;
					result.root = x2;
					result.function_value = f2;
					result.iterations_used = j + 1;
					result.error_message = "Non-finite step in FindRootSecant";
					return result;
				}

				x1 = x2;
				f1 = f2;
				x2 -= dx;
				f2 = Detail::EvaluateFunction(func, x2, result.function_evaluations);

				if (!IsFunctionValueValid(f2)) {
					result.status = AlgorithmStatus::NumericalInstability;
					result.root = x2;
					result.function_value = f2;
					result.iterations_used = j + 1;
					result.error_message = "Non-finite function value in FindRootSecant";
					return result;
				}

				if (config.verbose && config.verboseStream) {
					*config.verboseStream << "Secant iter " << j << ": x=" << x2 
							  << ", f(x)=" << f2 << ", dx=" << dx << std::endl;
				}

				if (MeetsConvergence(config, x2, std::abs(dx), f2)) {
					result.root = x2;
					result.function_value = f2;
					result.iterations_used = j + 1;
					result.converged = true;
					result.achieved_tolerance = std::abs(dx);
					result.x_error = std::abs(dx);
					return result;
				}
			}
			
			result.root = x2;
			result.function_value = f2;
			result.iterations_used = maxIter;
			result.achieved_tolerance = std::abs(dx);
			result.x_error = std::abs(dx);
			result.status = AlgorithmStatus::MaxIterationsExceeded;
			result.error_message = "Maximum number of iterations exceeded in FindRootSecant";
			return result;
		}

		template<RealFunctionCallable Function>
			requires (!std::derived_from<std::remove_cvref_t<Function>, IRealFunction>)
		static RootFindingResult FindRootSecantDetailed(Function&& func, Real x1, Real x2,
										const RootFindingConfig& config)
		{
			MML::Detail::RealFunctionCallableAdapter<Function> adapter(func);
			return FindRootSecantDetailed(adapter, x1, x2, config);
		}

		/*********************************************************************/
		/*****           Ridders method                                  *****/
		/*********************************************************************/
		/// Find root using Ridders' method of exponential interpolation.
		///
		/// Ridders' method is an elegant root-finding algorithm that uses exponential
		/// function fitting rather than linear interpolation. It combines the reliability
		/// of bisection with superlinear convergence, making it an excellent general-purpose
		/// method. The algorithm maintains a bracket and exhibits quadratic convergence.
		///
		/// ALGORITHM:
		/// - Start with bracket [x1, x2] where f(x1)*f(x2) < 0
		/// - Iteration loop:
		/// 1. Compute midpoint: xm = (x1 + x2) / 2
		/// 2. Evaluate: f1 = f(x1), fm = f(xm), f2 = f(x2)
		/// 3. Compute: s = √(fm² - f1*f2)
		/// 4. New estimate: x4 = xm + (xm - x1) * sign(f1 - f2) * fm / s
		/// 5. Update bracket with x4 and appropriate endpoint
		/// 6. Continue until |f(x4)| < tolerance
		///
		/// MATHEMATICAL BASIS:
		/// - Fits an exponential function through three points
		/// - Formula derived from: f(x) = A*e^(λx) + B*e^(-λx)
		/// - More sophisticated than linear interpolation
		/// - Naturally handles varying function curvature
		///
		/// CONVERGENCE:
		/// - Quadratic convergence (same as Newton!)
		/// - Error: e_{n+1} ≈ C * e_n²
		/// - Guaranteed convergence (maintains bracket)
		/// - Typically 2-3 times faster than false position
		/// - Comparable to Newton without needing derivatives
		///
		/// ADVANTAGES:
		/// - Quadratic convergence without derivatives
		/// - Guaranteed convergence (bracket maintained)
		/// - Robust against poor initial guesses
		/// - Never fails for continuous functions with sign change
		/// - Often outperforms Newton on difficult functions
		///
		/// DISADVANTAGES:
		/// - More function evaluations per iteration (3 vs 1 for bisection)
		/// - Slightly more complex implementation
		/// - Square root operation adds computational cost
		///
		/// COMPARISON:
		/// - vs Bisection: Much faster (quadratic vs linear)
		/// - vs False Position: Faster, more reliable
		/// - vs Newton: No derivative needed, more robust
		/// - vs Secant: Faster, guaranteed convergence
		///
		/// USE CASES:
		/// - General-purpose root finding (excellent default choice)
		/// - When derivatives unavailable but speed matters
		/// - For difficult functions where Newton might fail
		/// - When robustness AND speed both important
		///
		/// @param func  Real function implementing IRealFunction interface
		/// @param x1    Left endpoint of bracket
		/// @param x2    Right endpoint of bracket
		/// @param xacc  Absolute accuracy tolerance (typical: 1e-10 to 1e-15)
		/// @return Root estimate
		///
		/// POSTCONDITION:
		/// - |func(root)| typically at machine precision
		/// - Typical iterations: 5-8 for double precision
		/// - Root guaranteed in original bracket
		///
		/// Based on Numerical Recipes §9.2
		/// @see FindRootRiddersDetailed(const IRealFunction&, Real, Real, const RootFindingConfig&)
		static inline Real FindRootRidders(const IRealFunction& func, Real x1, Real x2, Real xacc) {
			RootFindingConfig config;
			config.tolerance = xacc;
			config.max_iterations = 0;
			
			auto result = FindRootRiddersDetailed(func, x1, x2, config);
			if (!result.converged)
				throw RootFindingError(result.error_message);
			return result.root;
		}

		template<RealFunctionCallable Function>
			requires (!std::derived_from<std::remove_cvref_t<Function>, IRealFunction>)
		static Real FindRootRidders(Function&& func, Real x1, Real x2, Real xacc)
		{
			MML::Detail::RealFunctionCallableAdapter<Function> adapter(func);
			return FindRootRidders(adapter, x1, x2, xacc);
		}

		/// Find root using Ridders' method with configurable parameters.
		static RootFindingResult FindRootRiddersDetailed(const IRealFunction& func, Real x1, Real x2,
												 const RootFindingConfig& userConfig) {
			RootFindingResult result;
			RootFindingResultFinalizer finalizer(result, "Ridders");
			if (!IsValidConfig(userConfig) || !AreValidEndpoints(x1, x2)) {
				result.status = AlgorithmStatus::InvalidInput;
				result.error_message = "Invalid configuration or endpoints in FindRootRidders";
				return result;
			}
			Real f1 = Detail::EvaluateFunction(func, x1, result.function_evaluations);
			Real f2 = Detail::EvaluateFunction(func, x2, result.function_evaluations);

			if (!IsFunctionValueValid(f1) || !IsFunctionValueValid(f2)) {
				result.status = AlgorithmStatus::NumericalInstability;
				result.error_message = "Non-finite function values in FindRootRidders";
				return result;
			}
			const RootFindingConfig config = ScaleFunctionTolerance(userConfig, f1, f2);
			if (AcceptEndpointRoot(result, config, x1, f1, x2, f2)) return result;
			if (!Detail::HaveOppositeSigns(f1, f2)) {
				result.status = AlgorithmStatus::InvalidInput;
				result.error_message = "Root must be bracketed for Ridders method";
				return result;
			}

			int maxIter = (config.max_iterations > 0) ? config.max_iterations : Defaults::BisectionMaxSteps;
			Real ans = NoEstimate;   // no previous estimate yet

			for (int j = 0; j < maxIter; j++) {
				Real xm = MML::Real(0.5) * (x1 + x2);
				Real fm = Detail::EvaluateFunction(func, xm, result.function_evaluations);

				if (!IsFunctionValueValid(fm)) {
					result.status = AlgorithmStatus::NumericalInstability;
					result.root = ans;
					result.function_value = fm;
					result.iterations_used = j + 1;
					result.error_message = "Non-finite function value in FindRootRidders";
					return result;
				}

				// Ridders' denominator (Numerical Recipes zriddr, §9.2).
				// Scaling by the geometric mean also preserves highly unequal endpoint magnitudes.
				const Real geometricMean = Detail::GeometricMeanMagnitude(f1, f2);
				const Real scale = std::max(std::abs(fm), geometricMean);
				const Real normalizedMidpoint = fm / scale;
				Real s = std::hypot(normalizedMidpoint, geometricMean / scale);
				if (s == 0.0) {
					result.root = xm;
					result.function_value = fm;
					result.iterations_used = j + 1;
					result.converged = std::abs(fm) <= EffectiveFTolerance(config);
					result.status = result.converged ? AlgorithmStatus::Success : AlgorithmStatus::Stalled;
					result.achieved_tolerance = std::abs(x2 - x1);
					result.x_error = std::abs(x2 - x1);
					if (!result.converged) result.error_message = "Ridders interpolation stalled";
					return result;
				}

				Real xnew = xm + (xm - x1) * ((f1 >= f2 ? MML::Real(1.0) : -MML::Real(1.0)) * normalizedMidpoint / s);

				if (HasEstimate(ans) && std::abs(xnew - ans) <= EffectiveXTolerance(config, xnew)) {
					result.root = ans;
					result.function_value = Detail::EvaluateFunction(func, ans, result.function_evaluations);
					result.iterations_used = j + 1;
					result.converged = true;
					result.achieved_tolerance = std::abs(xnew - ans);
					result.x_error = std::abs(xnew - ans);
					return result;
				}

				ans = xnew;
				Real fnew = Detail::EvaluateFunction(func, ans, result.function_evaluations);

				if (!IsFunctionValueValid(fnew)) {
					result.status = AlgorithmStatus::NumericalInstability;
					result.root = ans;
					result.function_value = fnew;
					result.iterations_used = j + 1;
					result.error_message = "Non-finite function value in FindRootRidders";
					return result;
				}

				if (config.verbose && config.verboseStream) {
					*config.verboseStream << "Ridders iter " << j << ": x=" << ans 
							  << ", f(x)=" << fnew << std::endl;
				}

				if (MeetsConvergence(config, ans, std::abs(x2 - x1), fnew)) {
					result.root = ans;
					result.function_value = fnew;
					result.iterations_used = j + 1;
					result.converged = true;
					result.achieved_tolerance = std::abs(fnew);
					result.x_error = std::abs(x2 - x1);
					return result;
				}

				// Update bracket
				if (std::copysign(fm, fnew) != fm) {
					x1 = xm;
					f1 = fm;
					x2 = ans;
					f2 = fnew;
				} else if (std::copysign(f1, fnew) != f1) {
					x2 = ans;
					f2 = fnew;
				} else {
					x1 = ans;
					f1 = fnew;
				}

				if (std::abs(x2 - x1) <= EffectiveXTolerance(config, ans)) {
					result.root = ans;
					result.function_value = fnew;
					result.iterations_used = j + 1;
					result.converged = true;
					result.achieved_tolerance = std::abs(x2 - x1);
					result.x_error = std::abs(x2 - x1);
					return result;
				}
			}
			
			result.root = ans;
			result.function_value = Detail::EvaluateFunction(func, ans, result.function_evaluations);
			result.iterations_used = maxIter;
			result.achieved_tolerance = std::abs(x2 - x1);
			result.x_error = std::abs(x2 - x1);
			result.status = AlgorithmStatus::MaxIterationsExceeded;
			result.error_message = "Maximum number of iterations exceeded in FindRootRidders";
			return result;
		}

		template<RealFunctionCallable Function>
			requires (!std::derived_from<std::remove_cvref_t<Function>, IRealFunction>)
		static RootFindingResult FindRootRiddersDetailed(Function&& func, Real x1, Real x2,
											 const RootFindingConfig& config)
		{
			MML::Detail::RealFunctionCallableAdapter<Function> adapter(func);
			return FindRootRiddersDetailed(adapter, x1, x2, config);
		}

		/*********************************************************************/
		/*****           Brent method (van Wijngaarden-Dekker-Brent)    *****/
		/*********************************************************************/
		/// Find root using Brent's method (the gold standard for root finding).
		///
		/// Brent's method is widely considered the best general-purpose root-finding algorithm.
		/// It combines the reliability of bisection, the speed of inverse quadratic interpolation,
		/// and the efficiency of the secant method. The algorithm adaptively chooses the best
		/// strategy at each iteration, guaranteeing convergence while optimizing speed.
		///
		/// ALGORITHM:
		/// - Maintains bracket [a,b] where f(a)*f(b) < 0
		/// - At each iteration, chooses ONE of:
		/// 1. Inverse quadratic interpolation (if three points available and well-conditioned)
		/// 2. Secant method (linear interpolation)
		/// 3. Bisection (if interpolation gives poor step)
		/// - Uses several safeguards to ensure reliability
		/// - Keeps track of previous iterations to make intelligent choices
		///
		/// INVERSE QUADRATIC INTERPOLATION:
		/// - Fits parabola through three points: (f_a, a), (f_b, b), (f_c, c)
		/// - Solves for x where parabola crosses zero
		/// - Provides fast convergence when function is well-behaved
		/// - Order of convergence: approximately 1.839
		///
		/// CONVERGENCE:
		/// - Superlinear convergence: order approximately 1.839
		/// - Guaranteed to converge (maintains bracket)
		/// - At worst, reduces bracket by factor of 2 (bisection)
		/// - At best, converges like inverse quadratic interpolation
		/// - Adapts strategy based on function behavior
		///
		/// SAFEGUARDS:
		/// - Falls back to bisection if:
		/// * Interpolated point outside bracket
		/// * Step too small (stagnation)
		/// * Step not reducing bracket fast enough
		/// - Maintains |f(b)| ≤ |f(a)| invariant
		/// - Tracks previous steps to detect poor progress
		///
		/// ADVANTAGES:
		/// - Best all-around performance
		/// - Extremely robust (never fails if root exists)
		/// - No derivatives needed
		/// - Adapts to function behavior
		/// - Widely trusted in numerical libraries (scipy, GNU GSL, etc.)
		///
		/// DISADVANTAGES:
		/// - Complex implementation
		/// - Harder to understand than simpler methods
		/// - Slightly more function evaluations than pure methods
		///
		/// COMPARISON TO OTHER METHODS:
		/// - vs Bisection: Much faster, same reliability
		/// - vs Newton: No derivatives, more robust, similar speed
		/// - vs Secant: More robust, comparable speed
		/// - vs Ridders: Similar performance, more widely used
		///
		/// USE CASES:
		/// - Production code where both speed and reliability matter
		/// - General-purpose root finding in numerical libraries
		/// - When function evaluation is not too expensive
		/// - Whenever you're unsure which method to use (default choice)
		///
		/// @param func  Real function implementing IRealFunction interface
		/// @param x1    Left endpoint of bracket
		/// @param x2    Right endpoint of bracket
		/// @param xacc  Absolute accuracy tolerance (typical: 1e-12 to 1e-15)
		/// @return Root estimate
		///
		/// POSTCONDITION:
		/// - |func(root)| at or near machine precision
		/// - Typical iterations: 6-12 for double precision
		/// - Root guaranteed in original bracket
		///
		/// Based on Numerical Recipes §9.3 and Brent (1973)
		/// @see FindRootBrentDetailed(const IRealFunction&, Real, Real, const RootFindingConfig&)
		static inline Real FindRootBrent(const IRealFunction& func, Real x1, Real x2, Real xacc) {
			RootFindingConfig config;
			config.tolerance = xacc;
			config.max_iterations = 0;
			
			auto result = FindRootBrentDetailed(func, x1, x2, config);
			if (!result.converged)
				throw RootFindingError(result.error_message);
			return result.root;
		}

		template<RealFunctionCallable Function>
			requires (!std::derived_from<std::remove_cvref_t<Function>, IRealFunction>)
		static Real FindRootBrent(Function&& func, Real x1, Real x2, Real xacc)
		{
			MML::Detail::RealFunctionCallableAdapter<Function> adapter(func);
			return FindRootBrent(adapter, x1, x2, xacc);
		}

		/// Find root using Brent's method with configurable parameters.
		///
		/// This is the recommended method for general-purpose root finding.
		/// Combines reliability of bisection with speed of inverse quadratic interpolation.
		/// A zero configured iteration limit uses Defaults::BrentMaxSteps; a nonpositive
		/// effective limit returns InvalidInput without evaluating the function.
		///
		/// @param func   Real function implementing IRealFunction interface
		/// @param x1     Left endpoint of bracket
		/// @param x2     Right endpoint of bracket
		/// @param config Configuration parameters (tolerance, max_iterations, etc.)
		/// @return RootFindingResult with root value and convergence diagnostics
		static RootFindingResult FindRootBrentDetailed(const IRealFunction& func, Real x1, Real x2,
											   const RootFindingConfig& userConfig) {
			RootFindingResult result;
			RootFindingResultFinalizer finalizer(result, "Brent");
			const int maxIter = (userConfig.max_iterations > 0) ? userConfig.max_iterations : Defaults::BrentMaxSteps;
			if (!IsValidConfig(userConfig) || !AreValidEndpoints(x1, x2) || maxIter <= 0) {
				result.status = AlgorithmStatus::InvalidInput;
				result.error_message = "Invalid configuration or endpoints in FindRootBrent";
				return result;
			}
			Real a = x1, b = x2, c = x2, d = 0.0, e = 0.0;
			Real fa = Detail::EvaluateFunction(func, a, result.function_evaluations);
			Real fb = Detail::EvaluateFunction(func, b, result.function_evaluations);
			Real fc, p, q, r, s, tol1, xm;

			if (!IsFunctionValueValid(fa) || !IsFunctionValueValid(fb)) {
				result.status = AlgorithmStatus::NumericalInstability;
				result.error_message = "Non-finite function values in FindRootBrent";
				return result;
			}
			const RootFindingConfig config = ScaleFunctionTolerance(userConfig, fa, fb);
			if (AcceptEndpointRoot(result, config, a, fa, b, fb)) return result;
			if (!Detail::HaveOppositeSigns(fa, fb)) {
				result.status = AlgorithmStatus::InvalidInput;
				result.error_message = "Root must be bracketed for Brent method";
				return result;
			}

			fc = fb;

			for (int iter = 0; iter < maxIter; iter++) {
				if ((fb > 0.0 && fc > 0.0) || (fb < 0.0 && fc < 0.0)) {
					c = a;
					fc = fa;
					e = d = b - a;
				}
				if (std::abs(fc) < std::abs(fb)) {
					a = b;
					b = c;
					c = a;
					fa = fb;
					fb = fc;
					fc = fa;
				}

				tol1 = MML::Real(2.0) * Constants::Eps * std::abs(b) + MML::Real(0.5) * EffectiveXTolerance(config, b);   // tol-ok: Brent's published 2*eps*|b| term
				xm = MML::Real(0.5) * (c - b);

				if (config.verbose && config.verboseStream) {
					*config.verboseStream << "Brent iter " << iter << ": x=" << b 
							  << ", f(x)=" << fb << ", xm=" << xm << std::endl;
				}

				if (MeetsConvergence(config, b, std::abs(xm), fb) || fb == 0.0) {
					result.root = b;
					result.function_value = fb;
					result.iterations_used = iter + 1;
					result.converged = true;
					result.achieved_tolerance = std::abs(xm);
					result.x_error = std::abs(xm);
					return result;
				}

				if (std::abs(e) >= tol1 && std::abs(fa) > std::abs(fb)) {
					s = fb / fa;
					if (a == c) {
						p = MML::Real(2.0) * xm * s;
						q = MML::Real(1.0) - s;
					} else {
						q = fa / fc;
						r = fb / fc;
						p = s * (MML::Real(2.0) * xm * q * (q - r) - (b - a) * (r - MML::Real(1.0)));
						q = (q - MML::Real(1.0)) * (r - MML::Real(1.0)) * (s - MML::Real(1.0));
					}
					if (p > 0.0)
						q = -q;
					p = std::abs(p);

					Real min1 = MML::Real(3.0) * xm * q - std::abs(tol1 * q);
					Real min2 = std::abs(e * q);
					if (2.0 * p < (min1 < min2 ? min1 : min2)) {
						e = d;
						d = p / q;
					} else {
						d = xm;
						e = d;
					}
				} else {
					d = xm;
					e = d;
				}

				a = b;
				fa = fb;
				if (std::abs(d) > tol1)
					b += d;
				else
					b += std::copysign(tol1, xm);

				fb = Detail::EvaluateFunction(func, b, result.function_evaluations);

				if (!IsFunctionValueValid(fb)) {
					result.status = AlgorithmStatus::NumericalInstability;
					result.root = b;
					result.function_value = fb;
					result.iterations_used = iter + 1;
					result.error_message = "Non-finite function value in FindRootBrent";
					return result;
				}
			}
			
			result.root = b;
			result.function_value = fb;
			result.iterations_used = maxIter;
			result.achieved_tolerance = std::abs(xm);
			result.x_error = std::abs(xm);
			result.status = AlgorithmStatus::MaxIterationsExceeded;
			result.error_message = "Maximum number of iterations exceeded in FindRootBrent";
			return result;
		}

		template<RealFunctionCallable Function>
			requires (!std::derived_from<std::remove_cvref_t<Function>, IRealFunction>)
		static RootFindingResult FindRootBrentDetailed(Function&& func, Real x1, Real x2,
									   const RootFindingConfig& config)
		{
			MML::Detail::RealFunctionCallableAdapter<Function> adapter(func);
			return FindRootBrentDetailed(adapter, x1, x2, config);
		}

		/*********************************************************************/
		/*****   Deprecated spellings + plain-argument Detailed forms      *****/
		/*********************************************************************/

		/// @deprecated Use FindRootNewtonDetailed() - the result-returning spelling (CONTRACT_POLICY section 11).
		[[deprecated("use FindRootNewtonDetailed()")]]
		static inline RootFindingResult FindRootNewton(const IRealFunction& func, Real x1, Real x2, const RootFindingConfig& config)
		{ return FindRootNewtonDetailed(func, x1, x2, config); }
		template<RealFunctionCallable Function>
			requires (!std::derived_from<std::remove_cvref_t<Function>, IRealFunction>)
		[[deprecated("use FindRootNewtonDetailed()")]]
		static RootFindingResult FindRootNewton(Function&& func, Real x1, Real x2, const RootFindingConfig& config)
		{ MML::Detail::RealFunctionCallableAdapter<Function> adapter(func); return FindRootNewtonDetailed(adapter, x1, x2, config); }

		/// Result-returning form with the plain argument list: tolerance xacc, default iteration budget.
		static inline RootFindingResult FindRootNewtonDetailed(const IRealFunction& func, Real x1, Real x2, Real xacc)
		{ RootFindingConfig config; config.tolerance = xacc; config.max_iterations = 0; return FindRootNewtonDetailed(func, x1, x2, config); }
		template<RealFunctionCallable Function>
			requires (!std::derived_from<std::remove_cvref_t<Function>, IRealFunction>)
		static RootFindingResult FindRootNewtonDetailed(Function&& func, Real x1, Real x2, Real xacc)
		{ MML::Detail::RealFunctionCallableAdapter<Function> adapter(func); return FindRootNewtonDetailed(adapter, x1, x2, xacc); }

		/// @deprecated Use FindRootNewtonDetailed(func, dfunc, x1, x2, config).
		[[deprecated("use FindRootNewtonDetailed()")]]
		static inline RootFindingResult FindRootNewton(const IRealFunction& func, const IRealFunction& dfunc, Real x1, Real x2, const RootFindingConfig& config)
		{ return FindRootNewtonDetailed(func, dfunc, x1, x2, config); }
		/// Analytic-derivative Newton, result-returning form with the plain argument list.
		static inline RootFindingResult FindRootNewtonDetailed(const IRealFunction& func, const IRealFunction& dfunc, Real x1, Real x2, Real xacc)
		{ RootFindingConfig config; config.tolerance = xacc; config.max_iterations = 0; return FindRootNewtonDetailed(func, dfunc, x1, x2, config); }

		/// @deprecated Use FindRootSecantDetailed() - the result-returning spelling (CONTRACT_POLICY section 11).
		[[deprecated("use FindRootSecantDetailed()")]]
		static inline RootFindingResult FindRootSecant(const IRealFunction& func, Real x1, Real x2, const RootFindingConfig& config)
		{ return FindRootSecantDetailed(func, x1, x2, config); }
		template<RealFunctionCallable Function>
			requires (!std::derived_from<std::remove_cvref_t<Function>, IRealFunction>)
		[[deprecated("use FindRootSecantDetailed()")]]
		static RootFindingResult FindRootSecant(Function&& func, Real x1, Real x2, const RootFindingConfig& config)
		{ MML::Detail::RealFunctionCallableAdapter<Function> adapter(func); return FindRootSecantDetailed(adapter, x1, x2, config); }

		/// Result-returning form with the plain argument list: tolerance xacc, default iteration budget.
		static inline RootFindingResult FindRootSecantDetailed(const IRealFunction& func, Real x1, Real x2, Real xacc)
		{ RootFindingConfig config; config.tolerance = xacc; config.max_iterations = 0; return FindRootSecantDetailed(func, x1, x2, config); }
		template<RealFunctionCallable Function>
			requires (!std::derived_from<std::remove_cvref_t<Function>, IRealFunction>)
		static RootFindingResult FindRootSecantDetailed(Function&& func, Real x1, Real x2, Real xacc)
		{ MML::Detail::RealFunctionCallableAdapter<Function> adapter(func); return FindRootSecantDetailed(adapter, x1, x2, xacc); }

		/// @deprecated Use FindRootRiddersDetailed() - the result-returning spelling (CONTRACT_POLICY section 11).
		[[deprecated("use FindRootRiddersDetailed()")]]
		static inline RootFindingResult FindRootRidders(const IRealFunction& func, Real x1, Real x2, const RootFindingConfig& config)
		{ return FindRootRiddersDetailed(func, x1, x2, config); }
		template<RealFunctionCallable Function>
			requires (!std::derived_from<std::remove_cvref_t<Function>, IRealFunction>)
		[[deprecated("use FindRootRiddersDetailed()")]]
		static RootFindingResult FindRootRidders(Function&& func, Real x1, Real x2, const RootFindingConfig& config)
		{ MML::Detail::RealFunctionCallableAdapter<Function> adapter(func); return FindRootRiddersDetailed(adapter, x1, x2, config); }

		/// Result-returning form with the plain argument list: tolerance xacc, default iteration budget.
		static inline RootFindingResult FindRootRiddersDetailed(const IRealFunction& func, Real x1, Real x2, Real xacc)
		{ RootFindingConfig config; config.tolerance = xacc; config.max_iterations = 0; return FindRootRiddersDetailed(func, x1, x2, config); }
		template<RealFunctionCallable Function>
			requires (!std::derived_from<std::remove_cvref_t<Function>, IRealFunction>)
		static RootFindingResult FindRootRiddersDetailed(Function&& func, Real x1, Real x2, Real xacc)
		{ MML::Detail::RealFunctionCallableAdapter<Function> adapter(func); return FindRootRiddersDetailed(adapter, x1, x2, xacc); }

		/// @deprecated Use FindRootBrentDetailed() - the result-returning spelling (CONTRACT_POLICY section 11).
		[[deprecated("use FindRootBrentDetailed()")]]
		static inline RootFindingResult FindRootBrent(const IRealFunction& func, Real x1, Real x2, const RootFindingConfig& config)
		{ return FindRootBrentDetailed(func, x1, x2, config); }
		template<RealFunctionCallable Function>
			requires (!std::derived_from<std::remove_cvref_t<Function>, IRealFunction>)
		[[deprecated("use FindRootBrentDetailed()")]]
		static RootFindingResult FindRootBrent(Function&& func, Real x1, Real x2, const RootFindingConfig& config)
		{ MML::Detail::RealFunctionCallableAdapter<Function> adapter(func); return FindRootBrentDetailed(adapter, x1, x2, config); }

		/// Result-returning form with the plain argument list: tolerance xacc, default iteration budget.
		static inline RootFindingResult FindRootBrentDetailed(const IRealFunction& func, Real x1, Real x2, Real xacc)
		{ RootFindingConfig config; config.tolerance = xacc; config.max_iterations = 0; return FindRootBrentDetailed(func, x1, x2, config); }
		template<RealFunctionCallable Function>
			requires (!std::derived_from<std::remove_cvref_t<Function>, IRealFunction>)
		static RootFindingResult FindRootBrentDetailed(Function&& func, Real x1, Real x2, Real xacc)
		{ MML::Detail::RealFunctionCallableAdapter<Function> adapter(func); return FindRootBrentDetailed(adapter, x1, x2, xacc); }

	} // namespace RootFinding
} // namespace MML

#endif // MML_ROOTFINDING_METHODS_H
