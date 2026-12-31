///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        BVPShootingMethod.h                                                 ///
///  Description: Boundary Value Problem solver using the shooting method             ///
///                                                                                   ///
///  The shooting method converts a two-point boundary value problem into an         ///
///  initial value problem by "shooting" from one boundary and adjusting initial     ///
///  conditions until the other boundary condition is satisfied.                      ///
///                                                                                   ///
///  For a BVP: y'' = f(t, y, y') with y(a) = α and y(b) = β                         ///
///  We solve the IVP: y'' = f(t, y, y') with y(a) = α and y'(a) = s (unknown)       ///
///  Then find s such that y(b) = β using root-finding.                              ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see LICENSE.md)                                         ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_BVP_SHOOTING_METHOD_H
#define MML_BVP_SHOOTING_METHOD_H

#include <mml/MMLBase.h>

#include <mml/base/AlgorithmTypes.h>
#include <mml/interfaces/IODESystem.h>

#include <mml/base/Vector/Vector.h>
#include <mml/base/Matrix/Matrix.h>
#include <mml/base/ODESystemSolution.h>

#include <algorithm>
#include <sstream>
#include <vector>

#include <mml/algorithms/ODESolvers/ODESolverFixedStep.h>
#include <mml/algorithms/ODESolvers/ODEStepCalculators.h>
#include <mml/algorithms/RootFinding.h>

namespace MML {
	///////////////////////////////////////////////////////////////////////////////////////////
	///                         BVP SHOOTING METHOD FAILURE REASONS                          ///
	///////////////////////////////////////////////////////////////////////////////////////////
	/// @brief Enumeration of possible failure reasons for BVP shooting method
	enum class BVPFailureReason {
		None,                      ///< No failure (converged successfully)
		BracketingFailed,          ///< Could not bracket the root
		RootFindingFailed,         ///< Root finding algorithm failed
		MaxIterationsExceeded,     ///< Exceeded maximum Newton iterations
		SingularJacobian,          ///< Jacobian matrix became singular
		IntegrationFailed,         ///< ODE integration failed
		InvalidConfiguration,      ///< Invalid shooting configuration
		NumericalInstability       ///< Numerical instability detected (NaN/Inf)
	};

	/// @brief Convert failure reason to human-readable string
	inline const char* BVPFailureReasonToString(BVPFailureReason reason) {
		switch (reason) {
			case BVPFailureReason::None:                  return "None";
			case BVPFailureReason::BracketingFailed:      return "BracketingFailed";
			case BVPFailureReason::RootFindingFailed:     return "RootFindingFailed";
			case BVPFailureReason::MaxIterationsExceeded: return "MaxIterationsExceeded";
			case BVPFailureReason::SingularJacobian:      return "SingularJacobian";
			case BVPFailureReason::IntegrationFailed:     return "IntegrationFailed";
			case BVPFailureReason::InvalidConfiguration:  return "InvalidConfiguration";
			case BVPFailureReason::NumericalInstability:  return "NumericalInstability";
			default:                                      return "Unknown";
		}
	}

	///////////////////////////////////////////////////////////////////////////////////////////
	///                         BVP SHOOTING METHOD RESULT                                  ///
	///////////////////////////////////////////////////////////////////////////////////////////
	/// @brief Result of a shooting method BVP solve
	///
	/// Contains the solution trajectory, optimal shooting parameter(s),
	/// convergence information, and detailed diagnostics on failure.
	struct BVPShootingResult {
		bool converged = false;		              ///< Did the solver converge?
		BVPFailureReason failureReason = BVPFailureReason::None; ///< Reason for failure (if !converged)
		std::string failureDetails;               ///< Additional failure details/message
		int iterations = 0;			              ///< Number of shooting iterations
		Real residual = NoEstimate;		      ///< Final boundary condition residual, if evaluated
		Vector<Real> shootingParams;              ///< Optimal shooting parameter(s)
		ODESystemSolution solution;	              ///< Full trajectory solution

		// Enhanced diagnostic fields (API Standardization Phase 6)
		std::string algorithm_name;               ///< Name of the algorithm used
		AlgorithmStatus status = AlgorithmStatus::AlgorithmSpecificFailure;  ///< Algorithm termination status
		double elapsed_time_ms = 0;               ///< Execution time in milliseconds

		BVPShootingResult()
			: solution(0.0, 1.0, 2, 100) {} // Default: 2D system, 100 steps
		
		/// @brief Check if result represents a successful solve
		bool success() const { return converged && failureReason == BVPFailureReason::None; }
		
		/// @brief Get human-readable failure description
		std::string getFailureDescription() const {
			if (converged) return "Success";
			std::string desc = BVPFailureReasonToString(failureReason);
			if (!failureDetails.empty()) {
				desc += ": ";
				desc += failureDetails;
			}
			return desc;
		}
	};

	namespace BVPDetail {
		/// Size of a component along a trajectory, and of its boundary value. Boundary residuals are compared
		/// with it: an absolute tolerance accepts any guess when the solution is tiny, and cannot be reached
		/// when it is large. Zero only if the residual is zero too.
		inline Real BoundaryScale(const ODESystemSolution& solution, int component, Real target) {
			Real scale = std::abs(target);
			for (Real value : solution.getXValues(component)) {
				if (!std::isfinite(value)) return std::numeric_limits<Real>::quiet_NaN();
				scale = std::max(scale, std::abs(value));
			}
			return scale;
		}

		inline Real RelativeResidual(Real residual, Real scale) {
			return residual == 0 ? Real(0) : residual / scale;
		}

		/// Whether the end of a trajectory ignores a change of the shooting parameters that changes the rest of it.
		/// Such parameters are not determined by the boundary conditions. A problem without a solution then has
		/// a meaningless one: the trajectory grows until any error at the end is small in comparison.
		inline bool IsUndetermined(const ODESystemSolution& solution, const ODESystemSolution& shifted,
			const std::vector<int>& targets, Real tolerance) {
			// The integration errors and rounding errors at the end also change with the parameters.
			const Real visible = std::max(tolerance, std::sqrt(std::numeric_limits<Real>::epsilon()));
			bool changed = false;
			for (int component : targets) {
				const Vector<Real> first = solution.getXValues(component), second = shifted.getXValues(component);
				if (first.size() != second.size()) return false;
				Real largest = 0;
				for (int i = 0; i < first.size(); ++i) {
					const Real change = std::abs(second[i] - first[i]);
					if (!std::isfinite(change)) return false;
					largest = std::max(largest, change);
				}
				if (std::abs(second[first.size() - 1] - first[first.size() - 1]) > visible * largest) return false;
				changed = changed || largest > 0;
			}
			return changed;
		}

		/// Shift of the parameters for IsUndetermined, in the direction of the initial guess.
		inline constexpr Real DeterminacyShift = Real(0.1);

		inline constexpr const char* UndeterminedMessage =
			"The boundary conditions do not determine the shooting parameters: the end hardly depends on them. "
			"The problem has no solution or infinitely many";

		inline std::string Format(Real value) {
			std::ostringstream stream;
			stream << value;
			return stream.str();
		}
	}

	///////////////////////////////////////////////////////////////////////////////////////////
	///                         SINGLE SHOOTING SOLVER                                      ///
	///////////////////////////////////////////////////////////////////////////////////////////
	/// @brief Solve two-point BVP using single shooting method
	///
	/// ALGORITHM:
	/// Given an n-th order ODE as a first-order system of n equations:
	/// dy/dt = f(t, y), with y ∈ ℝⁿ
	///
	/// Boundary conditions:
	/// - Some components of y(t0) are known (initial boundary)
	/// - Some components of y(t1) are specified (final boundary)
	///
	/// The shooting method:
	/// 1. Guess values for unknown initial conditions
	/// 2. Integrate the IVP from t0 to t1
	/// 3. Compare final state with desired boundary condition
	/// 4. Adjust guess using root-finding (Brent's method for 1D)
	/// 5. Repeat until boundary condition is satisfied
	///
	/// COMMON USE CASE: Second-order ODE
	/// For y'' = f(t, y, y'), we have state [y, y'] = [y0, y1]
	/// - Given y(t0) = α and y(t1) = β
	/// - Shoot with unknown y'(t0) = s
	/// - Find s such that y(t1) = β
	///
	/// @tparam StepCalc ODE step calculator type (default: RK4)
	template<typename StepCalc = RungeKutta4_StepCalculator>
	class BVPShootingSolver {
	private:
		const IODESystem& _system;
		StepCalc _stepCalc;
		int _numSteps;
		Real _tolerance;
		int _maxIterations;

	public:
		/// @brief Construct shooting solver for given ODE system
		///
		/// @param system      ODE system to solve (first-order system form)
		/// @param numSteps    Number of integration steps (more = more accurate)
		/// @param tolerance   Tolerance of the boundary condition, relative to the largest absolute value of
		///                    the target component along the solution
		/// @param maxIter     Positive iteration limit for Brent refinement and each bracketing search
		BVPShootingSolver(const IODESystem& system, int numSteps = 1000, Real tolerance = Precision::BVPTolerance, int maxIter = 100)
			: _system(system)
			, _numSteps(numSteps)
			, _tolerance(tolerance)
			, _maxIterations(maxIter) {}

		/// @brief Solve 1D shooting problem (one unknown initial condition)
		///
		/// This is the most common case: second-order ODE with position BC at both ends.
		///
		/// @param t0                Start time
		/// @param t1                End time
		/// @param knownInitCond     Known initial conditions (partial)
		/// @param shootingIndex     Index of the unknown component to shoot with
		/// @param targetIndex       Index of the component with end boundary condition
		/// @param targetValue       Desired value at t1 for targetIndex component
		/// @param shootGuess1       First guess for shooting parameter
		/// @param shootGuess2       Second guess for shooting parameter (for bracketing)
		/// @return BVPShootingResult with solution and convergence info
		BVPShootingResult solve1D(Real t0, Real t1, const Vector<Real>& knownInitCond, int shootingIndex, int targetIndex, Real targetValue,
								  Real shootGuess1, Real shootGuess2) {
			BVPShootingResult result;
			result.algorithm_name = "BVPShooting";
			const int dimension = _system.getDim();
			if (_maxIterations <= 0 || _numSteps <= 0 || !std::isfinite(_tolerance) || _tolerance <= 0 ||
				!std::isfinite(t0) || !std::isfinite(t1) || !std::isfinite(t1 - t0) || t0 == t1 ||
				knownInitCond.size() != dimension || shootingIndex < 0 || shootingIndex >= dimension ||
				targetIndex < 0 || targetIndex >= dimension || !std::isfinite(targetValue) ||
				!std::isfinite(shootGuess1) || !std::isfinite(shootGuess2) || shootGuess1 == shootGuess2) {
				result.status = AlgorithmStatus::InvalidInput;
				result.failureReason = BVPFailureReason::InvalidConfiguration;
				result.failureDetails = "Shooting requires valid dimensions, finite distinct endpoints/guesses and positive steps, tolerance and budget";
				return result;
			}

			// Create the "defect function" that measures boundary condition error
			// F(s) = y[targetIndex](t1) - targetValue, where s is the shooting parameter.
			// It is divided by the size of that component, which changes neither its sign nor its root. The size
			// is known from the boundary values, unless both are zero or the parameter is one of them.
			const Real boundarySize = std::max(std::abs(targetValue),
				targetIndex == shootingIndex ? Real(0) : std::abs(knownInitCond[targetIndex]));
			auto defectFunc = [&](Real s) -> Real {
				Vector<Real> initCond = knownInitCond;
				initCond[shootingIndex] = s;

				ODESystemFixedStepSolver solver(_system, _stepCalc);
				auto sol = solver.integrate(initCond, t0, t1, _numSteps);

				Vector<Real> finalState = sol.getXValuesAtEnd();
				return BVPDetail::RelativeResidual(finalState[targetIndex] - targetValue, boundarySize > 0
					? boundarySize : BVPDetail::BoundaryScale(sol, targetIndex, targetValue));
			};

			RealFunctionFromStdFunc F(defectFunc);

			try {
				// Try to bracket the root
				Real a = shootGuess1, b = shootGuess2;
				bool bracketed = RootFinding::BracketRoot(F, a, b, std::min(50, _maxIterations));

				if (!bracketed) {
					// If bracketing fails, try wider search
					a = shootGuess1 - 10 * std::abs(shootGuess2 - shootGuess1);
					b = shootGuess2 + 10 * std::abs(shootGuess2 - shootGuess1);
					bracketed = RootFinding::BracketRoot(F, a, b, std::min(100, _maxIterations));
				}

				if (!bracketed) {
					result.converged = false;
					result.failureReason = BVPFailureReason::BracketingFailed;
					result.failureDetails = "Could not bracket root with initial guesses [" + 
						std::to_string(shootGuess1) + ", " + std::to_string(shootGuess2) + 
						"] even after expanding range";
					return result;
				}

				// Use Brent's method to find the root
				RootFinding::RootFindingConfig rootConfig;
				rootConfig.f_tolerance = _tolerance;
				rootConfig.max_iterations = _maxIterations;
				// The boundary condition decides; the parameter is only limited by rounding.
				rootConfig.x_tolerance = Precision::FewRoundingErrors * std::max(std::abs(a), std::abs(b));
				auto root = RootFinding::FindRootBrentDetailed(F, a, b, rootConfig);
				result.iterations = root.iterations_used;
				// A parameter far smaller than its bracket can be resolved further.
				while (root.status == AlgorithmStatus::Success && std::abs(root.function_value) > _tolerance &&
					result.iterations < _maxIterations) {
					const Real finer = Precision::FewRoundingErrors * (root.root != 0 ? std::abs(root.root) : rootConfig.x_tolerance);
					if (finer >= rootConfig.x_tolerance / 2) break;
					rootConfig.x_tolerance = finer;
					rootConfig.max_iterations = _maxIterations - result.iterations;
					root = RootFinding::FindRootBrentDetailed(F, a, b, rootConfig);
					result.iterations += root.iterations_used;
				}
				if (root.status != AlgorithmStatus::Success && root.status != AlgorithmStatus::MaxIterationsExceeded) {
					result.status = root.status;
					result.failureReason = BVPFailureReason::RootFindingFailed;
					result.failureDetails = root.error_message;
					return result;
				}
				Real shootingParam = root.root;

				// Compute final solution with optimal shooting parameter
				Vector<Real> initCond = knownInitCond;
				initCond[shootingIndex] = shootingParam;

				ODESystemFixedStepSolver solver(_system, _stepCalc);
				result.solution = solver.integrate(initCond, t0, t1, _numSteps);

				result.shootingParams = Vector<Real>(1);
				result.shootingParams[0] = shootingParam;

				Vector<Real> finalState = result.solution.getXValuesAtEnd();
				result.residual = std::abs(finalState[targetIndex] - targetValue);
				result.converged = BVPDetail::RelativeResidual(result.residual,
					BVPDetail::BoundaryScale(result.solution, targetIndex, targetValue)) <= _tolerance;
				if (result.converged) {
					const Real guess = std::abs(shootGuess1 - shootingParam) > std::abs(shootGuess2 - shootingParam)
						? shootGuess1 : shootGuess2;
					initCond[shootingIndex] += BVPDetail::DeterminacyShift * (guess - shootingParam);
					result.converged = !BVPDetail::IsUndetermined(result.solution,
						solver.integrate(initCond, t0, t1, _numSteps), {targetIndex}, _tolerance);
				}
				if (result.converged) {
					result.status = AlgorithmStatus::Success;
					result.failureReason = BVPFailureReason::None;
				} else if (!std::isfinite(result.residual)) {
					result.status = AlgorithmStatus::NumericalInstability;
					result.failureReason = BVPFailureReason::NumericalInstability;
					result.failureDetails = "Non-finite final boundary residual";
				} else if (BVPDetail::RelativeResidual(result.residual,
					BVPDetail::BoundaryScale(result.solution, targetIndex, targetValue)) <= _tolerance) {
					result.status = AlgorithmStatus::ToleranceUnachievable;
					result.failureReason = BVPFailureReason::RootFindingFailed;
					result.failureDetails = BVPDetail::UndeterminedMessage;
				} else if (root.status == AlgorithmStatus::MaxIterationsExceeded) {
					result.status = AlgorithmStatus::MaxIterationsExceeded;
					result.failureReason = BVPFailureReason::MaxIterationsExceeded;
					result.failureDetails = root.error_message;
				} else {
					result.status = AlgorithmStatus::ToleranceUnachievable;
					result.failureReason = BVPFailureReason::RootFindingFailed;
					result.failureDetails = "Root parameter tolerance met but boundary residual exceeds tolerance";
				}
			} catch (const RootFindingError& e) {
				result.failureReason = BVPFailureReason::RootFindingFailed;
				result.failureDetails = e.what();
			} catch (const ODESolverError& e) {
				result.failureReason = BVPFailureReason::IntegrationFailed;
				result.failureDetails = e.what();
			}

			return result;
		}

		/// @brief Convenience method for common case: y(t0)=y0, y(t1)=y1, find y'(t0)
		///
		/// For second-order ODE converted to first-order system:
		/// state = [y, y'] = [position, velocity]
		///
		/// @param t0           Start time
		/// @param t1           End time
		/// @param y0           Value of y at t0 (position at start)
		/// @param y1           Value of y at t1 (position at end)
		/// @param velocityGuess1  First guess for initial velocity
		/// @param velocityGuess2  Second guess for initial velocity
		/// @return BVPShootingResult
		BVPShootingResult solvePositionBVP(Real t0, Real t1, Real y0, Real y1, Real velocityGuess1, Real velocityGuess2) {
			Vector<Real> initCond(2);
			initCond[0] = y0; // Known position at t0
			initCond[1] = 0;  // Placeholder for velocity (shooting parameter)

			return solve1D(t0, t1, initCond,
						   1,  // Shooting index: velocity (y')
						   0,  // Target index: position (y)
						   y1, // Target value at t1
						   velocityGuess1, velocityGuess2);
		}
	};

	///////////////////////////////////////////////////////////////////////////////////////////
	///                    N-DIMENSIONAL SHOOTING SOLVER                                   ///
	///////////////////////////////////////////////////////////////////////////////////////////

	///////////////////////////////////////////////////////////////////////////
	///                       BVPSolverConfig                               ///
	///////////////////////////////////////////////////////////////////////////
	/// @brief Configuration for BVP solver algorithm parameters
	///
	/// Standardized config object following API Standardization Phase 6 pattern.
	struct BVPSolverConfig {
		Real tolerance = Precision::BVPTolerance;          ///< Convergence tolerance, relative to the size of the target components
		int max_iterations = 50;         ///< Maximum Newton iterations
		int num_integration_steps = 1000; ///< Number of ODE integration steps
		Real jacobian_delta = Precision::JacobianDelta;      ///< Relative change for the numerical Jacobian
		bool verbose = false;            ///< Enable verbose output

		/// Default constructor
		BVPSolverConfig() = default;

		/// Constructor with tolerance
		BVPSolverConfig(Real tol, int max_iter = 50)
			: tolerance(tol)
			, max_iterations(max_iter) {}

		/// Factory: High precision configuration
		static BVPSolverConfig HighPrecision() {
			BVPSolverConfig cfg;
			cfg.tolerance = Precision::RoundoffZeroThreshold;
			cfg.max_iterations = 100;
			cfg.num_integration_steps = 5000;
			cfg.jacobian_delta = Precision::EqualityTolerance;
			return cfg;
		}

		/// Factory: Fast configuration
		static BVPSolverConfig Fast() {
			BVPSolverConfig cfg;
			cfg.tolerance = Precision::LooseTolerance;
			cfg.max_iterations = 20;
			cfg.num_integration_steps = 200;
			return cfg;
		}
	};

	/// @brief Configuration for N-dimensional shooting method
	///
	/// Specifies which initial conditions are unknown (shooting parameters)
	/// and which final conditions are targets (boundary conditions at t1).
	///
	/// EXAMPLE: Third-order ODE y''' = f(t, y, y', y'')
	/// State: [y, y', y''] with indices [0, 1, 2]
	/// If we know y(t0), y(t1), y'(t1), we shoot with y'(t0) and y''(t0):
	/// unknownIndices = {1, 2}      // y'(t0) and y''(t0) are unknown
	/// targetIndices  = {0, 1}      // y(t1) and y'(t1) are targets
	struct ShootingConfig {
		std::vector<int> unknownIndices;  ///< Indices of unknown initial conditions
		std::vector<Real> unknownGuesses; ///< Initial guesses for unknowns
		std::vector<int> targetIndices;	  ///< Indices of target final conditions
		std::vector<Real> targetValues;	  ///< Desired values at t1
		/// Number of shooting parameters (must equal number of targets)
		int numParams() const { return static_cast<int>(unknownIndices.size()); }

		/// Validate configuration
		bool isValid() const {
			return unknownIndices.size() == targetIndices.size() && unknownIndices.size() == unknownGuesses.size() &&
				   unknownIndices.size() == targetValues.size() && !unknownIndices.empty();
		}
	};

	/// @brief Result of N-dimensional shooting method
	struct ShootingResultND {
		bool converged = false;		              ///< Did the solver converge?
		BVPFailureReason failureReason = BVPFailureReason::None; ///< Reason for failure (if !converged)
		std::string failureDetails;               ///< Additional failure details/message
		int iterations = 0;			              ///< Number of Newton iterations
		Real residualNorm = NoEstimate;	          ///< Final ||F(s)||₂, if evaluated
		Vector<Real> shootingParams;              ///< Optimal shooting parameters
		Vector<Real> residuals;		              ///< Final residual vector
		ODESystemSolution solution;	              ///< Full trajectory

		// Enhanced diagnostic fields (API Standardization Phase 6)
		std::string algorithm_name;               ///< Name of the algorithm used
		AlgorithmStatus status = AlgorithmStatus::AlgorithmSpecificFailure;  ///< Algorithm termination status
		double elapsed_time_ms = 0;               ///< Execution time in milliseconds

		ShootingResultND()
			: solution(0.0, 1.0, 2, 100) {}
		
		/// @brief Check if result represents a successful solve
		bool success() const { return converged && failureReason == BVPFailureReason::None; }
		
		/// @brief Get human-readable failure description
		std::string getFailureDescription() const {
			if (converged) return "Success";
			std::string desc = BVPFailureReasonToString(failureReason);
			if (!failureDetails.empty()) {
				desc += ": ";
				desc += failureDetails;
			}
			return desc;
		}
	};

	/// @brief N-dimensional shooting method solver
	///
	/// Solves BVPs with multiple unknown initial conditions using
	/// Newton-Raphson iteration with numerical Jacobian.
	///
	/// ALGORITHM:
	/// Given: dy/dt = f(t,y), some y_i(t0) known, some y_j(t1) specified
	///
	/// 1. Form shooting parameter vector s = [y_k(t0) for k in unknownIndices]
	/// 2. Define defect F(s) = [y_j(t1;s) - target_j for j in targetIndices]
	/// 3. Solve F(s) = 0 using Newton-Raphson:
	/// - Compute Jacobian J_ij = ∂F_i/∂s_j numerically
	/// - Update: s_{n+1} = s_n - J^{-1} F(s_n)
	/// 4. Iterate until ||F(s)|| <= tolerance, each component relative to its largest absolute value
	///    along the solution
	///
	/// @tparam StepCalc ODE step calculator type
	template<typename StepCalc = RungeKutta4_StepCalculator>
	class BVPShootingSolverND {
	private:
		const IODESystem& _system;
		StepCalc _stepCalc;
		int _numSteps;
		Real _tolerance;
		int _maxIterations;
		Real _jacobianDelta; ///< Step size for numerical Jacobian

	public:
		/// @brief Construct N-dimensional shooting solver
		///
		/// @param system        ODE system
		/// @param numSteps      Integration steps
		/// @param tolerance     Convergence tolerance for ||F(s)||, each component relative to its largest
		///                      absolute value along the solution
		/// @param maxIter       Maximum Newton iterations
		/// @param jacobianDelta Relative step of a parameter for numerical derivatives. It is adapted when it
		///                      changes the final state far less or far more than by this fraction
		BVPShootingSolverND(const IODESystem& system, int numSteps = 1000, Real tolerance = Precision::BVPTolerance, int maxIter = 50,
							Real jacobianDelta = Precision::JacobianDelta)
			: _system(system)
			, _numSteps(numSteps)
			, _tolerance(tolerance)
			, _maxIterations(maxIter)
			, _jacobianDelta(jacobianDelta) {}

		/// @brief Construct with standardized config (Phase 6 API)
		/// @param system ODE system to solve
		/// @param config Solver configuration
		BVPShootingSolverND(const IODESystem& system, const BVPSolverConfig& config)
			: _system(system)
			, _numSteps(config.num_integration_steps)
			, _tolerance(config.tolerance)
			, _maxIterations(config.max_iterations)
			, _jacobianDelta(config.jacobian_delta) {}

		/// @brief Solve BVP with given configuration
		/// @param t0           Start time
		/// @param t1           End time
		/// @param knownInitCond Vector with known initial conditions
		/// (values at unknownIndices will be overwritten)
		/// @param config       Shooting configuration
		/// @return ShootingResultND
		ShootingResultND solve(Real t0, Real t1, const Vector<Real>& knownInitCond, const ShootingConfig& config) {
			ShootingResultND result;
			result.algorithm_name = "BVPShootingND";

			if (!config.isValid() || _maxIterations < 0 || _numSteps <= 0 ||
				!std::isfinite(_tolerance) || _tolerance <= 0 ||
				!std::isfinite(_jacobianDelta) || _jacobianDelta <= 0 ||
				!std::isfinite(t0) || !std::isfinite(t1) || !std::isfinite(t1 - t0) || t0 == t1 ||
				knownInitCond.size() != _system.getDim()) {
				result.converged = false;
				result.status = AlgorithmStatus::InvalidInput;
				result.failureReason = BVPFailureReason::InvalidConfiguration;
				result.failureDetails = "Shooting requires matching nonzero parameter arrays, valid dimensions, finite distinct endpoints, "
					"positive steps/tolerance/Jacobian delta and a nonnegative correction budget";
				return result;
			}

			int n = config.numParams();
			for (int i = 0; i < n; ++i) {
				if (config.unknownIndices[i] < 0 || config.unknownIndices[i] >= _system.getDim() ||
					config.targetIndices[i] < 0 || config.targetIndices[i] >= _system.getDim() ||
					!std::isfinite(config.unknownGuesses[i]) || !std::isfinite(config.targetValues[i])) {
					result.status = AlgorithmStatus::InvalidInput;
					result.failureReason = BVPFailureReason::InvalidConfiguration;
					result.failureDetails = "Invalid shooting parameter index, guess or target";
					return result;
				}
			}

			// Initialize shooting parameters from guesses
			Vector<Real> s(n);
			for (int i = 0; i < n; ++i)
				s[i] = config.unknownGuesses[i];

			// Defect function: computes F(s) = final_state[targets] - target_values
			Vector<Real> scale(n);	// of the last computed defect
			auto computeDefect = [&](const Vector<Real>& params) -> Vector<Real> {
				Vector<Real> initCond = knownInitCond;
				for (int i = 0; i < n; ++i)
					initCond[config.unknownIndices[i]] = params[i];

				ODESystemFixedStepSolver solver(_system, _stepCalc);
				auto sol = solver.integrate(initCond, t0, t1, _numSteps);
				Vector<Real> finalState = sol.getXValuesAtEnd();

				Vector<Real> F(n);
				for (int i = 0; i < n; ++i) {
					F[i] = finalState[config.targetIndices[i]] - config.targetValues[i];
					scale[i] = BVPDetail::BoundaryScale(sol, config.targetIndices[i], config.targetValues[i]);
				}

				return F;
			};
			auto relativeNorm = [&](const Vector<Real>& defect) {
				Vector<Real> relative(n);
				for (int i = 0; i < n; ++i)
					relative[i] = BVPDetail::RelativeResidual(defect[i], scale[i]);
				return relative.NormL2();
			};

			// Newton-Raphson iteration
			Vector<Real> F = computeDefect(s);
			Real residualNorm = F.NormL2(), relativeResidual = relativeNorm(F);

			for (int iter = 0; ; ++iter) {

				if (relativeResidual <= _tolerance) {
					result.converged = true;
					result.status = AlgorithmStatus::Success;
					result.failureReason = BVPFailureReason::None;
					break;
				}
				
				// Check for numerical instability
				if (!std::isfinite(residualNorm)) {
					result.converged = false;
					result.status = AlgorithmStatus::NumericalInstability;
					result.failureReason = BVPFailureReason::NumericalInstability;
					result.failureDetails = "Residual norm became NaN/Inf at iteration " + 
						std::to_string(iter);
					break;
				}
				if (iter >= _maxIterations)
					break;
				result.iterations = iter + 1;

				// Compute Jacobian numerically: J_ij = ∂F_i/∂s_j
				Matrix<Real> J(n, n);
				const Vector<Real> currentScale = scale;
				for (int j = 0; j < n; ++j) {
					Real step = _jacobianDelta * std::max(Real(1), std::abs(s[j]));
					Vector<Real> s_plus = s, F_plus;
					Real delta = 0;
					// The units of the parameter are not known. A step that changes the final state by less
					// than its rounding errors, or by much more than intended, is adapted.
					for (int attempt = 0; ; ++attempt) {
						s_plus[j] = s[j] + step;
						delta = s_plus[j] - s[j];
						F_plus = computeDefect(s_plus);
						Real change = 0;
						for (int i = 0; i < n; ++i)
							change = std::max(change, BVPDetail::RelativeResidual(std::abs(F_plus[i] - F[i]),
								currentScale[i] > 0 ? currentScale[i] : scale[i]));
						if (!IsFinite(F_plus)) change = std::numeric_limits<Real>::infinity();
						if (attempt >= 4 || (change >= _jacobianDelta / 30 && change <= _jacobianDelta * 1000)) break;
						const Real factor = std::isfinite(change) ? _jacobianDelta / std::max(change, std::numeric_limits<Real>::epsilon())
							: _jacobianDelta;
						const Real adapted = std::max(step * factor, Precision::FewRoundingErrors * std::abs(s[j]));
						if (!std::isfinite(adapted) || adapted == step) break;
						step = adapted;
					}

					for (int i = 0; i < n; ++i)
						J(i, j) = (F_plus[i] - F[i]) / delta;
				}

				// Solve J * delta_s = -F for delta_s
				// Using simple Gaussian elimination for small systems
				auto linearResult = solveLinearSystem(J, F * (-1.0));
				
				if (!linearResult.success) {
					result.converged = false;
					result.status = AlgorithmStatus::SingularMatrix;
					result.failureReason = BVPFailureReason::SingularJacobian;
					result.failureDetails = linearResult.errorMessage;
					break;
				}

				// Update shooting parameters
				s = s + linearResult.solution;

				// Recompute defect
				F = computeDefect(s);
				residualNorm = F.NormL2();
				relativeResidual = relativeNorm(F);
			}
			
			// Check if we exceeded max iterations without converging
			if (!result.converged && result.failureReason == BVPFailureReason::None) {
				result.status = AlgorithmStatus::MaxIterationsExceeded;
				result.failureReason = BVPFailureReason::MaxIterationsExceeded;
				result.failureDetails = "Did not converge within " + std::to_string(_maxIterations) + 
					" iterations. Final residual norm: " + BVPDetail::Format(residualNorm) +
					", relative to the solution: " + BVPDetail::Format(relativeResidual) +
					" (tolerance: " + BVPDetail::Format(_tolerance) + ")";
			}

			// Store results
			result.shootingParams = s;
			result.residuals = F;
			result.residualNorm = residualNorm;

			// Compute final solution (even for failed solves, provide best-effort trajectory)
			Vector<Real> initCond = knownInitCond;
			for (int i = 0; i < n; ++i)
				initCond[config.unknownIndices[i]] = s[i];

			ODESystemFixedStepSolver solver(_system, _stepCalc);
			result.solution = solver.integrate(initCond, t0, t1, _numSteps);

			if (result.converged && result.iterations > 0) {
				for (int i = 0; i < n; ++i)
					initCond[config.unknownIndices[i]] += BVPDetail::DeterminacyShift * (config.unknownGuesses[i] - s[i]);
				if (BVPDetail::IsUndetermined(result.solution, solver.integrate(initCond, t0, t1, _numSteps),
					config.targetIndices, _tolerance)) {
					result.converged = false;
					result.status = AlgorithmStatus::ToleranceUnachievable;
					result.failureReason = BVPFailureReason::SingularJacobian;
					result.failureDetails = BVPDetail::UndeterminedMessage;
				}
			}

			return result;
		}

	private:
		static bool IsFinite(const Vector<Real>& values) {
			return std::all_of(values.begin(), values.end(), [](Real value) { return std::isfinite(value); });
		}

		/// @brief Result of linear system solve
		struct LinearSolveResult {
			bool success = false;      ///< Was the solve successful?
			Vector<Real> solution;     ///< Solution vector (valid only if success)
			std::string errorMessage;  ///< Error message if !success
		};

		/// @brief Solve small linear system Ax = b using Gaussian elimination
		/// @return LinearSolveResult with success flag and solution or error message
		LinearSolveResult solveLinearSystem(const Matrix<Real>& A, const Vector<Real>& b) {
			LinearSolveResult result;
			int n = b.size();
			Matrix<Real> Aug(n, n + 1);

			// Build augmented matrix [A|b]
			for (int i = 0; i < n; ++i) {
				for (int j = 0; j < n; ++j)
					Aug(i, j) = A(i, j);
				Aug(i, n) = b[i];
			}
			// Each parameter has its own units, so a pivot is compared with the largest entry of its column
			Vector<Real> columnScale(n);
			for (int j = 0; j < n; ++j)
				for (int i = 0; i < n; ++i)
					columnScale[j] = std::max(columnScale[j], std::abs(A(i, j)));

			// Forward elimination with partial pivoting
			for (int k = 0; k < n; ++k) {
				// Find pivot
				int maxRow = k;
				Real maxVal = std::abs(Aug(k, k));
				for (int i = k + 1; i < n; ++i) {
					if (std::abs(Aug(i, k)) > maxVal) {
						maxVal = std::abs(Aug(i, k));
						maxRow = i;
					}
				}

				// Swap rows
				if (maxRow != k) {
					for (int j = k; j <= n; ++j)
						std::swap(Aug(k, j), Aug(maxRow, j));
				}

				// Check for singularity
				if (!(std::abs(Aug(k, k)) > Precision::NumericalZeroThreshold * columnScale[k])) {
					result.success = false;
					result.errorMessage = "Jacobian matrix is singular at row " + std::to_string(k) + 
						" (pivot = " + std::to_string(Aug(k, k)) + ")";
					return result;
				}

				// Eliminate below
				for (int i = k + 1; i < n; ++i) {
					Real factor = Aug(i, k) / Aug(k, k);
					for (int j = k; j <= n; ++j)
						Aug(i, j) -= factor * Aug(k, j);
				}
			}

			// Back substitution
			Vector<Real> x(n);
			for (int i = n - 1; i >= 0; --i) {
				x[i] = Aug(i, n);
				for (int j = i + 1; j < n; ++j)
					x[i] -= Aug(i, j) * x[j];
				x[i] /= Aug(i, i);
				
				// Check for NaN/Inf
				if (!std::isfinite(x[i])) {
					result.success = false;
					result.errorMessage = "Numerical instability during back substitution at index " + 
						std::to_string(i);
					return result;
				}
			}

			result.success = true;
			result.solution = x;
			return result;
		}
	};

} // namespace MML

#endif // MML_BVP_SHOOTING_METHOD_H
