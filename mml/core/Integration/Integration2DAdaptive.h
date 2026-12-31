///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        Integration2DAdaptive.h                                             ///
///  Description: Adaptive 2D numerical integration with error-driven refinement      ///
///               of the cells that contribute most to the error                      ///
///                                                                                   ///
///  Features:    - Adaptive 2D integration with local error estimation               ///
///               - Cells are halved only along the axes that cause the error         ///
///               - Gauss-Kronrod embedded rules for reliable error bounds            ///
///                                                                                   ///
///  Usage:       auto r = IntegrateAdaptive2DCore(f, x1, x2, y1, y2, 1e-8);              ///
///               if (r.converged) std::cout << r.value << " ± " << r.error_estimate; ///
///                                                                                   ///
///  Algorithm:   1. Apply GK rule to entire domain → estimate + error                ///
///               2. If the total error meets the tolerance, stop                     ///
///               3. Else halve the worst cell along the axes with large error        ///
///               4. Apply the rule to the new cells and repeat from 2                ///
///                                                                                   ///
///  References:  [PSWDK83] Piessens et al., QUADPACK, Springer 1983                  ///
///               [NR3] Press et al., Numerical Recipes 3rd ed., Ch. 4                ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see LICENSE.md)                                        ///
///                                                                                   ///
///////////////////////////////////////////////////////////////////////////////////////////
#ifndef MML_INTEGRATION_2D_ADAPTIVE_H
#define MML_INTEGRATION_2D_ADAPTIVE_H

#include <functional>
#include <algorithm>
#include <cmath>

#include <mml/MMLBase.h>
#include <mml/core/Integration/GaussKronrod.h>
#include <mml/core/Integration/IntegrationBase.h>

namespace MML
{
namespace Integration
{

///////////////////////////////////////////////////////////////////////////
///                    RESULT STRUCTURE                                 ///
///////////////////////////////////////////////////////////////////////////

/// @brief Result of adaptive 2D integration
/// 
/// Contains the integral estimate, error bound, and diagnostic information
/// about the subdivision process.
///
/// @par Example:
/// @code
/// auto result = IntegrateAdaptive2DCore(f, 0, 1, 0, 1, 1e-8);
/// if (result.converged) {
///     std::cout << "Integral = " << result.value 
///               << " ± " << result.error_estimate << "\n";
///     std::cout << "Used " << result.function_evaluations << " evaluations\n";
/// }
/// @endcode
struct AdaptiveResult2D : public IntegrationResult
{
    // value, error_estimate, function_evaluations, converged, status come from IntegrationResult
    int cells_subdivided = 0;     ///< Number of cell subdivisions performed
    int max_depth_reached = 0;    ///< Maximum subdivision depth reached

    /// @brief Default constructor
    AdaptiveResult2D(Real val = 0.0, Real err = 0.0, int evals = 0, 
                     int cells = 0, int depth = 0, bool conv = false)
        : IntegrationResult(val, err, depth, conv, /*error_estimated*/ true)
        , cells_subdivided(cells)
        , max_depth_reached(depth)
    {
        function_evaluations = evals;
        algorithm_name = "IntegrateAdaptive2D";
    }

    /// @brief Combine two results (for accumulating from child cells)
    AdaptiveResult2D& operator+=(const AdaptiveResult2D& other) {
        const bool identity = function_evaluations == 0 && cells_subdivided == 0 && value == 0 && error_estimate == 0;
        value += other.value;
        error_estimate += other.error_estimate;
        function_evaluations += other.function_evaluations;
        cells_subdivided += other.cells_subdivided;
        max_depth_reached = std::max(max_depth_reached, other.max_depth_reached);
        iterations = max_depth_reached;
        converged = (identity || converged) && other.converged;
        status = converged ? AlgorithmStatus::Success : AlgorithmStatus::MaxIterationsExceeded;
        return *this;
    }

    /// @brief Add two results
    friend AdaptiveResult2D operator+(AdaptiveResult2D lhs, const AdaptiveResult2D& rhs) {
        lhs += rhs;
        return lhs;
    }
};

///////////////////////////////////////////////////////////////////////////
///                    CONFIGURATION STRUCTURE                          ///
///////////////////////////////////////////////////////////////////////////

/// @brief Configuration for adaptive 2D integration
struct AdaptiveConfig2D
{
    Real tol_abs = PrecisionValues<Real>::IntegrationTolerance;  ///< Absolute error tolerance
    Real tol_rel = PrecisionValues<Real>::IntegrationTolerance;  ///< Relative error tolerance
    int max_depth = Precision::IntegrationMaxDepth;          ///< Maximum subdivision depth
    int max_evaluations = 1000000; ///< Maximum function evaluations budget
    GKRule rule = GKRule::GK15;  ///< Gauss-Kronrod rule to use

    AdaptiveConfig2D& absoluteTolerance(Real tol) { tol_abs = tol; return *this; }
    AdaptiveConfig2D& relativeTolerance(Real tol) { tol_rel = tol; return *this; }
    AdaptiveConfig2D& maxDepth(int d) { max_depth = d; return *this; }
    AdaptiveConfig2D& maxEvaluations(int n) { max_evaluations = n; return *this; }
    AdaptiveConfig2D& gkRule(GKRule r) { rule = r; return *this; }
};

///////////////////////////////////////////////////////////////////////////
///                    2D ADAPTIVE INTEGRATION                          ///
///////////////////////////////////////////////////////////////////////////

template<class Func>
static void RunAdaptive2D(Func& function, Real x1, Real x2, Real y1, Real y2,
    Real absolute, Real relative, int depth, int budget, GKRule rule, AdaptiveResult2D& result, bool checkFinite = true) {
    if (rule != GKRule::GK15)
        throw NotImplementedError("IntegrateAdaptive2D: only GKRule::GK15 is implemented");
    auto sample = [&](Real x, Real y) {
        return IntegrationDetail::Sample(function, result.function_evaluations, checkFinite, x, y);
    };
    Detail::IntegrateBoxAdaptive<2>(sample, {{{x1, x2}, {y1, y2}}}, absolute, relative, depth, budget, result);
}

/// @brief Compatibility entry for adaptive 2D integration using global frontier refinement
/// @param f Function f(x,y) -> Real
/// @param x1,x2,y1,y2 Cell bounds
/// @param total_area Legacy parameter; the requested domain now has one global error target
/// @param tol_abs Absolute tolerance
/// @param tol_rel Relative tolerance
/// @param depth Current recursion depth
/// @param max_depth Maximum allowed depth
/// @param evals_remaining Budget for function evaluations
template<typename Func>
static AdaptiveResult2D IntegrateAdaptive2D_Recursive(
    Func f, 
    Real x1, Real x2, Real y1, Real y2,
    Real total_area,
    Real tol_abs, Real tol_rel,
    int depth, int max_depth,
    int& evals_remaining)
{
    AdaptiveResult2D result;
    RunAdaptive2D(f, x1, x2, y1, y2, tol_abs, tol_rel, max_depth - depth, evals_remaining, GKRule::GK15, result);
    evals_remaining -= result.function_evaluations;
    result.max_depth_reached += depth;
    result.iterations = result.max_depth_reached;
    return result;
}

/// @brief Adaptive 2D integration over rectangular domain using adaptive subdivision
/// 
/// Computes ∬_R f(x,y) dx dy over rectangle R = [x1,x2] × [y1,y2] using
/// adaptive refinement. The cell with the largest error is subdivided until the
/// total error meets the tolerance or a resource limit is reached. Reversed bounds
/// change the sign of the integral, as in one dimension.
///
/// @tparam Func Callable with signature Real(Real x, Real y)
/// @param f Function to integrate
/// @param x1,x2 X-integration bounds
/// @param y1,y2 Y-integration bounds  
/// @param tolerance Requested absolute accuracy
/// @param max_depth Maximum subdivision depth (default: Precision::IntegrationMaxDepth)
/// @param max_evals Maximum function evaluations budget (default: 1000000)
/// @return AdaptiveResult2D with integral value, error estimate, and diagnostics
///
/// @par Algorithm:
/// 1. Apply tensor-product Gauss-Kronrod rule to the cell
/// 2. Stop when the errors of all cells together meet the tolerance
/// 3. Otherwise halve the cell with the largest error, along the axes that cause it,
///    and repeat from 1 for its parts
///
/// @par Example:
/// @code
/// // Integrate x*y over unit square
/// auto result = IntegrateAdaptive2DCore(
///     [](Real x, Real y) { return x * y; },
///     0.0, 1.0, 0.0, 1.0, 1e-10
/// );
/// std::cout << result.value << " (should be 0.25)\n";
/// 
/// // Peak function - adaptive shines here
/// auto peak = IntegrateAdaptive2DCore(
///     [](Real x, Real y) { return std::exp(-100*((x-0.5)*(x-0.5) + (y-0.5)*(y-0.5))); },
///     0.0, 1.0, 0.0, 1.0, 1e-8
/// );
/// std::cout << "Peak integral: " << peak.value << ", evals: " << peak.function_evaluations << "\n";
/// @endcode
template<typename Func>
static AdaptiveResult2D IntegrateAdaptive2DCore(
    Func f,
    Real x1, Real x2,
    Real y1, Real y2,
    Real tolerance = PrecisionValues<Real>::IntegrationTolerance,
    int max_depth = Precision::IntegrationMaxDepth,
    int max_evals = 1000000)
{
    AdaptiveResult2D result;
    RunAdaptive2D(f, x1, x2, y1, y2, tolerance, tolerance, max_depth, max_evals, GKRule::GK15, result);
    return result;
}

/// Result-returning variant with the plain argument list (RESULT_POLICY §4).
template<typename Func>
static auto IntegrateAdaptive2DDetailed(Func f, Real x1, Real x2, Real y1, Real y2, Real tolerance, int max_depth = Precision::IntegrationMaxDepth, int max_evals = 1000000)
{
	auto r = IntegrateAdaptive2DCore(f, x1, x2, y1, y2, tolerance, max_depth, max_evals);
	r.algorithm_name = "IntegrateAdaptive2D";
	return r;
}

template<typename Func>
static Real IntegrateAdaptive2D(
    Func f,
    Real x1, Real x2,
    Real y1, Real y2,
    Real tolerance = PrecisionValues<Real>::IntegrationTolerance,
    int max_depth = Precision::IntegrationMaxDepth,
    int max_evals = 1000000)
{
	return IntegrateAdaptive2DCore(f, x1, x2, y1, y2, tolerance, max_depth, max_evals).ValueOrThrow("IntegrateAdaptive2D");
}

/// @brief Adaptive 2D integration with configuration object
/// 
/// Provides full control over integration parameters including
/// separate absolute/relative tolerances and choice of GK rule.
///
/// @param f Function to integrate
/// @param x1,x2,y1,y2 Integration bounds
/// @param config Configuration object with tolerances, limits, and rule selection
/// @return AdaptiveResult2D with integral value, error estimate, and diagnostics
template<typename Func>
static AdaptiveResult2D IntegrateAdaptive2DCore(
    Func f,
    Real x1, Real x2,
    Real y1, Real y2,
    const AdaptiveConfig2D& config)
{
    AdaptiveResult2D result;
    RunAdaptive2D(f, x1, x2, y1, y2, config.tol_abs, config.tol_rel, config.max_depth, config.max_evaluations, config.rule, result);
    return result;
}

template<typename Func>
static Real IntegrateAdaptive2D(
    Func f,
    Real x1, Real x2,
    Real y1, Real y2,
    const AdaptiveConfig2D& config)
{
	return IntegrateAdaptive2DCore(f, x1, x2, y1, y2, config).ValueOrThrow("IntegrateAdaptive2D");
}

/**************************************************************************/
/*****       Detailed API - Adaptive 2D Integration                   *****/
/**************************************************************************/

/// Adaptive 2D integration with simple parameters and full diagnostics
template<typename Func>
static AdaptiveResult2D IntegrateAdaptive2DDetailed(
    Func f,
    Real x1, Real x2,
    Real y1, Real y2,
    const IntegrationConfig& config = {},
    Real tolerance = PrecisionValues<Real>::IntegrationTolerance,
    int max_depth = Precision::IntegrationMaxDepth,
    int max_evals = 1000000)
{
    return IntegrationDetail::ExecuteIntegrationDetailed<AdaptiveResult2D>(
        "IntegrateAdaptive2D", config,
        [&](AdaptiveResult2D& result) {
            RunAdaptive2D(f, x1, x2, y1, y2, tolerance, tolerance, max_depth, max_evals, GKRule::GK15, result, config.check_finite);
        });
}

/// Adaptive 2D integration with config object and full diagnostics
template<typename Func>
static AdaptiveResult2D IntegrateAdaptive2DDetailed(
    Func f,
    Real x1, Real x2,
    Real y1, Real y2,
    const AdaptiveConfig2D& adaptive_config,
    const IntegrationConfig& config = {})
{
    return IntegrationDetail::ExecuteIntegrationDetailed<AdaptiveResult2D>(
        "IntegrateAdaptive2D", config,
        [&](AdaptiveResult2D& result) {
            RunAdaptive2D(f, x1, x2, y1, y2, adaptive_config.tol_abs, adaptive_config.tol_rel, adaptive_config.max_depth,
                adaptive_config.max_evaluations, adaptive_config.rule, result, config.check_finite);
        });
}

} // namespace Integration
} // namespace MML

#endif // MML_INTEGRATION_2D_ADAPTIVE_H
