///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        Integration3DAdaptive.h                                             ///
///  Description: Adaptive 3D numerical integration with error-driven refinement      ///
///               of the cells that contribute most to the error                      ///
///                                                                                   ///
///  Features:    - Adaptive 3D integration with local error estimation               ///
///               - Cells are halved only along the axes that cause the error         ///
///               - Gauss-Kronrod embedded rules for reliable error bounds            ///
///                                                                                   ///
///  Usage:       auto r = IntegrateAdaptive3DCore(f, x1, x2, y1, y2, z1, z2, 1e-8);      ///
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
#ifndef MML_INTEGRATION_3D_ADAPTIVE_H
#define MML_INTEGRATION_3D_ADAPTIVE_H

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

/// @brief Result of adaptive 3D integration
/// 
/// Contains the integral estimate, error bound, and diagnostic information
/// about the subdivision process.
///
/// @par Example:
/// @code
/// auto result = IntegrateAdaptive3DCore(f, 0, 1, 0, 1, 0, 1, 1e-8);
/// if (result.converged) {
///     std::cout << "Integral = " << result.value 
///               << " ± " << result.error_estimate << "\n";
///     std::cout << "Subdivided " << result.cells_subdivided << " cells\n";
/// }
/// @endcode
struct AdaptiveResult3D : public IntegrationResult
{
    // value, error_estimate, function_evaluations, converged, status come from IntegrationResult
    int cells_subdivided = 0;     ///< Number of cell subdivisions performed
    int max_depth_reached = 0;    ///< Maximum subdivision depth reached

    /// @brief Default constructor
    AdaptiveResult3D(Real val = 0.0, Real err = 0.0, int evals = 0, 
                     int cells = 0, int depth = 0, bool conv = false)
        : IntegrationResult(val, err, depth, conv, /*error_estimated*/ true)
        , cells_subdivided(cells)
        , max_depth_reached(depth)
    {
        function_evaluations = evals;
        algorithm_name = "IntegrateAdaptive3D";
    }

    /// @brief Combine two results (for accumulating from child cells)
    AdaptiveResult3D& operator+=(const AdaptiveResult3D& other) {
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
    friend AdaptiveResult3D operator+(AdaptiveResult3D lhs, const AdaptiveResult3D& rhs) {
        lhs += rhs;
        return lhs;
    }
};

///////////////////////////////////////////////////////////////////////////
///                    CONFIGURATION STRUCTURE                          ///
///////////////////////////////////////////////////////////////////////////

/// @brief Configuration for adaptive 3D integration
struct AdaptiveConfig3D
{
    Real tol_abs = PrecisionValues<Real>::IntegrationTolerance;  ///< Absolute error tolerance
    Real tol_rel = PrecisionValues<Real>::IntegrationTolerance;  ///< Relative error tolerance
    int max_depth = Precision::IntegrationMaxDepth;          ///< Maximum subdivision depth
    int max_evaluations = 10000000; ///< Maximum function evaluations budget
    GKRule rule = GKRule::GK15;  ///< Gauss-Kronrod rule to use

    AdaptiveConfig3D& absoluteTolerance(Real tol) { tol_abs = tol; return *this; }
    AdaptiveConfig3D& relativeTolerance(Real tol) { tol_rel = tol; return *this; }
    AdaptiveConfig3D& maxDepth(int d) { max_depth = d; return *this; }
    AdaptiveConfig3D& maxEvaluations(int n) { max_evaluations = n; return *this; }
    AdaptiveConfig3D& gkRule(GKRule r) { rule = r; return *this; }
};

///////////////////////////////////////////////////////////////////////////
///                    3D ADAPTIVE INTEGRATION                          ///
///////////////////////////////////////////////////////////////////////////

template<class Func>
static void RunAdaptive3D(Func& function, Real x1, Real x2, Real y1, Real y2, Real z1, Real z2,
    Real absolute, Real relative, int depth, int budget, GKRule rule, AdaptiveResult3D& result, bool checkFinite = true) {
    if (rule != GKRule::GK15)
        throw NotImplementedError("IntegrateAdaptive3D: only GKRule::GK15 is implemented");
    auto sample = [&](Real x, Real y, Real z) {
        return IntegrationDetail::Sample(function, result.function_evaluations, checkFinite, x, y, z);
    };
    Detail::IntegrateBoxAdaptive<3>(sample, {{{x1, x2}, {y1, y2}, {z1, z2}}}, absolute, relative, depth, budget, result);
}

/// @brief Compatibility entry for adaptive 3D integration using global frontier refinement
/// @param f Function f(x,y,z) -> Real
/// @param x1,x2,y1,y2,z1,z2 Cell bounds
/// @param total_volume Legacy parameter; the requested domain now has one global error target
/// @param tol_abs Absolute tolerance
/// @param tol_rel Relative tolerance
/// @param depth Current recursion depth
/// @param max_depth Maximum allowed depth
/// @param evals_remaining Budget for function evaluations
/// @param rule Which GK rule to use
template<typename Func>
static AdaptiveResult3D IntegrateAdaptive3D_Recursive(
    Func f, 
    Real x1, Real x2, Real y1, Real y2, Real z1, Real z2,
    Real total_volume,
    Real tol_abs, Real tol_rel,
    int depth, int max_depth,
    int& evals_remaining,
    GKRule rule)
{
    AdaptiveResult3D result;
    RunAdaptive3D(f, x1, x2, y1, y2, z1, z2, tol_abs, tol_rel, max_depth - depth, evals_remaining, rule, result);
    evals_remaining -= result.function_evaluations;
    result.max_depth_reached += depth;
    result.iterations = result.max_depth_reached;
    return result;
}

/// @brief Adaptive 3D integration over rectangular box using adaptive subdivision
/// 
/// Computes ∭_B f(x,y,z) dx dy dz over box B = [x1,x2] × [y1,y2] × [z1,z2] using
/// adaptive refinement. The cell with the largest error is subdivided until the
/// total error meets the tolerance or a resource limit is reached. Reversed bounds
/// change the sign of the integral, as in one dimension.
///
/// @tparam Func Callable with signature Real(Real x, Real y, Real z)
/// @param f Function to integrate
/// @param x1,x2 X-integration bounds
/// @param y1,y2 Y-integration bounds  
/// @param z1,z2 Z-integration bounds
/// @param tolerance Requested absolute accuracy
/// @param max_depth Maximum subdivision depth (default: Precision::IntegrationMaxDepth)
/// @param max_evals Maximum function evaluations budget (default: 10000000)
/// @return AdaptiveResult3D with integral value, error estimate, and diagnostics
///
/// @par Algorithm:
/// 1. Apply tensor-product Gauss-Kronrod integration to the cell
/// 2. Stop when the errors of all cells together meet the tolerance
/// 3. Otherwise halve the cell with the largest error, along the axes that cause it,
///    and repeat from 1 for its parts
///
/// @par Example:
/// @code
/// // Integrate 1 over unit cube = 1.0
/// auto result = IntegrateAdaptive3DCore(
///     [](Real x, Real y, Real z) { return 1.0; },
///     0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 1e-10
/// );
/// std::cout << result.value << " (should be 1.0)\n";
/// 
/// // Sphere indicator function: volume of unit sphere = 4π/3
/// auto sphere = IntegrateAdaptive3DCore(
///     [](Real x, Real y, Real z) { 
///         return (x*x + y*y + z*z <= 1.0) ? 1.0 : 0.0; 
///     },
///     -1.0, 1.0, -1.0, 1.0, -1.0, 1.0, 1e-4
/// );
/// std::cout << "Sphere volume: " << sphere.value << " (4π/3 ≈ 4.189)\n";
/// @endcode
template<typename Func>
static AdaptiveResult3D IntegrateAdaptive3DCore(
    Func f,
    Real x1, Real x2,
    Real y1, Real y2,
    Real z1, Real z2,
    Real tolerance = PrecisionValues<Real>::IntegrationTolerance,
    int max_depth = Precision::IntegrationMaxDepth,
    int max_evals = 10000000)
{
    AdaptiveResult3D result;
    RunAdaptive3D(f, x1, x2, y1, y2, z1, z2, tolerance, tolerance, max_depth, max_evals, GKRule::GK15, result);
    return result;
}

/// Result-returning variant with the plain argument list (RESULT_POLICY §4).
template<typename Func>
static auto IntegrateAdaptive3DDetailed(Func f, Real x1, Real x2, Real y1, Real y2, Real z1, Real z2, Real tolerance, int max_depth = Precision::IntegrationMaxDepth, int max_evals = 10000000)
{
	auto r = IntegrateAdaptive3DCore(f, x1, x2, y1, y2, z1, z2, tolerance, max_depth, max_evals);
	r.algorithm_name = "IntegrateAdaptive3D";
	return r;
}

template<typename Func>
static Real IntegrateAdaptive3D(
    Func f,
    Real x1, Real x2,
    Real y1, Real y2,
    Real z1, Real z2,
    Real tolerance = PrecisionValues<Real>::IntegrationTolerance,
    int max_depth = Precision::IntegrationMaxDepth,
    int max_evals = 10000000)
{
	return IntegrateAdaptive3DCore(f, x1, x2, y1, y2, z1, z2, tolerance, max_depth, max_evals).ValueOrThrow("IntegrateAdaptive3D");
}

/// @brief Adaptive 3D integration with configuration object
/// 
/// Provides full control over integration parameters including
/// separate absolute/relative tolerances and choice of GK rule.
///
/// @param f Function to integrate
/// @param x1,x2,y1,y2,z1,z2 Integration bounds
/// @param config Configuration object with tolerances, limits, and rule selection
/// @return AdaptiveResult3D with integral value, error estimate, and diagnostics
///
/// @par Example:
/// @code
/// AdaptiveConfig3D config;
/// config.absoluteTolerance(1e-6)
///       .relativeTolerance(1e-4)
///       .maxDepth(10)
///       .maxEvaluations(5000000);
///
/// auto result = IntegrateAdaptive3DCore(f, 0, 1, 0, 1, 0, 1, config);
/// @endcode
template<typename Func>
static AdaptiveResult3D IntegrateAdaptive3DCore(
    Func f,
    Real x1, Real x2,
    Real y1, Real y2,
    Real z1, Real z2,
    const AdaptiveConfig3D& config)
{
    AdaptiveResult3D result;
    RunAdaptive3D(f, x1, x2, y1, y2, z1, z2, config.tol_abs, config.tol_rel, config.max_depth, config.max_evaluations, config.rule, result);
    return result;
}

template<typename Func>
static Real IntegrateAdaptive3D(
    Func f,
    Real x1, Real x2,
    Real y1, Real y2,
    Real z1, Real z2,
    const AdaptiveConfig3D& config)
{
	return IntegrateAdaptive3DCore(f, x1, x2, y1, y2, z1, z2, config).ValueOrThrow("IntegrateAdaptive3D");
}

/**************************************************************************/
/*****       Detailed API - Adaptive 3D Integration                   *****/
/**************************************************************************/

/// Adaptive 3D integration with simple parameters and full diagnostics
template<typename Func>
static AdaptiveResult3D IntegrateAdaptive3DDetailed(
    Func f,
    Real x1, Real x2,
    Real y1, Real y2,
    Real z1, Real z2,
    const IntegrationConfig& config = {},
    Real tolerance = PrecisionValues<Real>::IntegrationTolerance,
    int max_depth = Precision::IntegrationMaxDepth,
    int max_evals = 10000000)
{
    return IntegrationDetail::ExecuteIntegrationDetailed<AdaptiveResult3D>(
        "IntegrateAdaptive3D", config,
        [&](AdaptiveResult3D& result) {
            RunAdaptive3D(f, x1, x2, y1, y2, z1, z2, tolerance, tolerance, max_depth, max_evals, GKRule::GK15, result, config.check_finite);
        });
}

/// Adaptive 3D integration with config object and full diagnostics
template<typename Func>
static AdaptiveResult3D IntegrateAdaptive3DDetailed(
    Func f,
    Real x1, Real x2,
    Real y1, Real y2,
    Real z1, Real z2,
    const AdaptiveConfig3D& adaptive_config,
    const IntegrationConfig& config = {})
{
    return IntegrationDetail::ExecuteIntegrationDetailed<AdaptiveResult3D>(
        "IntegrateAdaptive3D", config,
        [&](AdaptiveResult3D& result) {
            RunAdaptive3D(f, x1, x2, y1, y2, z1, z2, adaptive_config.tol_abs, adaptive_config.tol_rel, adaptive_config.max_depth,
                adaptive_config.max_evaluations, adaptive_config.rule, result, config.check_finite);
        });
}

} // namespace Integration
} // namespace MML

#endif // MML_INTEGRATION_3D_ADAPTIVE_H
