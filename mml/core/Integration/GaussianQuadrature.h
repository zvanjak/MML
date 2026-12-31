///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        GaussianQuadrature.h                                                ///
///  Description: N-point Gaussian quadrature (Legendre, Laguerre, Hermite, Jacobi)   ///
///               Computed nodes and weights for high-accuracy integration            ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see LICENSE.md)                                         ///
///                                                                                   ///
///////////////////////////////////////////////////////////////////////////////////////////

#if !defined MML_GAUSSIAN_QUADRATURE_H
#define MML_GAUSSIAN_QUADRATURE_H

#include <limits>
#include <vector>
#include <algorithm>
#include <cmath>
#include <stdexcept>

#include <mml/MMLBase.h>
#include <mml/base/StandardFunctions.h>
#include "IntegrationBase.h"

#include <mml/interfaces/IFunction.h>

namespace MML
{
	/**
	 * @brief Result structure for Gaussian quadrature computation
	 */
	struct GaussQuadratureRule {
		static size_t CheckedOrder(int order) {
			if (order <= 0) throw ArgumentError("Gaussian quadrature order must be positive");
			return static_cast<size_t>(order);
		}
		std::vector<Real> nodes;    ///< Quadrature nodes (abscissas)
		std::vector<Real> weights;  ///< Quadrature weights
		int n;                      ///< Number of points
		
		GaussQuadratureRule(int numPoints) : nodes(CheckedOrder(numPoints)), weights(numPoints), n(numPoints) {}
	};

	/*************************************************************************/
	/*****                   GAUSS-LEGENDRE                              *****/
	/*************************************************************************/

	/**
	 * @brief Compute Gauss-Legendre quadrature nodes and weights
	 *
	 * Gauss-Legendre quadrature integrates with weight function w(x) = 1 on [-1, 1].
	 * With n points, it exactly integrates polynomials of degree ≤ 2n-1.
	 *
	 * The nodes are roots of the Legendre polynomial Pₙ(x), and the weights are
	 * computed from the derivative of Pₙ at each node.
	 *
	 * ALGORITHM:
	 * 1. Use asymptotic formula for initial node estimates
	 * 2. Newton-Raphson iteration to find exact roots of Pₙ(x)
	 * 3. Compute weights from the derivative Pₙ'(xᵢ)
	 *
	 * @param[out] x Vector of nodes (size determines n)
	 * @param[out] w Vector of weights (same size as x)
	 * @param x1 Lower bound of integration interval (default -1)
	 * @param x2 Upper bound of integration interval (default +1)
	 *
	 * @note For interval [a,b], nodes and weights are automatically transformed.
	 */
	static void GaussLegendre(std::vector<Real>& x, std::vector<Real>& w,
	                          Real x1 = -1.0, Real x2 = 1.0)
	{
		const Real EPS = std::numeric_limits<Real>::epsilon();
		const int MAXIT = 100;
		const Real PI = Constants::PI;
		
		int n = static_cast<int>(x.size());
		if (w.size() != x.size())
			throw VectorDimensionError("GaussLegendre: x and w must have same size", static_cast<int>(x.size()), static_cast<int>(w.size()));
		
		int m = (n + 1) / 2;  // Exploit symmetry
		Real xl = IntegrationDetail::HalfWidth(x1, x2);
		Real xm = std::midpoint(x1, x2);
		
		for (int i = 0; i < m; i++)
		{
			// Initial approximation for i-th root using asymptotic formula
			Real z = std::cos(PI * (i + MML::Real(0.75)) / (n + MML::Real(0.5)));
			
			// Newton-Raphson iteration
			int its = MAXIT;
			Real z1, pp;
			do {
				Real p1 = 1.0;
				Real p2 = 0.0;
				
				// Evaluate Legendre polynomial Pₙ(z) using recurrence
				for (int j = 0; j < n; j++)
				{
					Real p3 = p2;
					p2 = p1;
					p1 = ((MML::Real(2.0) * j + MML::Real(1.0)) * z * p2 - j * p3) / (j + 1);
				}
				
				// Derivative: Pₙ'(z) = n(zPₙ - Pₙ₋₁)/(z² - 1)
				pp = n * (z * p1 - p2) / (z * z - MML::Real(1.0));
				
				z1 = z;
				z = z1 - p1 / pp;  // Newton update
				if (--its <= 0) break;
			} while (std::abs(z - z1) > EPS);
			
			// Store symmetric nodes and weights
			x[i] = xm - xl * z;
			x[n - 1 - i] = xm + xl * z;
			w[i] = IntegrationDetail::Product({2, xl, Real(1) / ((1 - z * z) * pp * pp)});
			w[n - 1 - i] = w[i];
		}
	}

	/**
	 * @brief Compute n-point Gauss-Legendre rule and return as structure
	 */
	static GaussQuadratureRule GaussLegendreRule(int n, Real a = -1.0, Real b = 1.0)
	{
		GaussQuadratureRule rule(n);
		GaussLegendre(rule.nodes, rule.weights, a, b);
		return rule;
	}

	/*************************************************************************/
	/*****                   GAUSS-LAGUERRE                              *****/
	/*************************************************************************/

	namespace Detail
	{
		/// Eigenvalues of the symmetric tridiagonal matrix with the given diagonal; offDiagonal[k] couples k-1 and k.
		/// Implicit QL iteration (Numerical Recipes 11.4) without eigenvectors; ascending order.
		inline std::vector<Real> TridiagonalEigenvalues(std::vector<Real> d, std::vector<Real> e)
		{
			constexpr int maxIterations = 100;
			const int n = static_cast<int>(d.size());
			for (int i = 1; i < n; i++) e[i - 1] = e[i];
			if (n > 0) e[n - 1] = 0;
			for (int l = 0; l < n; l++) {
				for (int iteration = 0;; ++iteration) {
					int m = l;
					while (m < n - 1 && std::abs(e[m]) > std::numeric_limits<Real>::epsilon() * (std::abs(d[m]) + std::abs(d[m + 1]))) ++m;
					if (m == l) break;
					if (iteration == maxIterations)
						throw IntegrationTooManySteps("Gaussian quadrature: too many iterations", maxIterations);
					Real g = (d[l + 1] - d[l]) / (2 * e[l]);
					Real r = std::hypot(g, Real(1));
					g = d[m] - d[l] + e[l] / (g + std::copysign(r, g));
					Real s = 1, c = 1, p = 0;
					int i = m - 1;
					for (; i >= l; i--) {
						const Real f = s * e[i], b = c * e[i];
						e[i + 1] = r = std::hypot(f, g);
						if (r == 0) {
							d[i + 1] -= p;
							e[m] = 0;
							break;
						}
						s = f / r;
						c = g / r;
						g = d[i + 1] - p;
						r = (d[i] - g) * s + 2 * c * b;
						p = s * r;
						d[i + 1] = g + p;
						g = c * r - b;
					}
					if (r == 0 && i >= l) continue;
					d[l] -= p;
					e[l] = g;
					e[m] = 0;
				}
			}
			std::sort(d.begin(), d.end());
			return d;
		}

		/// Gaussian rule from the recurrence of its orthonormal polynomials,
		///     offDiagonal[k+1] p(k+1) = (x - diagonal[k]) p(k) - offDiagonal[k] p(k-1).
		/// The nodes are the eigenvalues of the tridiagonal matrix (Golub and Welsch 1969), so no two of them can
		/// be the same root, as happens with Newton's method from asymptotic starting values. One Newton step
		/// removes the rounding error of the iteration. The weight is 1 / sum p(k)^2, which keeps its relative
		/// accuracy however small it is. The polynomials are rescaled, because they overflow for high orders.
		/// @param logIntegral Logarithm of the integral of the weight function
		/// @param x,w Nodes in ascending order and their weights
		inline void GaussRuleFromRecurrence(const std::vector<Real>& diagonal, const std::vector<Real>& offDiagonal,
			Real logIntegral, std::vector<Real>& x, std::vector<Real>& w)
		{
			const int n = static_cast<int>(diagonal.size());
			const Real large = std::sqrt(std::sqrt(std::numeric_limits<Real>::max()));
			x = TridiagonalEigenvalues(diagonal, offDiagonal);
			for (int i = 0; i < n; i++) {
				Real logWeight = 0;
				for (int pass = 0; pass < 2; pass++) {
					Real previous = 0, current = 1, previousSlope = 0, slope = 0, squares = 0, logScale = 0;
					for (int k = 0; k < n; k++) {
						squares += current * current;
						const Real below = k > 0 ? offDiagonal[k] : Real(0);
						const Real above = k + 1 < n ? offDiagonal[k + 1] : Real(1);
						const Real next = ((x[i] - diagonal[k]) * current - below * previous) / above;
						const Real nextSlope = (current + (x[i] - diagonal[k]) * slope - below * previousSlope) / above;
						previous = current;
						previousSlope = slope;
						current = next;
						slope = nextSlope;
						const Real size = std::max({std::abs(previous), std::abs(current), std::abs(previousSlope), std::abs(slope)});
						if (size > large) {
							for (Real* value : {&previous, &current, &previousSlope, &slope}) *value /= size;
							squares = squares / size / size;
							logScale += std::log(size);
						}
					}
					if (pass == 0) {
						const Real step = current / slope;
						const Real gap = std::min(i > 0 ? x[i] - x[i - 1] : std::numeric_limits<Real>::max(),
							i + 1 < n ? x[i + 1] - x[i] : std::numeric_limits<Real>::max());
						if (std::abs(step) < gap / 4) x[i] -= step;
					}
					else
						logWeight = logIntegral - std::log(squares) - 2 * logScale;
				}
				w[i] = std::exp(logWeight);
				if (!std::isfinite(x[i]) || !std::isfinite(w[i]))
					throw NumericalMethodError("Gaussian quadrature: weight is not representable for the given parameters");
			}
		}
	}

	/**
	 * @brief Compute Gauss-Laguerre quadrature nodes and weights
	 *
	 * Gauss-Laguerre quadrature integrates with weight function w(x) = x^α e^(-x) on [0, ∞).
	 * This is ideal for integrals of the form:
	 *   ∫₀^∞ x^α e^(-x) f(x) dx ≈ Σ wᵢ f(xᵢ)
	 *
	 * The nodes are roots of the generalized Laguerre polynomial Lₙ^(α)(x).
	 *
	 * COMMON VALUES OF α:
	 * - α = 0: Standard Laguerre (most common)
	 * - α = -0.5: For ∫ f(x)/√x · e^(-x) dx
	 * - α = 0.5: For ∫ √x · f(x) · e^(-x) dx
	 *
	 * @param[out] x Vector of nodes (size determines n)
	 * @param[out] w Vector of weights (same size as x)
	 * @param alpha Exponent parameter α (default 0)
	 */
	static void GaussLaguerre(std::vector<Real>& x, std::vector<Real>& w, Real alpha = 0.0)
	{
		if (w.size() != x.size())
			throw VectorDimensionError("GaussLaguerre: x and w must have same size", static_cast<int>(x.size()), static_cast<int>(w.size()));
		if (!std::isfinite(alpha) || alpha <= -1)
			throw NumericalMethodError("GaussLaguerre: alpha must be finite and > -1");
		std::vector<Real> diagonal(x.size()), offDiagonal(x.size());
		for (size_t k = 0; k < x.size(); k++) {
			const Real order = static_cast<Real>(k);
			diagonal[k] = 2 * order + 1 + alpha;
			offDiagonal[k] = std::sqrt(order * (order + alpha));
		}
		Detail::GaussRuleFromRecurrence(diagonal, offDiagonal, Functions::LGamma(alpha + 1), x, w);
	}

	/**
	 * @brief Compute n-point Gauss-Laguerre rule and return as structure
	 */
	static GaussQuadratureRule GaussLaguerreRule(int n, Real alpha = 0.0)
	{
		GaussQuadratureRule rule(n);
		GaussLaguerre(rule.nodes, rule.weights, alpha);
		return rule;
	}

	/*************************************************************************/
	/*****                    GAUSS-HERMITE                              *****/
	/*************************************************************************/

	/**
	 * @brief Compute Gauss-Hermite quadrature nodes and weights
	 *
	 * Gauss-Hermite quadrature integrates with weight function w(x) = e^(-x²) on (-∞, ∞).
	 * This is ideal for integrals of the form:
	 *   ∫_{-∞}^∞ e^(-x²) f(x) dx ≈ Σ wᵢ f(xᵢ)
	 *
	 * The nodes are roots of the Hermite polynomial Hₙ(x).
	 *
	 * APPLICATIONS:
	 * - Quantum mechanics (harmonic oscillator)
	 * - Probability (Gaussian integrals)
	 * - Statistical mechanics
	 *
	 * @param[out] x Vector of nodes (size determines n)
	 * @param[out] w Vector of weights (same size as x)
	 */
	static void GaussHermite(std::vector<Real>& x, std::vector<Real>& w)
	{
		if (w.size() != x.size())
			throw VectorDimensionError("GaussHermite: x and w must have same size", static_cast<int>(x.size()), static_cast<int>(w.size()));
		std::vector<Real> diagonal(x.size()), offDiagonal(x.size());
		for (size_t k = 0; k < x.size(); k++)
			offDiagonal[k] = std::sqrt(static_cast<Real>(k) / 2);
		Detail::GaussRuleFromRecurrence(diagonal, offDiagonal, std::log(Constants::PI) / 2, x, w);
		std::reverse(x.begin(), x.end());
		std::reverse(w.begin(), w.end());

		// The rule is symmetric about zero
		const size_t n = x.size();
		for (size_t i = 0; i < n - i; i++) {
			const size_t mirror = n - 1 - i;
			x[i] = i == mirror ? Real(0) : (x[i] - x[mirror]) / 2;
			x[mirror] = i == mirror ? Real(0) : -x[i];
			w[i] = w[mirror] = (w[i] + w[mirror]) / 2;
		}
	}

	/**
	 * @brief Compute n-point Gauss-Hermite rule and return as structure
	 */
	static GaussQuadratureRule GaussHermiteRule(int n)
	{
		GaussQuadratureRule rule(n);
		GaussHermite(rule.nodes, rule.weights);
		return rule;
	}

	/*************************************************************************/
	/*****                    GAUSS-JACOBI                               *****/
	/*************************************************************************/

	/**
	 * @brief Compute Gauss-Jacobi quadrature nodes and weights
	 *
	 * Gauss-Jacobi quadrature integrates with weight function 
	 * w(x) = (1-x)^α (1+x)^β on [-1, 1].
	 *
	 * This generalizes several other quadrature rules:
	 * - α = β = 0: Gauss-Legendre
	 * - α = β = -0.5: Gauss-Chebyshev of the first kind
	 * - α = β = 0.5: Gauss-Chebyshev of the second kind
	 *
	 * APPLICATIONS:
	 * - Integrals with endpoint singularities
	 * - Weighted polynomial approximation
	 * - Spectral methods
	 *
	 * @param[out] x Vector of nodes (size determines n)
	 * @param[out] w Vector of weights (same size as x)
	 * @param alpha Parameter α (must be > -1)
	 * @param beta Parameter β (must be > -1)
	 */
	static void GaussJacobi(std::vector<Real>& x, std::vector<Real>& w, 
	                        Real alpha, Real beta)
	{
		if (w.size() != x.size())
			throw VectorDimensionError("GaussJacobi: x and w must have same size", static_cast<int>(x.size()), static_cast<int>(w.size()));
		if (!std::isfinite(alpha) || !std::isfinite(beta) || alpha <= -1.0 || beta <= -1.0)
			throw NumericalMethodError("GaussJacobi: alpha and beta must be > -1");

		const Real sum = alpha + beta;
		std::vector<Real> diagonal(x.size()), offDiagonal(x.size());
		for (size_t k = 0; k < x.size(); k++) {
			const Real order = static_cast<Real>(k), twice = 2 * order + sum;
			if (k == 0) {
				diagonal[k] = (beta - alpha) / (sum + 2);
				continue;
			}
			diagonal[k] = (beta - alpha) * sum / (twice * (twice + 2));
			// For k = 1 the factors (k + alpha + beta) and (2k + alpha + beta - 1) are equal and may both vanish
			offDiagonal[k] = 2 / twice * std::sqrt(order * (order + alpha) * (order + beta) / (twice + 1)
				* (k == 1 ? Real(1) : (order + sum) / (twice - 1)));
		}
		const Real logIntegral = (sum + 1) * std::log(Real(2)) + Functions::LGamma(alpha + 1) + Functions::LGamma(beta + 1)
			- Functions::LGamma(sum + 2);
		Detail::GaussRuleFromRecurrence(diagonal, offDiagonal, logIntegral, x, w);
		std::reverse(x.begin(), x.end());
		std::reverse(w.begin(), w.end());
	}

	/**
	 * @brief Compute n-point Gauss-Jacobi rule and return as structure
	 */
	static GaussQuadratureRule GaussJacobiRule(int n, Real alpha, Real beta)
	{
		GaussQuadratureRule rule(n);
		GaussJacobi(rule.nodes, rule.weights, alpha, beta);
		return rule;
	}

	/*************************************************************************/
	/*****              GAUSS-CHEBYSHEV (Special Cases)                  *****/
	/*************************************************************************/

	/**
	 * @brief Compute Gauss-Chebyshev quadrature of the first kind
	 *
	 * Weight function: w(x) = 1/√(1-x²) on [-1, 1]
	 * This is Gauss-Jacobi with α = β = -1/2
	 *
	 * The nodes and weights have closed-form expressions:
	 *   xᵢ = cos((2i+1)π/(2n))
	 *   wᵢ = π/n
	 */
	static void GaussChebyshev1(std::vector<Real>& x, std::vector<Real>& w)
	{
		int n = static_cast<int>(x.size());
		if (w.size() != x.size())
			throw VectorDimensionError("GaussChebyshev1: x and w must have same size", static_cast<int>(x.size()), static_cast<int>(w.size()));
		
		Real wgt = Constants::PI / n;
		for (int i = 0; i < n; i++)
		{
			x[i] = std::cos(Constants::PI * (2 * i + 1) / (MML::Real(2.0) * n));
			w[i] = wgt;
		}
	}

	/**
	 * @brief Compute Gauss-Chebyshev quadrature of the second kind
	 *
	 * Weight function: w(x) = √(1-x²) on [-1, 1]
	 * This is Gauss-Jacobi with α = β = 1/2
	 *
	 * The nodes and weights have closed-form expressions:
	 *   xᵢ = cos((i+1)π/(n+1))
	 *   wᵢ = π/(n+1) · sin²((i+1)π/(n+1))
	 */
	static void GaussChebyshev2(std::vector<Real>& x, std::vector<Real>& w)
	{
		int n = static_cast<int>(x.size());
		if (w.size() != x.size())
			throw VectorDimensionError("GaussChebyshev2: x and w must have same size", static_cast<int>(x.size()), static_cast<int>(w.size()));
		
		for (int i = 0; i < n; i++)
		{
			Real theta = Constants::PI * (i + 1) / (n + 1);
			x[i] = std::cos(theta);
			Real s = std::sin(theta);
			w[i] = Constants::PI / (n + 1) * s * s;
		}
	}

	/**
	 * @brief Compute n-point Gauss-Chebyshev Type 1 rule and return as structure
	 */
	static GaussQuadratureRule GaussChebyshev1Rule(int n)
	{
		GaussQuadratureRule rule(n);
		GaussChebyshev1(rule.nodes, rule.weights);
		return rule;
	}

	/**
	 * @brief Compute n-point Gauss-Chebyshev Type 2 rule and return as structure
	 */
	static GaussQuadratureRule GaussChebyshev2Rule(int n)
	{
		GaussQuadratureRule rule(n);
		GaussChebyshev2(rule.nodes, rule.weights);
		return rule;
	}

	/*************************************************************************/
	/*****              INTEGRATION USING COMPUTED RULES                 *****/
	/*************************************************************************/

	/**
	 * @brief Integrate using a pre-computed Gaussian quadrature rule
	 *
	 * @param func Function to integrate
	 * @param rule Pre-computed quadrature rule (nodes and weights)
	 * @return Approximate integral value
	 */
	static Real IntegrateWithRuleImpl(const IRealFunction& func, const GaussQuadratureRule& rule,
		IntegrationResult* progress, bool checkFinite)
	{
		if (rule.n <= 0 || rule.nodes.size() != static_cast<size_t>(rule.n) || rule.weights.size() != rule.nodes.size())
			throw ArgumentError("Gaussian quadrature: inconsistent rule storage");
		for (int i = 0; i < rule.n; ++i)
			if (!std::isfinite(rule.nodes[i]) || !std::isfinite(rule.weights[i]))
				throw ArgumentError("Gaussian quadrature: rule nodes and weights must be finite");
		IntegrationDetail::Sum sum;
		int evaluations = 0;
		auto counted = [&](Real point) {
			if (progress) progress->function_evaluations = evaluations;
			return func(point);
		};
		for (int i = 0; i < rule.n; i++)
		{
			sum.Add(IntegrationDetail::Product({rule.weights[i],
				IntegrationDetail::Sample(counted, evaluations, checkFinite, rule.nodes[i])}));
		}
		IntegrationDetail::RequireFinite(sum.Value(), "Gaussian quadrature");
		return sum.Value();
	}

	static Real IntegrateWithRule(const IRealFunction& func, const GaussQuadratureRule& rule) {
		return IntegrateWithRuleImpl(func, rule, nullptr, true);
	}

	/**
	 * @brief Integrate f(x) on [a,b] using n-point Gauss-Legendre
	 *
	 * Convenience function that computes the rule and evaluates the integral.
	 *
	 * @param func Function to integrate
	 * @param a Lower bound
	 * @param b Upper bound
	 * @param n Number of quadrature points (default 20)
	 * @return IntegrationResult with value (error_estimate = 0 for non-adaptive)
	 */
	static IntegrationResult IntegrateGaussLegendreCore(const IRealFunction& func, 
	                                                 Real a, Real b, int n = 20)
	{
		auto rule = GaussLegendreRule(n, a, b);
		Real value = IntegrateWithRule(func, rule);
		return IntegrationResult::FixedRule(value, rule.n);
	}

	static inline Real IntegrateGaussLegendre(const IRealFunction& func,
	                                                 Real a, Real b, int n = 20)
	{
		return IntegrateGaussLegendreCore(func, a, b, n).ValueOrThrow("IntegrateGaussLegendre");
	}

	/// @brief Detailed variant with AlgorithmStatus, timing, and diagnostics
	static inline IntegrationDetailedResult IntegrateGaussLegendreDetailed(const IRealFunction& func,
	                                                                 Real a, Real b, int n = 20,
	                                                                 const IntegrationConfig& config = IntegrationConfig())
	{
		return IntegrationDetail::ExecuteIntegrationDetailed<IntegrationDetailedResult>(
			"GaussLegendre", config, [&](IntegrationDetailedResult& r) {
				auto rule = GaussLegendreRule(n, a, b);
				r.value = IntegrateWithRuleImpl(func, rule, &r, config.check_finite);
				r.MarkFixedRule(n);
			});
	}

	/**
	 * @brief Integrate f(x)·x^α·e^(-x) on [0,∞) using n-point Gauss-Laguerre
	 *
	 * Note: The weight function x^α·e^(-x) is built into the quadrature.
	 * You supply f(x) without the weight.
	 *
	 * @param func Function f(x) to integrate (not including weight)
	 * @param n Number of quadrature points (default 20)
	 * @param alpha Exponent parameter (default 0)
	 * @return IntegrationResult
	 */
	static IntegrationResult IntegrateGaussLaguerreCore(const IRealFunction& func, 
	                                                 int n = 20, Real alpha = 0.0)
	{
		auto rule = GaussLaguerreRule(n, alpha);
		Real value = IntegrateWithRule(func, rule);
		return IntegrationResult::FixedRule(value, rule.n);
	}

	static inline Real IntegrateGaussLaguerre(const IRealFunction& func,
	                                                 int n = 20, Real alpha = 0.0)
	{
		return IntegrateGaussLaguerreCore(func, n, alpha).ValueOrThrow("IntegrateGaussLaguerre");
	}

	/// @brief Detailed variant with AlgorithmStatus, timing, and diagnostics
	static inline IntegrationDetailedResult IntegrateGaussLaguerreDetailed(const IRealFunction& func,
	                                                                 int n = 20, Real alpha = 0.0,
	                                                                 const IntegrationConfig& config = IntegrationConfig())
	{
		return IntegrationDetail::ExecuteIntegrationDetailed<IntegrationDetailedResult>(
			"GaussLaguerre", config, [&](IntegrationDetailedResult& r) {
				auto rule = GaussLaguerreRule(n, alpha);
				r.value = IntegrateWithRuleImpl(func, rule, &r, config.check_finite);
				r.MarkFixedRule(n);
			});
	}

	/**
	 * @brief Integrate f(x)·e^(-x²) on (-∞,∞) using n-point Gauss-Hermite
	 *
	 * Note: The weight function e^(-x²) is built into the quadrature.
	 * You supply f(x) without the weight.
	 *
	 * @param func Function f(x) to integrate (not including weight)
	 * @param n Number of quadrature points (default 20)
	 * @return IntegrationResult
	 */
	static IntegrationResult IntegrateGaussHermiteCore(const IRealFunction& func, int n = 20)
	{
		auto rule = GaussHermiteRule(n);
		Real value = IntegrateWithRule(func, rule);
		return IntegrationResult::FixedRule(value, rule.n);
	}

	static inline Real IntegrateGaussHermite(const IRealFunction& func, int n = 20)
	{
		return IntegrateGaussHermiteCore(func, n).ValueOrThrow("IntegrateGaussHermite");
	}

	/// @brief Detailed variant with AlgorithmStatus, timing, and diagnostics
	static inline IntegrationDetailedResult IntegrateGaussHermiteDetailed(const IRealFunction& func,
	                                                                int n = 20,
	                                                                const IntegrationConfig& config = IntegrationConfig())
	{
		return IntegrationDetail::ExecuteIntegrationDetailed<IntegrationDetailedResult>(
			"GaussHermite", config, [&](IntegrationDetailedResult& r) {
				auto rule = GaussHermiteRule(n);
				r.value = IntegrateWithRuleImpl(func, rule, &r, config.check_finite);
				r.MarkFixedRule(n);
			});
	}

	/**
	 * @brief Integrate f(x)·(1-x)^α·(1+x)^β on [-1,1] using n-point Gauss-Jacobi
	 *
	 * Note: The weight function (1-x)^α·(1+x)^β is built into the quadrature.
	 * You supply f(x) without the weight.
	 *
	 * Special cases:
	 * - α = β = 0: Gauss-Legendre
	 * - α = β = -0.5: Gauss-Chebyshev of the first kind
	 * - α = β = 0.5: Gauss-Chebyshev of the second kind
	 *
	 * @param func Function f(x) to integrate (not including weight)
	 * @param alpha Parameter α (must be > -1)
	 * @param beta Parameter β (must be > -1)
	 * @param n Number of quadrature points (default 20)
	 * @return IntegrationResult
	 */
	static IntegrationResult IntegrateGaussJacobiCore(const IRealFunction& func, 
	                                               Real alpha, Real beta, int n = 20)
	{
		auto rule = GaussJacobiRule(n, alpha, beta);
		Real value = IntegrateWithRule(func, rule);
		return IntegrationResult::FixedRule(value, rule.n);
	}

	static inline Real IntegrateGaussJacobi(const IRealFunction& func,
	                                               Real alpha, Real beta, int n = 20)
	{
		return IntegrateGaussJacobiCore(func, alpha, beta, n).ValueOrThrow("IntegrateGaussJacobi");
	}

	/// @brief Detailed variant with AlgorithmStatus, timing, and diagnostics
	static inline IntegrationDetailedResult IntegrateGaussJacobiDetailed(const IRealFunction& func,
	                                                               Real alpha, Real beta, int n = 20,
	                                                               const IntegrationConfig& config = IntegrationConfig())
	{
		return IntegrationDetail::ExecuteIntegrationDetailed<IntegrationDetailedResult>(
			"GaussJacobi", config, [&](IntegrationDetailedResult& r) {
				auto rule = GaussJacobiRule(n, alpha, beta);
				r.value = IntegrateWithRuleImpl(func, rule, &r, config.check_finite);
				r.MarkFixedRule(n);
			});
	}

	/**
	 * @brief Integrate f(x)/√(1-x²) on [-1,1] using n-point Gauss-Chebyshev (first kind)
	 *
	 * Note: The weight function 1/√(1-x²) is built into the quadrature.
	 * You supply f(x) without the weight.
	 *
	 * This is particularly efficient because weights and nodes have closed-form expressions.
	 *
	 * @param func Function f(x) to integrate (not including weight)
	 * @param n Number of quadrature points (default 20)
	 * @return IntegrationResult
	 */
	static IntegrationResult IntegrateGaussChebyshev1Core(const IRealFunction& func, int n = 20)
	{
		auto rule = GaussChebyshev1Rule(n);
		Real value = IntegrateWithRule(func, rule);
		return IntegrationResult::FixedRule(value, rule.n);
	}

	static inline Real IntegrateGaussChebyshev1(const IRealFunction& func, int n = 20)
	{
		return IntegrateGaussChebyshev1Core(func, n).ValueOrThrow("IntegrateGaussChebyshev1");
	}

	/// @brief Detailed variant with AlgorithmStatus, timing, and diagnostics
	static inline IntegrationDetailedResult IntegrateGaussChebyshev1Detailed(const IRealFunction& func,
	                                                                   int n = 20,
	                                                                   const IntegrationConfig& config = IntegrationConfig())
	{
		return IntegrationDetail::ExecuteIntegrationDetailed<IntegrationDetailedResult>(
			"GaussChebyshev1", config, [&](IntegrationDetailedResult& r) {
				auto rule = GaussChebyshev1Rule(n);
				r.value = IntegrateWithRuleImpl(func, rule, &r, config.check_finite);
				r.MarkFixedRule(n);
			});
	}

	/**
	 * @brief Integrate f(x)·√(1-x²) on [-1,1] using n-point Gauss-Chebyshev (second kind)
	 *
	 * Note: The weight function √(1-x²) is built into the quadrature.
	 * You supply f(x) without the weight.
	 *
	 * This is particularly efficient because weights and nodes have closed-form expressions.
	 *
	 * @param func Function f(x) to integrate (not including weight)
	 * @param n Number of quadrature points (default 20)
	 * @return IntegrationResult
	 */
	static IntegrationResult IntegrateGaussChebyshev2Core(const IRealFunction& func, int n = 20)
	{
		auto rule = GaussChebyshev2Rule(n);
		Real value = IntegrateWithRule(func, rule);
		return IntegrationResult::FixedRule(value, rule.n);
	}

	static inline Real IntegrateGaussChebyshev2(const IRealFunction& func, int n = 20)
	{
		return IntegrateGaussChebyshev2Core(func, n).ValueOrThrow("IntegrateGaussChebyshev2");
	}

	/// @brief Detailed variant with AlgorithmStatus, timing, and diagnostics
	static inline IntegrationDetailedResult IntegrateGaussChebyshev2Detailed(const IRealFunction& func,
	                                                                   int n = 20,
	                                                                   const IntegrationConfig& config = IntegrationConfig())
	{
		return IntegrationDetail::ExecuteIntegrationDetailed<IntegrationDetailedResult>(
			"GaussChebyshev2", config, [&](IntegrationDetailedResult& r) {
				auto rule = GaussChebyshev2Rule(n);
				r.value = IntegrateWithRuleImpl(func, rule, &r, config.check_finite);
				r.MarkFixedRule(n);
			});
	}

} // namespace MML

#endif // MML_GAUSSIAN_QUADRATURE_H
