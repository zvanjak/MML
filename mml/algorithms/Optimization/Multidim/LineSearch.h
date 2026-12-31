///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        Optimization/Multidim/LineSearch.h                                                 ///
///  Description: Line-function wrappers and line minimization helper                      ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see LICENSE.md)                                         ///
///                                                                                   ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_OPTIMIZATION_LINE_SEARCH_H
#define MML_OPTIMIZATION_LINE_SEARCH_H

#include <mml/algorithms/Optimization/Multidim/MultidimTypes.h>
#include <mml/algorithms/Optimization/Optimization.h>

#include <algorithm>
#include <cmath>
#include <numeric>
#include <utility>

namespace MML::Optimization {

	///                     LINE SEARCH METHODS                       ///
	/////////////////////////////////////////////////////////////////////

	///////////////////////////////////////////////////////////////////////////
	///            Interface for differentiable scalar functions            ///
	///////////////////////////////////////////////////////////////////////////
	/**
     * @brief Interface for N-dimensional scalar function with gradient
     * 
     * Functions that provide gradient information can use more efficient
     * optimization methods like conjugate gradient or BFGS.
     */
	template<int N>
	class IDifferentiableScalarFunction : public IScalarFunction<N> {
	public:
		/**
         * @brief Compute the gradient at point x
         * @param x Point at which to evaluate gradient
         * @param grad Output gradient vector (filled by this method)
         */
		virtual void Gradient(const VectorN<Real, N>& x, VectorN<Real, N>& grad) const = 0;

		virtual ~IDifferentiableScalarFunction() = default;
	};

	///////////////////////////////////////////////////////////////////////////
	///                    1D function along a line                         ///
	///////////////////////////////////////////////////////////////////////////
	/**
     * @brief Wrapper to convert N-dim function to 1D function along a line
     * 
     * Given f(x) in N dimensions, creates g(t) = f(p + t*xi) for line search.
     * This is used by all line-search based optimizers.
     */
	template<int N>
	class LineFunction : public IRealFunction {
	private:
		const IScalarFunction<N>& _func;
		const VectorN<Real, N>& _p;	 // Base point
		const VectorN<Real, N>& _xi; // Direction

	public:
		LineFunction(const IScalarFunction<N>& func, const VectorN<Real, N>& p, const VectorN<Real, N>& xi)
			: _func(func)
			, _p(p)
			, _xi(xi) {}

		Real operator()(Real t) const override {
			VectorN<Real, N> xt;
			for (int j = 0; j < N; ++j)
				xt[j] = _p[j] + t * _xi[j];
			return _func(xt);
		}
	};

	/**
     * @brief 1D function with derivative along a line (for gradient-based methods)
     */
	template<int N>
	class DLineFunction : public IRealFunction {
	private:
		const IDifferentiableScalarFunction<N>& _func;
		VectorN<Real, N> _p;			// Base point (mutable for evaluation)
		VectorN<Real, N> _xi;			// Direction
		mutable VectorN<Real, N> _xt;	// Current point
		mutable VectorN<Real, N> _grad; // Gradient at current point

	public:
		DLineFunction(const IDifferentiableScalarFunction<N>& func, const VectorN<Real, N>& p, const VectorN<Real, N>& xi)
			: _func(func)
			, _p(p)
			, _xi(xi) {}

		void updateBasePoint(const VectorN<Real, N>& p) { _p = p; }
		void updateDirection(const VectorN<Real, N>& xi) { _xi = xi; }

		Real operator()(Real t) const override {
			for (int j = 0; j < N; ++j)
				_xt[j] = _p[j] + t * _xi[j];
			return _func(_xt);
		}

		/**
         * @brief Compute directional derivative df/dt = grad(f) · xi
         */
		Real derivative(Real t) const {
			for (int j = 0; j < N; ++j)
				_xt[j] = _p[j] + t * _xi[j];
			_func.Gradient(_xt, _grad);

			Real df = 0.0;
			for (int j = 0; j < N; ++j)
				df += _grad[j] * _xi[j];
			return df;
		}
	};

	///////////////////////////////////////////////////////////////////////////
	///                      Line Minimization                              ///
	///////////////////////////////////////////////////////////////////////////
	/**
     * @brief Exact line minimization helper for N-dimensional direction-set methods (Powell, CG)
     * 
     * Given a point p and direction xi, finds the minimum of f along the line p + t*xi with
     * Brent's one-dimensional method (bracketing + parabolic interpolation), then updates p and xi.
     *
     * This is an *exact* line minimization, not an inexact Wolfe/Armijo line search: it spends
     * O(10-30) function evaluations to locate the 1-D minimum to tolerance. That is what Powell's
     * direction-set method and nonlinear CG need; quasi-Newton methods (BFGS) that only require
     * sufficient-decrease/curvature conditions are better served by a backtracking search.
     */
	class LineMinimizer {
	public:
		/**
         * @brief Minimize function along line p + t*xi
         * @tparam N Problem dimension
         * @param func Function to minimize
         * @param p Current point (updated to minimum along line)
         * @param xi Search direction (updated to displacement vector)
         * @return Function value at minimum
         * @throws MultidimOptimizationError if no bracket can be found along the line or the
         *         one-dimensional minimization does not converge; NumericInputError propagates
         *         from the scalar minimizer when the objective returns a nonfinite value.
         */
		template<int N>
		static Real Minimize(const IScalarFunction<N>& func, VectorN<Real, N>& p, VectorN<Real, N>& xi, Real tol = PrecisionValues<Real>::OptimizationTolerance) {
			LineFunction<N> f1dim(func, p, xi);

			// Bracket the minimum
			auto bracket = Minimization::BracketMinimum(f1dim, 0.0, 1.0);
			if (!bracket.valid) {
				// Try with different initial interval
				bracket = Minimization::BracketMinimum(f1dim, MML::Real(0.0), MML::Real(0.1));
			}
			if (!bracket.valid)
				throw MultidimOptimizationError("LineMinimizer: could not bracket a minimum along the search direction");

			// Find minimum using Brent's method
			auto result = Minimization::BrentMinimize(f1dim, bracket, tol);
			if (!result.converged)
				throw MultidimOptimizationError("LineMinimizer: Brent line minimization did not converge ("
					+ result.error_message + ")");
			Real xmin = result.xmin;

			// Update p and xi
			for (int j = 0; j < N; ++j) {
				xi[j] *= xmin;
				p[j] += xi[j];
			}

			return result.fmin;
		}

		/**
         * @brief The same for a point whose function value f is known: the point stays where it is
         *        if the search finds no lower value. In that case xi becomes zero.
         */
		template<int N>
		static Real MinimizeFrom(const IScalarFunction<N>& func, VectorN<Real, N>& p, Real f, VectorN<Real, N>& xi, Real tol) {
			const VectorN<Real, N> start = p;
			const Real fmin = Minimize(func, p, xi, tol);
			if (fmin < f)
				return fmin;
			p = start;
			for (int j = 0; j < N; ++j)
				xi[j] = 0;
			return f;
		}

		/**
         * @brief Minimize a function of the step within a range that contains 0
         * @param g Function of the step
         * @param g0 Its value at 0
         * @param tMin,tMax Range of the step, tMin <= 0 <= tMax; may be infinite
         * @param tol Tolerance of the one-dimensional minimization
         * @return Best step found and its value. The step is 0 if no other value is lower than g0.
         * @throws MultidimOptimizationError if g has no minimum within the range
         */
		template<class Function>
		static std::pair<Real, Real> MinimizeWithin(Function&& g, Real g0, Real tMin, Real tMax, Real tol) {
			Real bestStep = 0, bestValue = g0;
			auto evaluate = [&](Real t) {
				const Real value = g(t);
				ValidateMultidimFunctionValue(value, "LineMinimizer");
				if (value < bestValue) {
					bestStep = t;
					bestValue = value;
				}
				return value;
			};

			// Look for a lower value on the right, then on the left
			const Real left = std::max(MML::Real(-1.0), tMin), right = std::min(MML::Real(1.0), tMax);
			if (!(left < right))
				return {bestStep, bestValue}; // no room to move
			Real a = 0, b = 0, limit = 0, gb = g0;
			if (right > 0 && (gb = evaluate(right)) < g0) {
				b = right;
				limit = tMax;
			} else if (left < 0 && (gb = evaluate(left)) < g0) {
				b = left;
				limit = tMin;
			}

			MinimumBracket bracket;
			if (b != 0) {
				// Go downhill with growing steps until the function rises or a bound is reached
				const int maxExpansions = 200;
				Real c = b;
				for (int i = 0; b != limit; ++i) {
					c = b + Constants::GoldenRatio * (b - a);
					if (std::abs(c) > std::abs(limit)) c = limit;
					if (i == maxExpansions || !std::isfinite(c))
						throw MultidimOptimizationError("LineMinimizer: could not bracket a minimum along the search direction");
					const Real gc = evaluate(c);
					if (!(gc < gb)) break;
					a = b;
					b = c;
					gb = gc;
				}
				bracket.ax = a;
				bracket.bx = b == limit ? std::midpoint(a, b) : b;
				bracket.cx = c;
			} else {
				bracket.ax = left;
				bracket.bx = left < 0 && right > 0 ? MML::Real(0.0) : std::midpoint(left, right);
				bracket.cx = right;
			}
			if (bracket.ax != bracket.cx) {
				bracket.valid = true;
				static_cast<void>(Minimization::BrentMinimize(evaluate, bracket, tol));	// evaluate keeps the best step
			}
			return {bestStep, bestValue};
		}
	};


} // namespace MML::Optimization
#endif // MML_OPTIMIZATION_LINE_SEARCH_H
