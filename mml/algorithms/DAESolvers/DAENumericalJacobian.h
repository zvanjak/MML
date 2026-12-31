///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        DAENumericalJacobian.h                                              ///
///  Description: Adapter that provides numerical Jacobians for DAE systems           ///
///               Wraps any IODESystemDAE to satisfy IODESystemDAEWithJacobian        ///
///               using 4th-order central finite differences                          ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see LICENSE.md)                                         ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_DAE_NUMERICAL_JACOBIAN_H
#define MML_DAE_NUMERICAL_JACOBIAN_H

#include <mml/interfaces/IODESystemDAE.h>
#include <mml/base/Vector/Vector.h>
#include <mml/base/Matrix/Matrix.h>

#include <cmath>
#include <limits>

namespace MML {

	/// @brief Adapter that wraps any IODESystemDAE and provides numerical Jacobians.
	///
	/// Computes the four Jacobian matrices (∂f/∂x, ∂f/∂y, ∂g/∂x, ∂g/∂y)
	/// via 4th-order central finite differences, allowing DAE systems without
	/// analytical Jacobians to be used with all implicit DAE solvers.
	///
	/// Uses the stencil: f'(x) ≈ (-f(x+2h) + 8f(x+h) - 8f(x-h) + f(x-2h)) / (12h)
	///
	/// The step adapts to the size of each variable and to the domain of the equations: it is
	/// checked against half the step and reduced until both agree. A Jacobian column usually takes
	/// 8 function evaluations regardless of the output dimension, 16 for variables below 0.1.
	/// A step given to the constructor is used as it is, with 4 evaluations per column.
	///
	/// @example
	/// @code
	/// // System without analytical Jacobians
	/// class MyDAE : public IODESystemDAE {
	///     int getDiffDim() const override { return 2; }
	///     int getAlgDim() const override { return 1; }
	///     void diffEqs(...) const override { /* ... */ }
	///     void algConstraints(...) const override { /* ... */ }
	/// };
	///
	/// MyDAE system;
	/// DAESystemNumericalJacobian wrapped(system);
	/// auto result = SolveDAEBackwardEuler(wrapped, t0, x0, y0, tEnd, config);
	/// @endcode
	class DAESystemNumericalJacobian : public IODESystemDAEWithJacobian
	{
		const IODESystemDAE& _system;
		Real _h;

	public:
		/// @brief Construct adapter wrapping a DAE system.
		/// @param system The DAE system to wrap (must outlive this adapter)
		/// @param h Step size for finite differences (0 = adapt it to each variable)
		explicit DAESystemNumericalJacobian(const IODESystemDAE& system, Real h = 0.0)
			: _system(system), _h(h) {}

		//=========================================================================
		//                     Forwarded base interface
		//=========================================================================

		int getDiffDim() const override { return _system.getDiffDim(); }
		int getAlgDim() const override { return _system.getAlgDim(); }

		void diffEqs(Real t, const Vector<Real>& x, const Vector<Real>& y,
		             Vector<Real>& dxdt) const override
		{
			_system.diffEqs(t, x, y, dxdt);
		}

		void algConstraints(Real t, const Vector<Real>& x, const Vector<Real>& y,
		                    Vector<Real>& g) const override
		{
			_system.algConstraints(t, x, y, g);
		}

		std::string getDiffVarName(int i) const override { return _system.getDiffVarName(i); }
		std::string getAlgVarName(int i) const override { return _system.getAlgVarName(i); }

		//=========================================================================
		//         Numerical Jacobians via 4th-order central differences
		//=========================================================================

		/// @brief Compute ∂f/∂x numerically (nDiff × nDiff matrix).
		void jacobian_fx(Real t, const Vector<Real>& x, const Vector<Real>& y,
		                 Matrix<Real>& df_dx) const override
		{
			const int nDiff = getDiffDim();
			differentiate(x, magnitude(x, y), nDiff, [&](const Vector<Real>& point, Vector<Real>& values) {
				_system.diffEqs(t, point, y, values);
			}, [&](int i, int j, Real value) { df_dx(i, j) = value; });
		}

		/// @brief Compute ∂f/∂y numerically (nDiff × nAlg matrix).
		void jacobian_fy(Real t, const Vector<Real>& x, const Vector<Real>& y,
		                 Matrix<Real>& df_dy) const override
		{
			const int nDiff = getDiffDim();
			differentiate(y, magnitude(x, y), nDiff, [&](const Vector<Real>& point, Vector<Real>& values) {
				_system.diffEqs(t, x, point, values);
			}, [&](int i, int j, Real value) { df_dy(i, j) = value; });
		}

		/// @brief Compute ∂g/∂x numerically (nAlg × nDiff matrix).
		void jacobian_gx(Real t, const Vector<Real>& x, const Vector<Real>& y,
		                 Matrix<Real>& dg_dx) const override
		{
			const int nAlg = getAlgDim();
			differentiate(x, magnitude(x, y), nAlg, [&](const Vector<Real>& point, Vector<Real>& values) {
				_system.algConstraints(t, point, y, values);
			}, [&](int i, int j, Real value) { dg_dx(i, j) = value; });
		}

		/// @brief Compute ∂g/∂y numerically (nAlg × nAlg matrix).
		void jacobian_gy(Real t, const Vector<Real>& x, const Vector<Real>& y,
		                 Matrix<Real>& dg_dy) const override
		{
			const int nAlg = getAlgDim();
			differentiate(y, magnitude(x, y), nAlg, [&](const Vector<Real>& point, Vector<Real>& values) {
				_system.algConstraints(t, x, point, values);
			}, [&](int i, int j, Real value) { dg_dy(i, j) = value; });
		}

		/// @brief Compute all four Jacobians efficiently.
		///
		/// Optimized: computes ∂f/∂x and ∂g/∂x together (shared x-perturbation),
		/// then ∂f/∂y and ∂g/∂y together (shared y-perturbation).
		void allJacobians(Real t, const Vector<Real>& x, const Vector<Real>& y,
		                  Matrix<Real>& df_dx, Matrix<Real>& df_dy,
		                  Matrix<Real>& dg_dx, Matrix<Real>& dg_dy) const override
		{
			const int nDiff = getDiffDim(), nAlg = getAlgDim();
			Vector<Real> f(nDiff), g(nAlg);
			auto evaluate = [&](const Vector<Real>& pointX, const Vector<Real>& pointY, Vector<Real>& values) {
				_system.diffEqs(t, pointX, pointY, f);
				_system.algConstraints(t, pointX, pointY, g);
				for (int i = 0; i < nDiff; ++i) values[i] = f[i];
				for (int i = 0; i < nAlg; ++i) values[nDiff + i] = g[i];
			};
			differentiate(x, magnitude(x, y), nDiff + nAlg, [&](const Vector<Real>& point, Vector<Real>& values) { evaluate(point, y, values); },
				[&](int i, int j, Real value) { (i < nDiff ? df_dx(i, j) : dg_dx(i - nDiff, j)) = value; });
			differentiate(y, magnitude(x, y), nDiff + nAlg, [&](const Vector<Real>& point, Vector<Real>& values) { evaluate(x, point, values); },
				[&](int i, int j, Real value) { (i < nDiff ? df_dy(i, j) : dg_dy(i - nDiff, j)) = value; });
		}

	private:
		/// Derivatives of all outputs with respect to one variable, with their estimated errors. The error is
		/// infinite where the derivative is not finite, and where the output did not change: a step that
		/// disappears in the rounding of the other terms looks like a derivative of zero.
		struct Column {
			Vector<Real> value, error;
		};

		/// Size of the terms that an equation may add up, at least 1. It tells how many digits of a small
		/// step survive: a constraint is near zero although its terms are not.
		static Real magnitude(const Vector<Real>& x, const Vector<Real>& y)
		{
			Real size = 1;
			for (Real value : x) size = std::max(size, std::abs(value));
			for (Real value : y) size = std::max(size, std::abs(value));
			return size;
		}

		/// 4th-order central difference with step h.
		/// @param terms Size of the terms in the equations, for the rounding errors
		template<class Evaluate>
		static Column difference(Evaluate& evaluate, Vector<Real>& point, int j, int outputs, Real h, Real terms = 0)
		{
			Vector<Real> p2h(outputs), ph(outputs), mh(outputs), m2h(outputs);
			const Real original = point[j];
			point[j] = original + 2 * h; evaluate(point, p2h);
			point[j] = original + h;     evaluate(point, ph);
			point[j] = original - h;     evaluate(point, mh);
			point[j] = original - 2 * h; evaluate(point, m2h);
			point[j] = original;
			Column column{Vector<Real>(outputs), Vector<Real>(outputs)};
			for (int i = 0; i < outputs; ++i) {
				const bool unchanged = std::isfinite(ph[i]) && p2h[i] == ph[i] && ph[i] == mh[i] && mh[i] == m2h[i];
				column.value[i] = unchanged ? Real(0) : (-p2h[i] + 8 * ph[i] - 8 * mh[i] + m2h[i]) / (12 * h);
				column.error[i] = unchanged ? std::numeric_limits<Real>::infinity()
					: std::numeric_limits<Real>::epsilon() * (std::abs(ph[i]) + std::abs(mh[i]) + terms) / h;	// rounding
			}
			return column;
		}

		/// Shrinks the step, starting at firstStep, until halving it does not change the derivatives.
		template<class Evaluate>
		static Column refine(Evaluate& evaluate, Vector<Real>& point, int j, int outputs, Real firstStep, Real terms)
		{
			constexpr int maxRefinements = 16;
			constexpr Real shrink = Real(1) / 8;
			const Real accuracy = std::sqrt(std::numeric_limits<Real>::epsilon());
			Column best{Vector<Real>(outputs), Vector<Real>(outputs)};
			for (int i = 0; i < outputs; ++i) {
				best.value[i] = std::numeric_limits<Real>::quiet_NaN();
				best.error[i] = std::numeric_limits<Real>::infinity();
			}
			Real h = firstStep;
			for (int k = 0; k < maxRefinements && point[j] + h / 2 != point[j]; ++k, h *= shrink) {
				const Column coarse = difference(evaluate, point, j, outputs, h, terms);
				const Column fine = difference(evaluate, point, j, outputs, h / 2, terms);
				bool done = true;
				for (int i = 0; i < outputs; ++i) {
					const Real error = std::abs(fine.value[i] - coarse.value[i]) + fine.error[i];
					if (std::isfinite(error) && error < best.error[i]) {
						best.value[i] = fine.value[i];
						best.error[i] = error;
					} else if (fine.value[i] == 0 && coarse.value[i] == 0 && std::isnan(best.value[i])) {
						best.value[i] = 0;		// no change at all
					}
					// Once rounding dominates, a smaller step only makes it worse.
					done = done && !std::isnan(best.value[i]) &&
						(best.error[i] <= accuracy * std::abs(best.value[i]) || best.error[i] <= 4 * fine.error[i]);
				}
				if (done) break;
			}
			return best;
		}

		template<class Evaluate, class Store>
		void differentiate(const Vector<Real>& at, Real terms, int outputs, Evaluate&& evaluate, Store&& store) const
		{
			const Real unitStep = std::pow(std::numeric_limits<Real>::epsilon(), MML::Real(0.2));
			Vector<Real> point = at;
			for (int j = 0; j < point.size(); ++j) {
				if (_h > 0) {
					const Column column = difference(evaluate, point, j, outputs, _h);
					for (int i = 0; i < outputs; ++i) store(i, j, column.value[i]);
					continue;
				}
				// The variable may be small because of its units, or be passing through zero. Its own size is the
				// safer step; the unit step is used where it agrees and is more accurate.
				const Real size = std::abs(point[j]);
				Column best = refine(evaluate, point, j, outputs, unitStep * (size > 0 ? size : Real(1)), size > 0 && size < Real(0.1) ? terms : Real(0));
				if (size > 0 && size < Real(0.1)) {
					const Column unit = refine(evaluate, point, j, outputs, unitStep, 0);
					for (int i = 0; i < outputs; ++i) {
						const bool agrees = !std::isfinite(best.error[i]) || std::abs(unit.value[i] - best.value[i]) <= 3 * best.error[i];
						if (agrees && unit.error[i] < best.error[i]) best.value[i] = unit.value[i];
					}
				}
				for (int i = 0; i < outputs; ++i) store(i, j, best.value[i]);
			}
		}
	};

} // namespace MML

#endif // MML_DAE_NUMERICAL_JACOBIAN_H
