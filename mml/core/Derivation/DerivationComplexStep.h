///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        DerivationComplexStep.h                                             ///
///  Description: Complex-step derivative method                                      ///
///               f'(x) = Im[f(x + ih)] / h                                          ///
///               Works with any callable accepting Complex arguments                 ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see LICENSE.md)                                         ///
///                                                                                   ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_DERIVATION_COMPLEX_STEP_H
#define MML_DERIVATION_COMPLEX_STEP_H

#include <mml/MMLBase.h>
#include <mml/MMLNumericValidation.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <type_traits>
#include <utility>

namespace MML
{
	namespace Derivation
	{
		///////////////////////////////////////////////////////////////////////////////////
		///                     Complex-step derivative method                           ///
		///                                                                              ///
		///  The complex-step method computes derivatives using:                         ///
		///      f'(x) = Im[f(x + ih)] / h                                              ///
		///                                                                              ///
		///  Advantages over finite differences:                                         ///
		///  - No subtractive cancellation (no f(x+h) - f(x))                           ///
		///  - Step size h can be extremely small (e.g. 1e-100)                          ///
		///  - Accuracy limited only by function's analytic continuation                 ///
		///  - Essentially exact for analytic functions                                  ///
		///                                                                              ///
		///  Limitations:                                                                ///
		///  - Requires function to accept std::complex<Real> arguments                  ///
		///  - Function must be analytic (satisfy Cauchy-Riemann equations)               ///
		///  - Cannot use with IRealFunction (Real-only interface)                       ///
		///  - Operations inside f must handle complex arithmetic (use std::sin,         ///
		///    std::cos, std::exp, etc. — NOT C math.h functions)                        ///
		///                                                                              ///
		///  Usage:                                                                      ///
		///      auto f = [](Complex z) { return z*z*z + Complex(2.0)*z; };              ///
		///      Real deriv = Derivation::ComplexStep(f, 1.0);  // f'(1) = 5            ///
		///                                                                              ///
		///  Reference: Squire & Trapp (1998), "Using Complex Variables to Estimate      ///
		///             Derivatives of Real Functions"                                   ///
		///////////////////////////////////////////////////////////////////////////////////

		/// @brief Compute first derivative using the complex-step method.
		/// @tparam F Callable type accepting Complex and returning Complex
		/// @param f Function to differentiate (must accept Complex arguments)
		/// @param x Point at which to evaluate the derivative
		/// @param h Step size (can be extremely small for double)
		/// @return Approximation of f'(x)
		template<typename F>
		static Real ComplexStep(F&& f, Real x, Real h = Precision::ComplexStepH)
		{
			ValidateStepSize(h, "ComplexStep");
			ValidateFinite(x, "ComplexStep point");
			Complex z(x, h);
			Complex fz = f(z);
			if (!IsFiniteValue(fz))
				throw NumericalMethodError("ComplexStep: non-finite function value");
			int valueExponent = 0, stepExponent = 0;
			const Real valueMantissa = std::frexp(fz.imag(), &valueExponent);
			const Real stepMantissa = std::frexp(h, &stepExponent);
			const Real derivative = std::scalbn(valueMantissa / stepMantissa, valueExponent - stepExponent);
			if (!std::isfinite(derivative))
				throw NumericalMethodError("ComplexStep: non-finite derivative result");
			return derivative;
		}

		/// @brief Compute second derivative using the complex-step method.
		///
		/// Uses steps along the diagonal of the complex plane (Lai & Crassidis, 2008):
		///   f''(x) = Im[f(x + d) + f(x - d)] / h^2,   d = h * (1 + i) / sqrt(2),   error O(h^4)
		///
		/// Unlike the first derivative it is not free of cancellation: the imaginary parts of the two
		/// values nearly cancel, so the rounding error is about epsilon * |f'(x)| / h and a tiny step is wrong.
		/// (The textbook formula 2 * [f(x) - Re f(x + ih)] / h^2 is worse: its error is epsilon * |f(x)| / h^2.)
		///
		/// @tparam F Callable type accepting Complex and returning Complex
		/// @param f Function to differentiate (must accept Complex arguments)
		/// @param x Point at which to evaluate the second derivative
		/// @param h Step size (about epsilon^(1/5) times the scale of x is best)
		/// @return Approximation of f''(x)
		template<typename F>
		static Real ComplexStep2(F&& f, Real x, Real h)
		{
			ValidateStepSize(h, "ComplexStep2");
			ValidateFinite(x, "ComplexStep2 point");
			const Real h2 = h * h;
			if (!std::isfinite(h2) || h2 == 0)
				throw NumericalMethodError("ComplexStep2: unrepresentable squared step");
			const Real offset = h * std::sqrt(Real(0.5));
			const Complex forward = f(Complex(x + offset, offset));
			if (!IsFiniteValue(forward))
				throw NumericalMethodError("ComplexStep2: non-finite function value");
			const Complex backward = f(Complex(x - offset, -offset));
			if (!IsFiniteValue(backward))
				throw NumericalMethodError("ComplexStep2: non-finite function value");
			const Real derivative = (forward.imag() + backward.imag()) / h2;
			if (!std::isfinite(derivative))
				throw NumericalMethodError("ComplexStep2: non-finite derivative result");
			return derivative;
		}

		/// @brief Second derivative with the default step, Precision::ComplexStepH2 * max(1, |x|)
		template<typename F>
		static Real ComplexStep2(F&& f, Real x)
		{
			ValidateFinite(x, "ComplexStep2 point");
			return ComplexStep2(std::forward<F>(f), x, Precision::ComplexStepH2 * std::max(Real(1), std::abs(x)));
		}

	} // namespace Derivation
} // namespace MML

#endif // MML_DERIVATION_COMPLEX_STEP_H
