///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///  File:        DerivativeProviders.h                                               ///
///  Description: Optional Real-valued derivative capabilities and dispatch            ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                         ///
///  License:     MIT License (see LICENSE.md)                                           ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_DERIVATIVE_PROVIDERS_H
#define MML_DERIVATIVE_PROVIDERS_H

#include <mml/core/Derivation.h>
#include <mml/core/Derivation/AdaptiveDerivative.h>
#include <mml/base/Matrix/MatrixNM.h>
#include <array>
#include <cmath>
#include <limits>

namespace MML {
	template<int N>
	class ICurveDerivativeProvider {
	public:
		virtual ~ICurveDerivativeProvider() = default;
		virtual VectorN<Real, N> EvaluateDerivative(Real t, int order) const = 0;
	};

	template<int N>
	class IScalarDerivativeProvider {
	public:
		virtual ~IScalarDerivativeProvider() = default;
		virtual Real EvaluatePartial(const VectorN<Real, N>& pos, int axis) const = 0;
		virtual Real EvaluateSecondPartial(const VectorN<Real, N>& pos, int axis1, int axis2) const = 0;
	};

	template<int N>
	class IVectorDerivativeProvider {
	public:
		virtual ~IVectorDerivativeProvider() = default;
		virtual Real EvaluateComponentPartial(const VectorN<Real, N>& pos, int component, int axis) const = 0;
	};

	template<int N>
	struct MetricJet {
		MatrixNM<Real, N, N> value;
		std::array<MatrixNM<Real, N, N>, N> first;
		// second[a][b](i,j) = partial_a partial_b g_ij.
		std::array<std::array<MatrixNM<Real, N, N>, N>, N> second;
	};

	template<int N>
	class IMetricJetProvider {
	public:
		virtual ~IMetricJetProvider() = default;
		virtual MetricJet<N> EvaluateMetricJet(const VectorN<Real, N>& pos) const = 0;
	};
} // namespace MML

namespace MML::Differential {
	namespace Detail {
		/// A point of a curve or surface, NaN where it is not defined. The adaptive differences do not use such points.
		template<int N, class Evaluation>
		VectorN<Real, N> PointOrNaN(Evaluation&& evaluate) {
			try {
				return evaluate();
			}
			catch (const MMLException&) {
				VectorN<Real, N> undefined;
				for (int i = 0; i < N; ++i) undefined[i] = std::numeric_limits<Real>::quiet_NaN();
				return undefined;
			}
		}

		/// First derivative with an adaptive step. It is one-sided at an end of [lower, upper], if f is not
		/// defined beyond it.
		template<int N, class Function>
		VectorN<Real, N> FirstParameterDerivative(Function&& f, Real t, const Derivation::DerivativeScales& scales,
			Real lower, Real upper) {
			const auto derivative = Derivation::AdaptiveFirstDerivative<N>(f, t, scales).value;
			bool defined = true;
			for (int i = 0; i < N; ++i) defined = defined && std::isfinite(derivative[i]);
			if (defined || !(lower <= t && t <= upper))
				return derivative;
			return Derivation::AdaptiveDerivativeInside<N>(f, t, scales, lower, upper).value;
		}
	}

	/// Derivative of the curve: exact if the curve provides it, otherwise differences that find their own step,
	/// because the parameter can have any unit. A function that the user has assigned to Derivation::DeriveCurve
	/// and the like is still used.
	template<int N>
	VectorN<Real, N> CurveDerivative(const IParametricCurve<N>& curve, Real t, int order) {
		if (order < 1 || order > 3)
			throw DomainError("CurveDerivative requires order 1, 2 or 3");
		if (const auto* provider = dynamic_cast<const ICurveDerivativeProvider<N>*>(&curve))
			return provider->EvaluateDerivative(t, order);
		const decltype(Derivation::DeriveCurve<N>) standardFirst = Derivation::NDer4;
		const decltype(Derivation::DeriveCurveSec<N>) standardSecond = Derivation::NSecDer4;
		const decltype(Derivation::DeriveCurveThird<N>) standardThird = Derivation::NThirdDer4;
		if (order == 1 && Derivation::DeriveCurve<N> != standardFirst)
			return Derivation::DeriveCurve<N>(curve, t, nullptr);
		if (order == 2 && Derivation::DeriveCurveSec<N> != standardSecond)
			return Derivation::DeriveCurveSec<N>(curve, t, nullptr);
		if (order == 3 && Derivation::DeriveCurveThird<N> != standardThird)
			return Derivation::DeriveCurveThird<N>(curve, t, nullptr);

		const auto sample = [&](Real parameter) { return Detail::PointOrNaN<N>([&] { return curve(parameter); }); };
		const Real lower = curve.getMinT(), upper = curve.getMaxT();
		const Derivation::DerivativeScales scales{Real(1), std::abs(t), upper - lower};
		if (order == 1)
			return Detail::FirstParameterDerivative<N>(sample, t, scales, lower, upper);
		if (order == 2)
			return Derivation::AdaptiveSecondDerivative<N>(sample, t, sample(t), scales).value;
		return Derivation::AdaptiveThirdDerivative<N>(sample, t, scales).value;
	}

	/// Partial derivatives of a surface by differences that find their own step, because each parameter can have
	/// any unit. Points where the surface is not defined are not used.
	template<int N>
	class SurfacePartials {
		const IParametricSurfaceRect<N>& _surface;
		Real _u, _w;
		Derivation::DerivativeScales _scalesU, _scalesW;

		VectorN<Real, N> Sample(Real u, Real w) const {
			return Detail::PointOrNaN<N>([&] { return _surface(u, w); });
		}

	public:
		SurfacePartials(const IParametricSurfaceRect<N>& surface, Real u, Real w)
			: _surface(surface), _u(u), _w(w)
			, _scalesU{Real(1), std::abs(u), surface.getMaxU() - surface.getMinU()}
			, _scalesW{Real(1), std::abs(w), surface.getMaxW() - surface.getMinW()} {}

		VectorN<Real, N> U() const {
			return Detail::FirstParameterDerivative<N>([&](Real u) { return Sample(u, _w); }, _u, _scalesU,
				_surface.getMinU(), _surface.getMaxU());
		}
		VectorN<Real, N> W() const {
			return Detail::FirstParameterDerivative<N>([&](Real w) { return Sample(_u, w); }, _w, _scalesW,
				_surface.getMinW(), _surface.getMaxW());
		}
		VectorN<Real, N> UU() const {
			return Derivation::AdaptiveSecondDerivative<N>([&](Real u) { return Sample(u, _w); }, _u, Sample(_u, _w), _scalesU).value;
		}
		VectorN<Real, N> WW() const {
			return Derivation::AdaptiveSecondDerivative<N>([&](Real w) { return Sample(_u, w); }, _w, Sample(_u, _w), _scalesW).value;
		}
		/// The second derivatives along the two diagonals (scaleU, scaleW) and (scaleU, -scaleW) differ by
		/// 4 scaleU scaleW times the mixed derivative.
		VectorN<Real, N> UW() const {
			const auto join = [](const VectorN<Real, N>& first, const VectorN<Real, N>& second) {
				VectorN<Real, 2 * N> both;
				for (int i = 0; i < N; ++i) {
					both[i] = first[i];
					both[N + i] = second[i];
				}
				return both;
			};
			const auto point = Sample(_u, _w);
			const auto center = join(point, point);
			auto best = Derivation::Detail::NoDerivative<N>();
			for (Real scaleU : _scalesU)
				for (Real scaleW : _scalesW) {
					const auto diagonal = Derivation::AdaptiveSecondDerivative<2 * N>([&](Real s) {
						return join(Sample(_u + s * scaleU, _w + s * scaleW), Sample(_u + s * scaleU, _w - s * scaleW));
					}, Real(0), center, {Real(1)});
					Derivation::AdaptiveDerivativeResult<N> mixed;
					for (int i = 0; i < N; ++i) {
						mixed.value[i] = (diagonal.value[i] - diagonal.value[N + i]) / 4 / scaleU / scaleW;
						mixed.error[i] = (diagonal.error[i] + diagonal.error[N + i]) / 4 / scaleU / scaleW;
					}
					Derivation::Detail::PreferAgreeing(best, mixed);
				}
			return Derivation::Detail::MarkMissing(best).value;
		}
	};

	// Derivatives of fields: exact if the field provides them, otherwise differences that find their own step. A
	// function that the user has assigned to Derivation::DerivePartial and the like is still used.

	template<int N>
	Real ScalarPartial(const IScalarFunction<N>& f, const VectorN<Real, N>& pos, const Derivation::FieldAxis& axis) {
		if (const auto* provider = dynamic_cast<const IScalarDerivativeProvider<N>*>(&f))
			return provider->EvaluatePartial(pos, axis.index);
		const decltype(Derivation::DerivePartial<N>) standard = Derivation::NDer4Partial;
		if (Derivation::DerivePartial<N> != standard) return Derivation::DerivePartial<N>(f, axis.index, pos, nullptr);
		return Derivation::AdaptivePartial<N>(f, pos, axis).value[0];
	}

	template<int N>
	Real ScalarPartial(const IScalarFunction<N>& f, int axis, const VectorN<Real, N>& pos) {
		return ScalarPartial<N>(f, pos, Derivation::FieldAxis::Cartesian<N>(pos, axis));
	}

	template<int N>
	VectorN<Real, N> ScalarGradient(const IScalarFunction<N>& f, const VectorN<Real, N>& pos,
		const std::array<Derivation::FieldAxis, N>& axes) {
		const decltype(Derivation::DerivePartialAll<N>) standard = Derivation::NDer4PartialByAll;
		if (Derivation::DerivePartialAll<N> != standard && !dynamic_cast<const IScalarDerivativeProvider<N>*>(&f))
			return Derivation::DerivePartialAll<N>(f, pos, nullptr);
		VectorN<Real, N> result;
		for (int i = 0; i < N; ++i)
			result[i] = ScalarPartial<N>(f, pos, axes[i]);
		return result;
	}

	template<int N>
	VectorN<Real, N> ScalarGradient(const IScalarFunction<N>& f, const VectorN<Real, N>& pos) {
		return ScalarGradient<N>(f, pos, Derivation::FieldAxis::AllCartesian<N>(pos));
	}

	/// Second derivative along one axis
	template<int N>
	Real ScalarSecondPartial(const IScalarFunction<N>& f, const VectorN<Real, N>& pos, const Derivation::FieldAxis& axis) {
		if (const auto* provider = dynamic_cast<const IScalarDerivativeProvider<N>*>(&f))
			return provider->EvaluateSecondPartial(pos, axis.index, axis.index);
		const decltype(Derivation::DeriveSecPartial<N>) standard = Derivation::NSecDer4Partial;
		if (Derivation::DeriveSecPartial<N> != standard)
			return Derivation::DeriveSecPartial<N>(f, axis.index, axis.index, pos, nullptr);
		return Derivation::AdaptiveSecondPartial<N>(f, pos, f(pos), axis).value[0];
	}

	/// @note Mixed derivatives use differences with a fixed step.
	template<int N>
	Real ScalarSecondPartial(const IScalarFunction<N>& f, int a, int b, const VectorN<Real, N>& pos) {
		if (a == b) return ScalarSecondPartial<N>(f, pos, Derivation::FieldAxis::Cartesian<N>(pos, a));
		if (const auto* provider = dynamic_cast<const IScalarDerivativeProvider<N>*>(&f))
			return provider->EvaluateSecondPartial(pos, a, b);
		return Derivation::DeriveSecPartial<N>(f, a, b, pos, nullptr);
	}

	template<int N>
	Real VectorPartial(const IVectorFunction<N>& f, int component, const VectorN<Real, N>& pos, const Derivation::FieldAxis& axis) {
		if (const auto* provider = dynamic_cast<const IVectorDerivativeProvider<N>*>(&f))
			return provider->EvaluateComponentPartial(pos, component, axis.index);
		const decltype(Derivation::DeriveVecPartial<N>) standard = Derivation::NDer4Partial;
		if (Derivation::DeriveVecPartial<N> != standard)
			return Derivation::DeriveVecPartial<N>(f, component, axis.index, pos, nullptr);
		return Derivation::AdaptivePartial<N>([&](const auto& x) { return f(x)[component]; }, pos, axis).value[0];
	}

	template<int N>
	Real VectorPartial(const IVectorFunction<N>& f, int component, int axis, const VectorN<Real, N>& pos) {
		return VectorPartial<N>(f, component, pos, Derivation::FieldAxis::Cartesian<N>(pos, axis));
	}
} // namespace MML::Differential
#endif
