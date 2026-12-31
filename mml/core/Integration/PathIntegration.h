///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        PathIntegration.h                                                   ///
///  Description: Line/path integrals along parametric curves                         ///
///               Scalar and vector field integration along paths                     ///
///                                                                                   ///
///  Features:    - Parametric curve arc length computation                           ///
///               - Curve mass with density function                                  ///
///               - Line integrals of scalar fields: ∫_C f(r) ds                     ///
///               - Line integrals of vector fields: ∫_C F·dr (work integrals)       ///
///                                                                                   ///
///  Usage:                                                                           ///
///    // Arc length of helix from t=0 to t=2π                                        ///
///    Real len = PathIntegration::ParametricCurveLength<3>(helix, 0, 2*PI);                ///
///                                                                                   ///
///    // Work done by force field F along path C                                     ///
///    Real work = PathIntegration::LineIntegral(F, curve, t1, t2);                   ///
///                                                                                   ///
///  Mathematical Background:                                                         ///
///    Arc length:     L = ∫_a^b |r'(t)| dt                                          ///
///    Scalar line:    ∫_C f ds = ∫_a^b f(r(t)) |r'(t)| dt                           ///
///    Vector line:    ∫_C F·dr = ∫_a^b F(r(t))·r'(t) dt                             ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see LICENSE.md)                                         ///
///                                                                                   ///
///////////////////////////////////////////////////////////////////////////////////////////
#ifndef MML_PATH_INTEGRATION_H
#define MML_PATH_INTEGRATION_H

#include <mml/MMLBase.h>
#include <utility>

#include <mml/interfaces/IFunction.h>

#include <mml/base/Vector/Vector.h>
#include <mml/base/BaseUtils.h>

#include <mml/core/Derivation.h>
#include <mml/core/Derivation/DerivativeProviders.h>
#include <mml/core/Derivation/AdaptiveDerivative.h>
#include <mml/core/Integration.h>
#include <mml/core/Integration/NodeDerivative.h>

#include <mml/core/Fields/FieldOperations.h>

#include <algorithm>
#include <array>
#include <type_traits>
#include <vector>

namespace MML
{
	///////////////////////////////////////////////////////////////////////////
	///                         PathIntegration                             ///
	///////////////////////////////////////////////////////////////////////////
	/// @brief Static class for computing line/path integrals along curves
	/// 
	/// Provides methods for:
	/// - Computing arc length of parametric curves
	/// - Computing mass along curves with varying density
	/// - Line integrals of scalar fields (∫_C f ds)
	/// - Line integrals of vector fields (∫_C F·dr) - work integrals
	///
	/// The default is an adaptive Gauss-Kronrod rule: it divides the curve where it changes quickly, and it needs the
	/// curve only inside the requested range. Callers may select a classic IntegrationMethod instead.
	///
	/// Tangents come from the curve if it implements ICurveDerivativeProvider, otherwise from its points.
	///
	/// @see IParametricCurve, IScalarFunction, IVectorFunction
	///////////////////////////////////////////////////////////////////////////
	class PathIntegration
	{
	private:
		//////////////////////////////////////////////////////////////////
		// Helper functors for converting path integrals to 1D integrals
		//////////////////////////////////////////////////////////////////

		/// @brief Tangent r'(t), evaluating the curve only in [lower, upper]
		template<int N>
		static VectorN<Real, N> Tangent(const IParametricCurve<N>& curve, Real t, Real lower, Real upper)
		{
			const decltype(Derivation::DeriveCurve<N>) standard = Derivation::NDer4;
			if (dynamic_cast<const ICurveDerivativeProvider<N>*>(&curve) || Derivation::DeriveCurve<N> != standard)
				return Differential::CurveDerivative<N>(curve, t, 1);
			if (lower == upper) return VectorN<Real, N>{};
			return Derivation::AdaptiveDerivativeInside<N>(curve, t, {Real(1), std::abs(t), upper - lower}, lower, upper).value;
		}

		/// @brief Helper for arc length: |r'(t)|
		/// @details Computes the speed (magnitude of tangent) at parameter t
		template<int N>
		class HelperCurveLen : public IRealFunction
		{
			const IParametricCurve<N>& _curve;
			Real _lower, _upper;
		public:
			HelperCurveLen(const IParametricCurve<N>& curve, Real a, Real b) : _curve(curve), _lower(std::min(a, b)), _upper(std::max(a, b)) {}

			Real operator()(Real t) const
			{
				auto tangent_vec = Tangent<N>(_curve, t, _lower, _upper);
				return tangent_vec.NormL2();
			}
		};

		/// @brief Helper for curve mass: ρ(t) * |r'(t)|
		/// @details Integrand for mass computation with density function
		template<int N>
		class HelperCurveMass : public IRealFunction
		{
			const IParametricCurve<N>& _curve;
			const IRealFunction& _density;	
			Real _lower, _upper;
		public:
			HelperCurveMass(const IParametricCurve<N>& curve, const IRealFunction &density, Real a, Real b) 
				: _curve(curve), _density(density), _lower(std::min(a, b)), _upper(std::max(a, b)) {}

			Real operator()(Real t) const
			{
				auto tangent_vec = Tangent<N>(_curve, t, _lower, _upper);
				return tangent_vec.NormL2() * _density(t);
			}
		};

		/// @brief Helper for scalar field line integral: f(r(t)) * |r'(t)|
		/// @details Converts ∫_C f ds to ∫_a^b f(r(t))|r'(t)| dt
		template<int N>
		class HelperLineIntegralScalarFunc : public IRealFunction
		{
			const IScalarFunction<N>& _scalar_field;
			const IParametricCurve<N>& _curve;
			Real _lower, _upper;
		public:
			HelperLineIntegralScalarFunc(const IScalarFunction<N>& scalarField, const IParametricCurve<N>& curve, Real a, Real b) 
					: _scalar_field(scalarField), _curve(curve), _lower(std::min(a, b)), _upper(std::max(a, b)) {}

			Real operator()(Real t) const
			{
				auto tangent_vec = Tangent<N>(_curve, t, _lower, _upper);
				auto field_val = _scalar_field(_curve(t));
				return field_val * tangent_vec.NormL2();
			}
		};

		/// @brief Helper for vector field line integral: F(r(t)) · r'(t)
		/// @details Converts ∫_C F·dr to ∫_a^b F(r(t))·r'(t) dt
		template<int N>
		class HelperLineIntegralVectorFunc : public IRealFunction
		{
			const IVectorFunction<N>& _vector_field;
			const IParametricCurve<N>& _curve;
			Real _lower, _upper;
		public:
			HelperLineIntegralVectorFunc(const IVectorFunction<N>& vectorField, const IParametricCurve<N>& curve, Real a, Real b) 
					: _vector_field(vectorField), _curve(curve), _lower(std::min(a, b)), _upper(std::max(a, b)) {}

			Real operator()(Real t) const
			{
				return EvaluateWithAbsoluteScale(t).first;
			}

			std::pair<Real, Real> EvaluateWithAbsoluteScale(Real t) const
			{
				auto tangent_vec = Tangent<N>(_curve, t, _lower, _upper);
				auto field_vec = _vector_field(_curve(t));
				return {Utils::ScalarProduct<N>(tangent_vec, field_vec),
					IntegrationDetail::Product({tangent_vec.NormL2(), field_vec.NormL2()})};
			}
		};

		//////////////////////////////////////////////////////////////////
		// Adaptive rule
		//////////////////////////////////////////////////////////////////

		/// Part of the range. Divisions are the ends inside the curve, not at the ends of the range.
		struct Interval {
			Real from, to;
			bool fromIsDivision = false, toIsDivision = false;
		};

		struct IntervalEstimate : public IntegrationDetail::CellEstimate<Real> {
			Real magnitude = 0;		///< Integral of |field| |tangent|
			IntervalEstimate(Real integral, Real error, Real floor, Real absolute)
				: CellEstimate(integral, error, floor), magnitude(absolute) {}
		};

		/// Contribution to the integral, and how strongly it depends on the tangent (the size of the field).
		struct Contribution {
			Real value, field;
		};

		template<int N>
		using Points = std::array<VectorN<Real, N>, IntegrationDetail::NodeRule::Count>;

		template<int N>
		static VectorN<Real, N> NodeTangent(const Points<N>& points, const IntegrationDetail::NodeRule::Row& weights)
		{
			// Relative to the center, so that a curve far from the origin loses no digits
			const auto& center = points[points.size() / 2];
			VectorN<Real, N> tangent{};
			for (size_t j = 0; j < points.size(); ++j)
				if (weights[j] != 0) tangent += weights[j] * (points[j] - center);
			return tangent;
		}

		/// Distance between the end of the interpolating polynomial and that of the curve
		template<int N>
		static Real Gap(const VectorN<Real, N>& end, const Points<N>& points, bool atStart)
		{
			const auto& weights = IntegrationDetail::NodeRule::Get().atEnd;
			VectorN<Real, N> difference{};
			for (size_t j = 0; j < points.size(); ++j)
				difference += weights[atStart ? points.size() - 1 - j : j] * (points[j] - end);
			return difference.NormL2();
		}

		/// @param field (t, point) -> field there
		/// @param combine (field, tangent) -> Contribution
		template<int N, class Field, class Combine>
		static IntervalEstimate EvaluateInterval(const IParametricCurve<N>& curve, const ICurveDerivativeProvider<N>* provider,
			const Interval& interval, int& evaluations, bool needsPoints, Field&& field, Combine&& combine)
		{
			const auto& rule = IntegrationDetail::NodeRule::Get();
			const Real center = std::midpoint(interval.from, interval.to);
			const Real half = IntegrationDetail::HalfWidth(interval.from, interval.to);
			auto evaluate = [&](Real t) {
				const auto point = curve(t);
				for (int k = 0; k < N; ++k) IntegrationDetail::RequireFinite(point[k], "Path integration curve");
				return point;
			};

			Points<N> points;
			Real size = 0, extent = 0;
			if (needsPoints || !provider)
				for (int i = 0; i < rule.Count; ++i) {
					points[i] = evaluate(center + half * rule.nodes[i]);
					size = std::max(size, points[i].NormL2());
				}
			evaluations += rule.Count;
			for (const auto& point : points) extent = std::max(extent, (point - points[rule.Count / 2]).NormL2());

			// The derivative is taken along the interval from -1 to 1, so its width does not appear
			Real kronrod = 0, gauss = 0, gaussSameTangent = 0, magnitude = 0, rounding = 0, largestField = 0;
			for (int i = 0; i < rule.Count; ++i) {
				const Real t = center + half * rule.nodes[i];
				const auto value = field(t, points[i]);
				const VectorN<Real, N> tangent = provider ? half * provider->EvaluateDerivative(t, 1)
					: NodeTangent<N>(points, rule.fromKronrod[i]);
				const auto [contribution, fieldSize] = combine(value, tangent);
				IntegrationDetail::RequireFinite(contribution, "Path integration integrand");
				kronrod += rule.kronrodWeights[i] * contribution;
				gaussSameTangent += rule.gaussWeights[i] * contribution;
				magnitude += rule.kronrodWeights[i] * fieldSize * tangent.NormL2();
				rounding += rule.kronrodWeights[i] * IntegrationDetail::NodeTangentRounding * fieldSize * size;
				largestField = std::max(largestField, fieldSize);

				// The Gauss rule takes the derivative from its own nodes. Otherwise the two rules would agree for a
				// constant field even where the points do not show the shape of the curve.
				if (!provider && rule.gaussWeights[i] != 0)
					gauss += rule.gaussWeights[i] * combine(value, NodeTangent<N>(points, rule.fromGauss[i])).value;
			}

			// At a corner one of the differences can be small by chance, so both count
			Real difference = std::abs(kronrod - gaussSameTangent);
			if (provider || extent == 0) rounding = 0;
			if (!provider) {
				difference += std::abs(kronrod - gauss);
				// A corner between the last node and the end would go unnoticed, but there the polynomial misses the curve
				Real gap = 0;
				if (interval.fromIsDivision) gap += Gap<N>(evaluate(interval.from), points, true);
				if (interval.toIsDivision) gap += Gap<N>(evaluate(interval.to), points, false);
				if (gap > 10 * Constants::Eps * size) // tol-ok: rounding of the interpolated point
					difference += gap * largestField;
			}
			const Real floor = Precision::IntegrationRoundoffFloorScale * (magnitude + rounding);
			return {kronrod, std::max(difference, floor), floor, magnitude};
		}

		template<int N, class Field, class Combine>
		static IntegrationResult IntegrateAdaptive(const IParametricCurve<N>& curve, Real a, Real b, Real eps,
			bool needsPoints, const char* name, Field&& field, Combine&& combine)
		{
			ValidateBounds(a, b, "Path integration");
			ValidateTolerance(eps, "Path integration");
			AlgorithmTimer timer;
			IntegrationResult result(0, 0, 0, true, true);
			int evaluations = 0;
			if (a != b) {
				const auto* provider = dynamic_cast<const ICurveDerivativeProvider<N>*>(&curve);
				auto evaluate = [&](const Interval& interval) {
					const auto estimate = EvaluateInterval<N>(curve, provider, interval, evaluations, needsPoints, field, combine);
					result.function_evaluations = evaluations;
					return estimate;
				};
				auto split = [](const Interval& interval, const auto&) {
					if (!IntegrationDetail::CanHalve(interval.from, interval.to, IntegrationDetail::NodeRule::Get().nodes.back()))
						return std::vector<Interval>{};
					const Real middle = std::midpoint(interval.from, interval.to);
					return std::vector<Interval>{{interval.from, middle, interval.fromIsDivision, true},
						{middle, interval.to, true, interval.toIsDivision}};
				};
				// A requested accuracy below the rounding errors cannot be met
				const Real relative = std::max(eps, provider ? 4 * Precision::IntegrationRoundoffFloorScale
					: IntegrationDetail::NodeTangentAccuracy);
				IntegrationDetail::RefineCells(result, std::vector<Interval>{{a, b}}, evaluate, split, Real(0), relative,
					Precision::IntegrationMaxDepth, Precision::IntegrationMaxEvaluations, IntegrationDetail::NodeRule::Count);
			}
			result.algorithm_name = name;
			result.elapsed_time_ms = timer.elapsed_ms();
			return result;
		}

	public:
		///////////////////////////////////////////////////////////////////////
		///                     Arc Length Computation                      ///
		///////////////////////////////////////////////////////////////////////

		/// @brief Compute the arc length of a parametric curve
		/// 
		/// Computes L = ∫_a^b |r'(t)| dt adaptively.
		///
		/// @tparam N Dimension of the curve (2 or 3 typically)
		/// @param curve The parametric curve r(t)
		/// @param a Starting parameter value
		/// @param b Ending parameter value
		/// @param eps Desired relative precision (default: LineIntegralPrecision)
		/// @return IntegrationResult with arc length as value (use .value; check converged)
		///
		/// @par Example:
		/// @code
		/// // Length of a helix: r(t) = (cos(t), sin(t), t/2π), t ∈ [0, 2π]
		/// ParametricCurve<3> helix([](Real t) {
		///     return VectorN<3>({cos(t), sin(t), t/(2*PI)});
		/// });
		/// Real length = PathIntegration::ParametricCurveLength<3>(helix, 0, 2*PI);
		/// // length ≈ 2π√(1 + 1/(4π²)) for one turn
		/// @endcode
		template<int N>
		static IntegrationResult ParametricCurveLengthDetailed(const IParametricCurve<N>& curve, const Real a, const Real b,
			const Real eps = Defaults::LineIntegralPrecision)
		{
			const auto bounds = std::minmax(a, b);
			return IntegrateAdaptive<N>(curve, bounds.first, bounds.second, eps, false, "ParametricCurveLength",
				[](Real, const auto&) { return Real(1); },
				[](Real, const auto& tangent) { return Contribution{tangent.NormL2(), 1}; });
		}

		template<int N>
		static Real ParametricCurveLength(const IParametricCurve<N>& curve, const Real a, const Real b,
			const Real eps = Defaults::LineIntegralPrecision)
		{
			return ParametricCurveLengthDetailed<N>(curve, a, b, eps).ValueOrThrow("ParametricCurveLength");
		}

		/// @brief Arc length with an explicitly selected integration method
		/// @param method Integration method to use
		/// @param eps Desired relative precision (ignored by fixed-order methods)
		template<int N>
		static IntegrationResult ParametricCurveLengthDetailed(const IParametricCurve<N>& curve, const Real a, const Real b,
			IntegrationMethod method, const Real eps = Defaults::TrapezoidIntegrationEPS)
		{
			HelperCurveLen<N> helper(curve, a, b);
			const auto bounds = std::minmax(a, b);
			return IntegrateCore(helper, bounds.first, bounds.second, method, eps);
		}

		template<int N>
		static Real ParametricCurveLength(const IParametricCurve<N>& curve, const Real a, const Real b,
			IntegrationMethod method, const Real eps = Defaults::TrapezoidIntegrationEPS)
		{
			return ParametricCurveLengthDetailed<N>(curve, a, b, method, eps).ValueOrThrow("ParametricCurveLength");
		}
		
		///////////////////////////////////////////////////////////////////////
		///                     Curve Mass Computation                      ///
		///////////////////////////////////////////////////////////////////////

		/// @brief Compute mass of a wire with variable density
		/// 
		/// Computes M = ∫_a^b ρ(t) |r'(t)| dt where ρ is the linear density.
		///
		/// @tparam N Dimension of the curve
		/// @param curve The parametric curve r(t) representing the wire
		/// @param density Linear density function ρ(t) [mass per unit length]
		/// @param a Starting parameter value
		/// @param b Ending parameter value
		/// @param eps Desired relative precision (default: LineIntegralPrecision)
		/// @return IntegrationResult with total mass as value (use .value; check converged)
		///
		/// @par Physical interpretation:
		/// For a wire bent along curve C with density ρ, the mass element
		/// is dm = ρ ds where ds = |r'(t)| dt is the arc length element.
		///
		/// @par Example:
		/// @code
		/// // Wire along unit circle with density ρ(t) = 1 + sin(t)
		/// ParametricCurve<2> circle([](Real t) {
		///     return VectorN<2>({cos(t), sin(t)});
		/// });
		/// RealFunction density([](Real t) { return 1 + sin(t); });
		/// Real mass = PathIntegration::ParametricCurveMass<2>(circle, density, 0, 2*PI);
		/// @endcode
		template<int N>
		static IntegrationResult ParametricCurveMassDetailed(const IParametricCurve<N>& curve, const IRealFunction &density,
													const Real a, const Real b, const Real eps = Defaults::LineIntegralPrecision)
		{
			const auto bounds = std::minmax(a, b);
			return IntegrateAdaptive<N>(curve, bounds.first, bounds.second, eps, false, "ParametricCurveMass",
				[&](Real t, const auto&) { return density(t); },
				[](Real value, const auto& tangent) { return Contribution{value * tangent.NormL2(), std::abs(value)}; });
		}

		template<int N>
		static Real ParametricCurveMass(const IParametricCurve<N>& curve, const IRealFunction &density,
													const Real a, const Real b, const Real eps = Defaults::LineIntegralPrecision)
		{
			return ParametricCurveMassDetailed<N>(curve, density, a, b, eps).ValueOrThrow("ParametricCurveMass");
		}

		/// @brief Mass of a wire with an explicitly selected integration method
		/// @param method Integration method to use
		/// @param eps Desired relative precision (ignored by fixed-order methods)
		template<int N>
		static IntegrationResult ParametricCurveMassDetailed(const IParametricCurve<N>& curve, const IRealFunction &density, 
													const Real a, const Real b, IntegrationMethod method,
													const Real eps = Defaults::TrapezoidIntegrationEPS)
		{
			HelperCurveMass<N> helper(curve, density, a, b);
			const auto bounds = std::minmax(a, b);
			return IntegrateCore(helper, bounds.first, bounds.second, method, eps);
		}

		template<int N>
		static Real ParametricCurveMass(const IParametricCurve<N>& curve, const IRealFunction &density, 
													const Real a, const Real b, IntegrationMethod method,
													const Real eps = Defaults::TrapezoidIntegrationEPS)
		{
			return ParametricCurveMassDetailed<N>(curve, density, a, b, method, eps).ValueOrThrow("ParametricCurveMass");
		}

		///////////////////////////////////////////////////////////////////////
		///                   Scalar Field Line Integral                    ///
		///////////////////////////////////////////////////////////////////////

		/// @brief Line integral of a scalar field over a curve
		/// 
		/// Computes ∫_C f ds = ∫_{t1}^{t2} f(r(t)) |r'(t)| dt
		///
		/// @param scalarField Scalar field f: ℝ³ → ℝ to integrate
		/// @param curve Parametric curve C: [t1,t2] → ℝ³
		/// @param t1 Starting parameter value
		/// @param t2 Ending parameter value
		/// @param eps Desired relative precision (default: WorkIntegralPrecision)
		/// @return IntegrationResult with line integral value (use .value; check converged)
		///
		/// @par Physical interpretation:
		/// If f represents a scalar quantity (temperature, density, etc.),
		/// this integral gives the "accumulated" value along the path,
		/// weighted by path length.
		///
		/// @par Example:
		/// @code
		/// // Integrate temperature field T(x,y,z) = x² + y² along helix
		/// ScalarFunction<3> temperature([](const VectorN<3>& p) {
		///     return p[0]*p[0] + p[1]*p[1];
		/// });
		/// Real total = PathIntegration::LineIntegral(temperature, helix, 0, 2*PI);
		/// @endcode
		static IntegrationResult LineIntegralDetailed(const IScalarFunction<3>& scalarField, const IParametricCurve<3>& curve, 
														 const Real t1, const Real t2, const Real eps = Defaults::WorkIntegralPrecision)
		{
			const auto bounds = std::minmax(t1, t2);
			return IntegrateAdaptive<3>(curve, bounds.first, bounds.second, eps, true, "LineIntegral",
				[&](Real, const auto& point) { return scalarField(point); },
				[](Real value, const auto& tangent) { return Contribution{value * tangent.NormL2(), std::abs(value)}; });
		}

		static Real LineIntegral(const IScalarFunction<3>& scalarField, const IParametricCurve<3>& curve, 
														 const Real t1, const Real t2, const Real eps = Defaults::WorkIntegralPrecision)
		{
			return LineIntegralDetailed(scalarField, curve, t1, t2, eps).ValueOrThrow("LineIntegral");
		}

		/// @brief Line integral of a scalar field using an explicitly selected integration method
		/// @param method Integration method to use
		/// @param eps Desired relative precision (ignored by fixed-order methods)
		static IntegrationResult LineIntegralDetailed(const IScalarFunction<3>& scalarField, const IParametricCurve<3>& curve,
												 const Real t1, const Real t2, IntegrationMethod method,
												 const Real eps = Defaults::WorkIntegralPrecision)
		{
			HelperLineIntegralScalarFunc<3> helper(scalarField, curve, t1, t2);
			const auto bounds = std::minmax(t1, t2);
			return IntegrateCore(helper, bounds.first, bounds.second, method, eps);
		}

		static Real LineIntegral(const IScalarFunction<3>& scalarField, const IParametricCurve<3>& curve,
												 const Real t1, const Real t2, IntegrationMethod method,
												 const Real eps = Defaults::WorkIntegralPrecision)
		{
			return LineIntegralDetailed(scalarField, curve, t1, t2, method, eps).ValueOrThrow("LineIntegral");
		}

		///////////////////////////////////////////////////////////////////////
		///                   Vector Field Line Integral                    ///
		///////////////////////////////////////////////////////////////////////

		/// @brief Line integral of a vector field over a curve (work integral)
		/// 
		/// Computes ∫_C F·dr = ∫_{t1}^{t2} F(r(t))·r'(t) dt
		///
		/// @param vectorField Vector field F: ℝ³ → ℝ³ to integrate
		/// @param curve Parametric curve C: [t1,t2] → ℝ³
		/// @param t1 Starting parameter value
		/// @param t2 Ending parameter value
		/// @param eps Desired relative precision (default: LineIntegralPrecision)
		/// @return IntegrationResult with work integral value (use .value; check converged)
		///
		/// @par Physical interpretation:
		/// This computes the work done by force field F moving a particle
		/// along curve C. Also known as circulation when curve is closed.
		///
		/// @par Conservative fields:
		/// If F = ∇φ (gradient of potential), then ∫_C F·dr = φ(B) - φ(A)
		/// (path-independent, depends only on endpoints).
		///
		/// @par Example:
		/// @code
		/// // Work done by gravitational field F = -mg k̂ along parabolic path
		/// VectorFunction<3> gravity([](const VectorN<3>& p) {
		///     return VectorN<3>({0, 0, -9.81});  // F = -g in z-direction
		/// });
		/// // Path: projectile motion r(t) = (v₀t, 0, -½gt²)
		/// ParametricCurve<3> path([](Real t) {
		///     return VectorN<3>({10*t, 0, -0.5*9.81*t*t});
		/// });
		/// Real work = PathIntegration::LineIntegral(gravity, path, 0, 2);
		/// @endcode
		///
		/// @note For circulation of vector fields, ensure curve is closed:
		///       r(t1) = r(t2). For conservative fields, result will be ≈ 0.
		static IntegrationResult LineIntegralDetailed(const IVectorFunction<3>& vectorField, const IParametricCurve<3>& curve, 
														 const Real t1, const Real t2, const Real eps = Defaults::LineIntegralPrecision)
		{
			return IntegrateAdaptive<3>(curve, t1, t2, eps, true, "LineIntegral",
				[&](Real, const auto& point) { return vectorField(point); },
				[](const auto& value, const auto& tangent) {
					return Contribution{Utils::ScalarProduct<3>(tangent, value), value.NormL2()};
				});
		}

		static Real LineIntegral(const IVectorFunction<3>& vectorField, const IParametricCurve<3>& curve, 
														 const Real t1, const Real t2, const Real eps = Defaults::LineIntegralPrecision)
		{
			return LineIntegralDetailed(vectorField, curve, t1, t2, eps).ValueOrThrow("LineIntegral");
		}

		/// @brief Line integral of a vector field using an explicitly selected integration method
		/// @param method Integration method to use
		/// @param eps Desired relative precision (ignored by fixed-order methods)
		static IntegrationResult LineIntegralDetailed(const IVectorFunction<3>& vectorField, const IParametricCurve<3>& curve,
												 const Real t1, const Real t2, IntegrationMethod method,
												 const Real eps = Defaults::LineIntegralPrecision)
		{
			HelperLineIntegralVectorFunc<3> helper(vectorField, curve, t1, t2);
			return IntegrationDetail::ConfiguredAxis(helper, t1, t2, method, eps, {});
		}

		static Real LineIntegral(const IVectorFunction<3>& vectorField, const IParametricCurve<3>& curve,
												 const Real t1, const Real t2, IntegrationMethod method,
												 const Real eps = Defaults::LineIntegralPrecision)
		{
			return LineIntegralDetailed(vectorField, curve, t1, t2, method, eps).ValueOrThrow("LineIntegral");
		}
	};

} // end namespace MML

#endif // MML_PATH_INTEGRATION_H
