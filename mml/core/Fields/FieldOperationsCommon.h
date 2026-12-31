///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        FieldOperationsCommon.h                                             ///
///  Description: Shared configuration and helpers for field differential operations  ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see LICENSE.md)                                         ///
///                                                                                   ///
///////////////////////////////////////////////////////////////////////////////////////////

#if !defined MML_FIELD_OPERATIONS_COMMON_H
#define MML_FIELD_OPERATIONS_COMMON_H

#include <mml/MMLBase.h>

#include <mml/interfaces/IFunction.h>

#include <mml/base/Geometry/Geometry.h>
#include <mml/base/Vector/VectorN.h>
#include <mml/base/Vector/VectorTypes3D.h>
#include <mml/base/Matrix/MatrixNM.h>
#include <mml/base/Matrix/Matrix.h>
#include <mml/base/Function.h>
#include <mml/base/Tensor.h>

#include <mml/core/Derivation.h>
#include <mml/core/Derivation/AdaptiveDerivative.h>
#include <mml/core/MetricTensor.h>
#include <mml/MMLSingularityHandling.h>
#include <mml/base/AlgorithmTypes.h>

#include <array>
#include <cmath>
#include <limits>
#include <optional>
#include <type_traits>
#include <utility>

namespace MML
{
	/******************************************************************************/
	/*****               Field Operation Configuration                       *****/
	/******************************************************************************/

	/// Configuration for field differential operations (gradient, divergence, curl, Laplacian).
	///
	/// Extends EvaluationConfigBase with derivative order selection.
	/// Field operations are non-iterative evaluations that internally use numerical
	/// differentiation, so derivative accuracy is the primary tunable parameter.
	struct FieldOperationConfig : public EvaluationConfigBase {
		/// Derivative order for internal numerical differentiation.
		/// 0 = exact derivatives if the field provides them, otherwise differences that find their own step.
		/// 1, 2, 4, 6, 8 = stencil of this order with a fixed step: faster, but wrong close to a singularity.
		/// Laplacians support only 0, 2, 4 (including their first partials).
		int derivative_order = 0;
	};

	/******************************************************************************/
	/*****               Field Operation Detail Helpers                      *****/
	/******************************************************************************/

	namespace FieldOperationDetail
	{
		using Derivation::AdaptivePartial;
		using Derivation::AdaptiveSecondPartial;
		using Derivation::FieldAxis;

		template<typename Value>
		void SetUnavailable(Value& value) {
			if constexpr (std::is_arithmetic_v<Value>)
				value = NoEstimate;
			else
				for (int i = 0; i < value.size(); ++i)
					value[i] = NoEstimate;
		}

		template<typename Value>
		void CheckFinite(const Value& value, bool enabled) {
			if (!enabled) return;
			if constexpr (std::is_arithmetic_v<Value>) {
				if (!std::isfinite(value))
					throw NumericalMethodError("Field operation - nonfinite sample or arithmetic result");
			} else
				for (int i = 0; i < value.size(); ++i)
					CheckFinite(value[i], true);
		}

		inline void ValidateOrder(int order, bool secondDerivatives) {
			if (secondDerivatives) {
				if (order != 0 && order != 2 && order != 4)
					throw ArgumentError("Laplacian derivative_order must be 0, 2, or 4");
			} else if (order != 0 && order != 1 && order != 2 && order != 4 && order != 6 && order != 8)
				throw ArgumentError("Field operation derivative_order must be 0, 1, 2, 4, 6, or 8");
		}

		template<typename Value>
		void CheckEstimate(const Value& value) {
			if constexpr (std::is_arithmetic_v<Value>) {
				if (!std::isnan(value)) {
					CheckFinite(value, true);
					if (value < 0)
						throw NumericalMethodError("Field operation - negative error estimate");
				}
			} else
				for (int i = 0; i < value.size(); ++i)
					CheckEstimate(value[i]);
		}

		template<typename ResultType, typename ComputeFn>
		ResultType ExecuteFieldDetailed(const char* algorithm_name,
		                                const FieldOperationConfig& config,
		                                ComputeFn&& compute, bool secondDerivatives = false)
		{
			AlgorithmTimer timer;
			int func_evals = 0;
			ResultType result = MakeEvaluationSuccessResult<ResultType>(algorithm_name);
			SetUnavailable(result.error);
			auto execute = [&]() {
				ValidateOrder(config.derivative_order, secondDerivatives);
				compute(result, func_evals);
				CheckFinite(result.value, config.check_finite);
				if (config.check_finite)
					CheckEstimate(result.error);
				result.function_evaluations = func_evals;
				result.elapsed_time_ms = timer.elapsed_ms();
				return result;
			};
			auto failure = [&](AlgorithmStatus status, const std::exception& ex) {
				auto failed = MakeEvaluationFailureResult<ResultType>(status, ex.what(), algorithm_name, func_evals);
				SetUnavailable(failed.value);
				SetUnavailable(failed.error);
				failed.elapsed_time_ms = timer.elapsed_ms();
				return failed;
			};

			if (config.exception_policy == EvaluationExceptionPolicy::Propagate)
				return execute();
			try {
				return execute();
			}
			catch (const DomainError& ex) {
				return failure(AlgorithmStatus::InvalidInput, ex);
			}
			catch (const NumericInputError& ex) {
				return failure(AlgorithmStatus::InvalidInput, ex);
			}
			catch (const ArgumentError& ex) {
				return failure(AlgorithmStatus::InvalidInput, ex);
			}
			catch (const NumericalMethodError& ex) {
				return failure(AlgorithmStatus::NumericalInstability, ex);
			}
			catch (const std::invalid_argument& ex) {
				return failure(AlgorithmStatus::InvalidInput, ex);
			}
			catch (const std::exception& ex) {
				return failure(AlgorithmStatus::AlgorithmSpecificFailure, ex);
			}
		}

		template<int N, typename Function, typename... Indices>
		Real FirstPartial(const Function& f, const VectorN<Real, N>& pos, int order, Real* error, Indices... indices) {
			switch (order) {
			case 1: return Derivation::NDer1Partial<N>(f, indices..., pos, error);
			case 2: return Derivation::NDer2Partial<N>(f, indices..., pos, error);
			case 0:
			case 4: return Derivation::NDer4Partial<N>(f, indices..., pos, error);
			case 6: return Derivation::NDer6Partial<N>(f, indices..., pos, error);
			case 8: return Derivation::NDer8Partial<N>(f, indices..., pos, error);
			default: throw ArgumentError("Unsupported field derivative order");
			}
		}

		// Scoped adapters let the plain coordinate formulas share configured derivatives
		// without treating derivative-provider calls as field operator() evaluations.
		template<int N>
		class ScalarSampling final : public IScalarFunction<N>, public IScalarDerivativeProvider<N> {
			const IScalarFunction<N>& _source;
			const FieldOperationConfig& _config;
			int& _evaluations;
			const IScalarDerivativeProvider<N>* _provider;
			mutable std::optional<Real> _center;	// field at the point of the adaptive derivatives

			Real Unchecked(const VectorN<Real, N>& p) const { ++_evaluations; return _source(p); }
			bool IsAdaptive() const { return !_provider && _config.derivative_order == 0; }
			Real Center(const VectorN<Real, N>& p) const {
				if (!_center) _center = (*this)(p);
				return *_center;
			}
			Real Accept(const Derivation::AdaptiveDerivativeResult<1>& derivative, Real& error) const {
				CheckFinite(derivative.value, _config.check_finite);
				error = derivative.error[0];
				return derivative.value[0];
			}
		public:
			mutable VectorN<Real, N> firstErrors{};
			mutable MatrixNM<Real, N, N> secondErrors{};
			ScalarSampling(const IScalarFunction<N>& source, const VectorN<Real, N>& pos,
			               const FieldOperationConfig& config, int& evaluations)
				: _source(source), _config(config), _evaluations(evaluations),
				  _provider(config.derivative_order == 0 ? dynamic_cast<const IScalarDerivativeProvider<N>*>(&source) : nullptr) {
				Singularity::RequireFiniteCoordinates<N>(pos, "Field operation");
			}
			bool HasEstimate() const { return _config.estimate_error && !_provider; }
			Real operator()(const VectorN<Real, N>& p) const override {
				++_evaluations;
				const Real value = _source(p);
				CheckFinite(value, _config.check_finite);
				return value;
			}
			Real EvaluatePartial(const VectorN<Real, N>& p, int axis) const override {
				Real error = 0;
				const Real value = _provider ? _provider->EvaluatePartial(p, axis)
					: FirstPartial<N>(*this, p, _config.derivative_order, HasEstimate() ? &error : nullptr, axis);
				firstErrors[axis] = std::abs(error);
				CheckFinite(value, _config.check_finite);
				CheckFinite(error, _config.check_finite);
				return value;
			}
			/// All derivatives of one operation are taken at the same point.
			Real Partial(const VectorN<Real, N>& p, const FieldAxis& axis) const {
				if (!IsAdaptive()) return EvaluatePartial(p, axis.index);
				if (_config.check_finite) static_cast<void>(Center(p));
				return Accept(AdaptivePartial<N>([&](const auto& x) { return Unchecked(x); }, p, axis), firstErrors[axis.index]);
			}
			Real SecondPartial(const VectorN<Real, N>& p, const FieldAxis& axis) const {
				if (!IsAdaptive()) return EvaluateSecondPartial(p, axis.index, axis.index);
				return Accept(AdaptiveSecondPartial<N>([&](const auto& x) { return Unchecked(x); }, p, Center(p), axis),
					secondErrors(axis.index, axis.index));
			}
			Real EvaluateSecondPartial(const VectorN<Real, N>& p, int a, int b) const override {
				Real error = 0;
				Real value;
				if (_provider) value = _provider->EvaluateSecondPartial(p, a, b);
				else if (_config.derivative_order == 2)
					value = Derivation::NSecDer2Partial<N>(*this, a, b, p, HasEstimate() ? &error : nullptr);
				else
					value = Derivation::NSecDer4Partial<N>(*this, a, b, p, HasEstimate() ? &error : nullptr);
				secondErrors(a,b) = std::abs(error);
				CheckFinite(value, _config.check_finite);
				CheckFinite(error, _config.check_finite);
				return value;
			}
		};

		template<int N>
		class VectorSampling final : public IVectorFunction<N>, public IVectorDerivativeProvider<N> {
			const IVectorFunction<N>& _source;
			const FieldOperationConfig& _config;
			int& _evaluations;
			const IVectorDerivativeProvider<N>* _provider;
			mutable bool _centerChecked = false;

			bool IsAdaptive() const { return !_provider && _config.derivative_order == 0; }
		public:
			mutable MatrixNM<Real, N, N> errors{};
			VectorSampling(const IVectorFunction<N>& source, const VectorN<Real, N>& pos,
			               const FieldOperationConfig& config, int& evaluations)
				: _source(source), _config(config), _evaluations(evaluations),
				  _provider(config.derivative_order == 0 ? dynamic_cast<const IVectorDerivativeProvider<N>*>(&source) : nullptr) {
				Singularity::RequireFiniteCoordinates<N>(pos, "Field operation");
			}
			bool HasEstimate() const { return _config.estimate_error && !_provider; }
			VectorN<Real, N> operator()(const VectorN<Real, N>& p) const override {
				++_evaluations;
				const auto value = _source(p);
				CheckFinite(value, _config.check_finite);
				return value;
			}
			Real EvaluateComponentPartial(const VectorN<Real, N>& p, int component, int axis) const override {
				Real error = 0;
				const Real value = _provider ? _provider->EvaluateComponentPartial(p, component, axis)
					: FirstPartial<N>(*this, p, _config.derivative_order, HasEstimate() ? &error : nullptr, component, axis);
				errors(component,axis) = std::abs(error);
				CheckFinite(value, _config.check_finite);
				CheckFinite(error, _config.check_finite);
				return value;
			}
			/// All derivatives of one operation are taken at the same point.
			Real Partial(const VectorN<Real, N>& p, int component, const FieldAxis& axis) const {
				if (!IsAdaptive()) return EvaluateComponentPartial(p, component, axis.index);
				if (_config.check_finite && !_centerChecked) {
					static_cast<void>((*this)(p));
					_centerChecked = true;
				}
				const auto derivative = AdaptivePartial<N>([&](const auto& x) { ++_evaluations; return _source(x)[component]; }, p, axis);
				CheckFinite(derivative.value, _config.check_finite);
				errors(component, axis.index) = derivative.error[0];
				return derivative.value[0];
			}
		};

		/// Partial derivatives for the field operations: as configured for a Detailed operation, otherwise as in
		/// Differential.
		template<int N>
		Real ScalarPartial(const IScalarFunction<N>& f, const VectorN<Real, N>& pos, const FieldAxis& axis) {
			if (const auto* sampling = dynamic_cast<const ScalarSampling<N>*>(&f)) return sampling->Partial(pos, axis);
			return Differential::ScalarPartial<N>(f, pos, axis);
		}

		template<int N>
		Real ScalarSecondPartial(const IScalarFunction<N>& f, const VectorN<Real, N>& pos, const FieldAxis& axis) {
			if (const auto* sampling = dynamic_cast<const ScalarSampling<N>*>(&f)) return sampling->SecondPartial(pos, axis);
			return Differential::ScalarSecondPartial<N>(f, pos, axis);
		}

		template<int N>
		Real VectorPartial(const IVectorFunction<N>& f, int component, const VectorN<Real, N>& pos, const FieldAxis& axis) {
			if (const auto* sampling = dynamic_cast<const VectorSampling<N>*>(&f)) return sampling->Partial(pos, component, axis);
			return Differential::VectorPartial<N>(f, component, pos, axis);
		}

		template<int N>
		VectorN<Real, N> Partials(const IScalarFunction<N>& f, const VectorN<Real, N>& pos, const std::array<FieldAxis, N>& axes) {
			if (dynamic_cast<const ScalarSampling<N>*>(&f)) {
				VectorN<Real, N> result;
				for (int i = 0; i < N; ++i) result[i] = ScalarPartial<N>(f, pos, axes[i]);
				return result;
			}
			return Differential::ScalarGradient<N>(f, pos, axes);
		}

		template<int N>
		VectorN<Real, N> CartesianPartials(const IScalarFunction<N>& f, const VectorN<Real, N>& pos) {
			return Partials<N>(f, pos, FieldAxis::AllCartesian<N>(pos));
		}
	} // namespace FieldOperationDetail
}

#endif
