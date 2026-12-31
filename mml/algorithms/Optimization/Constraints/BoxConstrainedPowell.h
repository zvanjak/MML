///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        Optimization/Constraints/BoxConstrainedPowell.h                     ///
///  Description: Conservative box-constrained Powell wrapper                         ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see LICENSE.md)                                         ///
///                                                                                   ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_BOX_CONSTRAINED_POWELL_H
#define MML_BOX_CONSTRAINED_POWELL_H

#include <mml/algorithms/Optimization/Constraints/BoundConstraints.h>
#include <mml/algorithms/Optimization/Multidim/Powell.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>

namespace MML::Optimization
{
	/// @brief Powell's direction set method within bounds.
	///
	/// The line searches end at the bounds, so the objective is only evaluated within them. A starting
	/// point outside is moved to the nearest point within.
	class BoxConstrainedPowell
	{
		MultidimOptimizationConfig _config;

		void validateConfig() const
		{
			ValidateMultidimTolerance(_config.tolerance, "BoxConstrainedPowell tolerance");
			if (_config.max_iterations <= 0)
				throw MultidimOptimizationInputError("BoxConstrainedPowell max_iterations must be positive");
		}

	public:
		BoxConstrainedPowell() = default;
		explicit BoxConstrainedPowell(const MultidimOptimizationConfig& config)
			: _config(config)
		{
			validateConfig();
		}

		const MultidimOptimizationConfig& config() const noexcept { return _config; }

		template<int N>
		MultidimOptimizationResult Minimize(const IScalarFunction<N>& func, const VectorN<Real, N>& start,
																				const BoundConstraints& bounds) const {
			validateConfig();
			bounds.Project(start); // dimension validation
			ValidateVectorFinite<N>(start, "BoxConstrainedPowell starting point");
			AlgorithmTimer timer;

			VectorN<Real, N> projectedStart = bounds.Project(start);
			Powell optimizer(_config.tolerance, _config.max_iterations);
			Matrix<Real> directions = Matrix<Real>::Identity(N);
			auto minimizeLine = [&](const IScalarFunction<N>& objective, VectorN<Real, N>& p, Real f, VectorN<Real, N>& xi) {
				const VectorN<Real, N> from = p;
				// Projection only removes rounding errors at the bounds
				auto pointAt = [&](Real t) { return bounds.Project(from + xi * t); };
				Real tMin = -std::numeric_limits<Real>::infinity(), tMax = std::numeric_limits<Real>::infinity();
				for (int i = 0; i < N; ++i) {
					if (xi[i] == 0) continue;
					const Real toLower = (bounds.lower(i) - from[i]) / xi[i], toUpper = (bounds.upper(i) - from[i]) / xi[i];
					tMin = std::max(tMin, std::min(toLower, toUpper));
					tMax = std::min(tMax, std::max(toLower, toUpper));
				}
				const auto [step, value] = LineMinimizer::MinimizeWithin(
					[&](Real t) { return objective(pointAt(t)); }, f, tMin, tMax, _config.tolerance);
				p = pointAt(step);
				xi = p - from;
				return value;
			};
			MultidimOptimizationResult result = optimizer.MinimizeAlongLines<N>(func, projectedStart, directions, minimizeLine,
				[&](const VectorN<Real, N>& point) { return bounds.IsFeasible(point, 0); });
			result.algorithm_name = "BoxConstrainedPowell";
			result.elapsed_time_ms = timer.elapsed_ms();
			if (!result.converged) {
				result.status = AlgorithmStatus::MaxIterationsExceeded;
				result.error_message = "Box-constrained Powell did not converge within " + std::to_string(_config.max_iterations) + " iterations";
			}
			return result;
		}
	};

	template<int N>
	MultidimOptimizationResult BoxConstrainedPowellMinimize(const IScalarFunction<N>& func, const VectorN<Real, N>& start,
																													const BoundConstraints& bounds,
																													const MultidimOptimizationConfig& config = MultidimOptimizationConfig()) {
		BoxConstrainedPowell optimizer(config);
		return optimizer.Minimize(func, start, bounds);
	}
}

#endif // MML_BOX_CONSTRAINED_POWELL_H
