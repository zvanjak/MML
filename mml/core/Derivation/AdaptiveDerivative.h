///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        AdaptiveDerivative.h                                                ///
///  Description: First and second derivatives that find their own step               ///
///               (extrapolated differences, Ridders' method)                         ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see LICENSE.md)                                        ///
///                                                                                   ///
///////////////////////////////////////////////////////////////////////////////////////////

#if !defined MML_DERIVATION_ADAPTIVE_H
#define MML_DERIVATION_ADAPTIVE_H

#include <mml/MMLBase.h>
#include <mml/base/Vector/VectorN.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <initializer_list>
#include <limits>
#include <utility>

namespace MML::Derivation
{
	/// Lengths on which a function may change, in ascending order. The smallest one is the most reliable;
	/// a larger one is used only if it agrees and has a smaller error.
	class DerivativeScales
	{
		std::array<Real, 3> _values{};
		int _count = 0;
	public:
		/// Zeros and scales close to a smaller one are left out; they would only repeat the same work.
		DerivativeScales(std::initializer_list<Real> scales) {
			std::array<Real, 3> sorted{};
			int count = 0;
			for (Real scale : scales)
				if (scale > 0 && std::isfinite(scale) && count < 3) sorted[count++] = scale;
			// Unused entries are zero and come first. Three exchanges, because GCC 15 warns about std::sort here.
			if (sorted[1] < sorted[0]) std::swap(sorted[0], sorted[1]);
			if (sorted[2] < sorted[1]) std::swap(sorted[1], sorted[2]);
			if (sorted[1] < sorted[0]) std::swap(sorted[0], sorted[1]);
			for (Real scale : sorted)
				if (scale > 0 && (_count == 0 || scale / 10 > _values[_count - 1])) _values[_count++] = scale;
		}
		const Real* begin() const { return _values.data(); }
		const Real* end() const { return _values.data() + _count; }
	};

	/// Derivative with the estimated error of each component. Both are NaN if there is no finite derivative.
	template<int M>
	struct AdaptiveDerivativeResult
	{
		VectorN<Real, M> value;
		VectorN<Real, M> error;
	};

	namespace Detail
	{
		enum class DifferenceKind { CentralFirst, CentralSecond, CentralThird, Forward, Backward };

		/// Extrapolates differences to step 0 (Ridders' method, see Numerical Recipes 5.7). Each component keeps
		/// the entry of the table with the smallest estimated error; the error is infinite if there is none.
		/// @param firstStep Largest distance from x at which f is evaluated (half of it for CentralThird)
		/// @param center f(x); not used by CentralFirst and CentralThird
		template<int M, class Function>
		AdaptiveDerivativeResult<M> ExtrapolateDifferences(Function& f, Real x, Real firstStep, DifferenceKind kind,
			const VectorN<Real, M>& center) {
			// The powers of the ratio are not simple fractions, so that a periodic function is not always met
			// at the same phase.
			constexpr Real stepRatio = Real(1.43);
			constexpr int maxSteps = 45, maxColumns = 7;
			const bool central = kind != DifferenceKind::Forward && kind != DifferenceKind::Backward;

			AdaptiveDerivativeResult<M> best;
			for (int i = 0; i < M; ++i) {
				best.value[i] = std::numeric_limits<Real>::quiet_NaN();
				best.error[i] = std::numeric_limits<Real>::infinity();
			}
			std::array<VectorN<Real, M>, maxColumns + 1> row, nextRow;
			std::array<Real, maxColumns + 1> steps{};		// steps[c] belongs to the entry c rows up
			int rows = 0;

			Real step = firstStep;
			for (int k = 0; k < maxSteps; ++k, step /= stepRatio) {
				// The distance after rounding
				const volatile Real moved = kind == DifferenceKind::Backward ? x - step : x + step;
				const Real h = std::abs(moved - x);
				if (!(h > 0) || !std::isfinite(h) || (central && x - h == x)) break;

				VectorN<Real, M> difference, rounding;
				bool finite = true;
				const VectorN<Real, M> first = f(kind == DifferenceKind::Backward ? x - h : x + h);
				const VectorN<Real, M> second = central ? f(x - h) : center;
				VectorN<Real, M> outerFirst, outerSecond;
				if (kind == DifferenceKind::CentralThird) {
					outerFirst = f(x + 2 * h);
					outerSecond = f(x - 2 * h);
				}
				for (int i = 0; i < M; ++i) {
					const Real noise = Constants::Eps * (std::abs(first[i]) + std::abs(second[i])) / h;
					switch (kind) {
					case DifferenceKind::CentralFirst:
						difference[i] = (first[i] - second[i]) / h / 2;
						rounding[i] = noise;
						break;
					case DifferenceKind::CentralSecond:
						difference[i] = ((first[i] - center[i]) + (second[i] - center[i])) / h / h;
						rounding[i] = 2 * noise / h;
						break;
					case DifferenceKind::CentralThird:
						difference[i] = ((outerFirst[i] - outerSecond[i]) - 2 * (first[i] - second[i])) / h / h / h / 2;
						rounding[i] = (Constants::Eps * (std::abs(outerFirst[i]) + std::abs(outerSecond[i])) / h + 2 * noise) / h / h;
						break;
					case DifferenceKind::Forward:
						difference[i] = (first[i] - second[i]) / h;
						rounding[i] = 2 * noise;
						break;
					case DifferenceKind::Backward:
						difference[i] = (second[i] - first[i]) / h;
						rounding[i] = 2 * noise;
						break;
					}
					finite = finite && std::isfinite(difference[i]) && std::isfinite(rounding[i]);
				}
				if (!finite) {
					rows = 0;		// outside the domain of the function: start again closer to the point
					continue;
				}

				for (int c = std::min(rows, maxColumns); c > 0; --c) steps[c] = steps[c - 1];
				steps[0] = h;
				nextRow[0] = difference;
				const int columns = std::min(rows, maxColumns);
				for (int c = 1; c <= columns; ++c) {
					const Real ratio = steps[c] / h;
					const Real gain = central ? ratio * ratio : ratio;
					for (int i = 0; i < M; ++i) {
						const Real fine = nextRow[c - 1][i], coarse = row[c - 1][i];
						const Real extrapolated = fine + (fine - coarse) / (gain - 1);
						nextRow[c][i] = extrapolated;
						const Real error = rounding[i] + std::max(std::abs(extrapolated - fine), std::abs(extrapolated - coarse));
						if (error < best.error[i]) {
							best.value[i] = extrapolated;
							best.error[i] = error;
						}
					}
				}
				std::swap(row, nextRow);
				++rows;

				bool done = rows >= 4;
				for (int i = 0; i < M; ++i) done = done && best.error[i] <= 3 * rounding[i];
				if (done) break;		// a smaller step only adds rounding errors
			}
			return best;
		}

		/// Keeps the first estimate of a component unless the next one agrees with it and is more accurate.
		template<int M>
		void PreferAgreeing(AdaptiveDerivativeResult<M>& best, const AdaptiveDerivativeResult<M>& next) {
			for (int i = 0; i < M; ++i) {
				const bool agrees = std::isinf(best.error[i]) || std::abs(next.value[i] - best.value[i]) <= 3 * best.error[i];
				if (agrees && next.error[i] < best.error[i]) {
					best.value[i] = next.value[i];
					best.error[i] = next.error[i];
				}
			}
		}

		template<int M>
		AdaptiveDerivativeResult<M> NoDerivative() {
			AdaptiveDerivativeResult<M> result;
			for (int i = 0; i < M; ++i) result.value[i] = result.error[i] = std::numeric_limits<Real>::infinity();
			return result;
		}

		template<int M>
		AdaptiveDerivativeResult<M> MarkMissing(AdaptiveDerivativeResult<M> result) {
			for (int i = 0; i < M; ++i)
				if (!std::isfinite(result.error[i]))
					result.value[i] = result.error[i] = std::numeric_limits<Real>::quiet_NaN();
			return result;
		}

		/// The first step, relative to a scale.
		inline constexpr Real AdaptiveFirstStep = Real(0.25);
	}

	/// @brief First derivative of f: R -> R^M at x, with a step that adapts to the function.
	/// @details The step shrinks until the extrapolated central differences agree, so a singularity near x or
	///          an unusual unit does not spoil the result. Samples that are not finite are skipped.
	/// @param f Callable Real -> VectorN<Real, M>
	/// @param limit f is evaluated only at this distance from x or closer
	template<int M, class Function>
	AdaptiveDerivativeResult<M> AdaptiveFirstDerivative(Function&& f, Real x, const DerivativeScales& scales,
		Real limit = std::numeric_limits<Real>::infinity()) {
		auto best = Detail::NoDerivative<M>();
		for (Real scale : scales)
			Detail::PreferAgreeing(best, Detail::ExtrapolateDifferences<M>(f, x, std::min(Detail::AdaptiveFirstStep * scale, limit),
				Detail::DifferenceKind::CentralFirst, VectorN<Real, M>{}));
		return Detail::MarkMissing(best);
	}

	/// @brief Second derivative of f: R -> R^M at x, found in the same way.
	/// @param center f(x)
	template<int M, class Function>
	AdaptiveDerivativeResult<M> AdaptiveSecondDerivative(Function&& f, Real x, const VectorN<Real, M>& center,
		const DerivativeScales& scales, Real limit = std::numeric_limits<Real>::infinity()) {
		auto best = Detail::NoDerivative<M>();
		for (Real scale : scales)
			Detail::PreferAgreeing(best, Detail::ExtrapolateDifferences<M>(f, x, std::min(Detail::AdaptiveFirstStep * scale, limit),
				Detail::DifferenceKind::CentralSecond, center));
		return Detail::MarkMissing(best);
	}

	/// @brief Mixed derivative ∂²f/∂x∂y of f: R² -> R^M, found in the same way.
	/// @details The second derivatives along the two diagonals (scaleX, scaleY) and (scaleX, -scaleY) differ by
	///          4 scaleX scaleY times the mixed derivative.
	/// @param f Callable (Real, Real) -> VectorN<Real, M>
	/// @param center f(x, y)
	template<int M, class Function>
	AdaptiveDerivativeResult<M> AdaptiveMixedDerivative(Function&& f, Real x, Real y, const VectorN<Real, M>& center,
		const DerivativeScales& scalesX, const DerivativeScales& scalesY) {
		const auto join = [](const VectorN<Real, M>& first, const VectorN<Real, M>& second) {
			VectorN<Real, 2 * M> both;
			for (int i = 0; i < M; ++i) {
				both[i] = first[i];
				both[M + i] = second[i];
			}
			return both;
		};
		const auto centers = join(center, center);
		auto best = Detail::NoDerivative<M>();
		for (Real scaleX : scalesX)
			for (Real scaleY : scalesY) {
				const auto diagonal = AdaptiveSecondDerivative<2 * M>([&](Real s) {
					return join(f(x + s * scaleX, y + s * scaleY), f(x + s * scaleX, y - s * scaleY));
				}, Real(0), centers, {Real(1)});
				AdaptiveDerivativeResult<M> mixed;
				for (int i = 0; i < M; ++i) {
					mixed.value[i] = (diagonal.value[i] - diagonal.value[M + i]) / 4 / scaleX / scaleY;
					mixed.error[i] = (diagonal.error[i] + diagonal.error[M + i]) / 4 / scaleX / scaleY;
				}
				Detail::PreferAgreeing(best, mixed);
			}
		return Detail::MarkMissing(best);
	}

	/// Third derivative at x of a function Real -> VectorN<Real, M>, for the same scales as the first.
	/// @param limit f is not evaluated farther from x than twice this
	template<int M, class Function>
	AdaptiveDerivativeResult<M> AdaptiveThirdDerivative(Function&& f, Real x, const DerivativeScales& scales,
		Real limit = std::numeric_limits<Real>::infinity()) {
		auto best = Detail::NoDerivative<M>();
		for (Real scale : scales)
			Detail::PreferAgreeing(best, Detail::ExtrapolateDifferences<M>(f, x, std::min(Detail::AdaptiveFirstStep * scale, limit),
				Detail::DifferenceKind::CentralThird, VectorN<Real, M>{}));
		return Detail::MarkMissing(best);
	}

	/// @brief First derivative of f: R -> R^M at x, evaluating f only in [lower, upper].
	/// @details Near a bound the differences are one-sided.
	template<int M, class Function>
	AdaptiveDerivativeResult<M> AdaptiveDerivativeInside(Function&& f, Real x, const DerivativeScales& scales,
		Real lower, Real upper) {
		const Real toLower = x - lower, toUpper = upper - x;
		const Real toNearest = std::min(toLower, toUpper), toFarthest = std::max(toLower, toUpper);
		auto best = Detail::NoDerivative<M>();
		VectorN<Real, M> center;
		bool haveCenter = false;
		for (Real scale : scales) {
			const Real step = Detail::AdaptiveFirstStep * scale;
			if (toNearest > 0)
				Detail::PreferAgreeing(best, Detail::ExtrapolateDifferences<M>(f, x, std::min(step, toNearest),
					Detail::DifferenceKind::CentralFirst, center));
			if (toNearest < step && toFarthest > 0) {
				if (!haveCenter) center = f(x);
				haveCenter = true;
				Detail::PreferAgreeing(best, Detail::ExtrapolateDifferences<M>(f, x, std::min(step, toFarthest),
					toUpper >= toLower ? Detail::DifferenceKind::Forward : Detail::DifferenceKind::Backward, center));
			}
		}
		return Detail::MarkMissing(best);
	}

	/// One coordinate to differentiate along: the lengths on which a field may change, and how far from the
	/// point it may be evaluated.
	struct FieldAxis {
		int index;
		DerivativeScales scales;
		Real limit = std::numeric_limits<Real>::infinity();

		/// Cartesian or general coordinate.
		template<int N>
		static FieldAxis Cartesian(const VectorN<Real, N>& pos, int index) {
			return {index, {Real(1), std::abs(pos[index]), pos.NormL2()}};
		}
		template<int N>
		static std::array<FieldAxis, N> AllCartesian(const VectorN<Real, N>& pos) {
			return [&]<size_t... I>(std::index_sequence<I...>) {
				return std::array<FieldAxis, N>{Cartesian<N>(pos, static_cast<int>(I))...};
			}(std::make_index_sequence<N>());
		}
		/// Distance from the origin or from the axis. The field is not evaluated for r <= 0.
		static FieldAxis Radius(Real r) {
			if (r <= 0) return {0, {Real(1)}};
			return {0, {Real(1), r}, r / 2};
		}
		/// Polar angle. The field is not evaluated at the poles or beyond them.
		static FieldAxis PolarAngle(Real theta) {
			const Real toPole = std::min(theta, Constants::PI - theta);
			if (toPole <= 0) return {1, {Real(1)}};
			return {1, {Real(1), toPole}, toPole / 2};
		}
		static FieldAxis Azimuth(int index) { return {index, {Real(1)}}; }
		/// Height in cylindrical coordinates.
		static FieldAxis Height(Real r, Real z) { return {2, {Real(1), std::abs(z), std::hypot(r, z)}}; }

		static std::array<FieldAxis, 3> Spherical(const VectorN<Real, 3>& pos) {
			return {Radius(pos[0]), PolarAngle(pos[1]), Azimuth(2)};
		}
		static std::array<FieldAxis, 3> Cylindrical(const VectorN<Real, 3>& pos) {
			return {Radius(pos[0]), Azimuth(1), Height(pos[0], pos[2])};
		}
	};

	/// Derivative along one axis with an adaptive step.
	/// @param sample Callable VectorN<Real, N> -> Real
	template<int N, class Sample>
	AdaptiveDerivativeResult<1> AdaptivePartial(Sample&& sample, const VectorN<Real, N>& pos, const FieldAxis& axis) {
		return AdaptiveFirstDerivative<1>([&](Real x) {
			auto moved = pos;
			moved[axis.index] = x;
			return VectorN<Real, 1>{sample(moved)};
		}, pos[axis.index], axis.scales, axis.limit);
	}

	/// Second derivative along one axis with an adaptive step.
	/// @param center The value at pos
	template<int N, class Sample>
	AdaptiveDerivativeResult<1> AdaptiveSecondPartial(Sample&& sample, const VectorN<Real, N>& pos, Real center,
		const FieldAxis& axis) {
		return AdaptiveSecondDerivative<1>([&](Real x) {
			auto moved = pos;
			moved[axis.index] = x;
			return VectorN<Real, 1>{sample(moved)};
		}, pos[axis.index], VectorN<Real, 1>{center}, axis.scales, axis.limit);
	}
}

#endif // MML_DERIVATION_ADAPTIVE_H
