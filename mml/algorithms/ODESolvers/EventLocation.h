/////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        EventLocation.h                                                     ///
///  Description: Finds and locates the zero crossings of event functions in a step   ///
///               Shared by the ODE and DAE integrators with events                   ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see LICENSE.md)                                        ///
///                                                                                   ///
/////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_EVENT_LOCATION_H
#define MML_EVENT_LOCATION_H

#include <mml/MMLBase.h>
#include <mml/interfaces/IODESystemWithEvents.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <vector>

namespace MML::EventDetail {

	/// Distance from |value| to the next larger number.
	inline Real Spacing(Real value) {
		value = std::abs(value);
		return std::nextafter(value, std::numeric_limits<Real>::infinity()) - value;
	}

	/// The tolerance for event times near t, which cannot be finer than the numbers there.
	inline Real TimeTolerance(Real t, Real tolerance) { return std::max(2 * Spacing(t), tolerance); }

	/// A crossing inside a step.
	struct Crossing {
		int index = -1;
		Real time = 0;		///< Last time before the crossing, or the time where the event function is zero
		EventDirection direction = EventDirection::Both;
		Real zero_band = 0;	///< Size of the event function next to the crossing
		bool located = true;	///< False if the iteration limit was reached first
	};

	/// Interior points of a step where the event functions are checked, as fractions of the step.
	inline constexpr std::array<Real, 9> CheckPoints = {
		Real(0.1), Real(0.2), Real(0.3), Real(0.4), Real(0.5), Real(0.6), Real(0.7), Real(0.8), Real(0.9)};

	/// Additional points for a step that starts on an event. They show to which side of zero the solution
	/// leaves, even if it is back before the end of the step.
	inline constexpr std::array<Real, 7> CheckPointsAfterEvent = {
		Real(1e-7), Real(1e-6), Real(1e-5), Real(1e-4), Real(1e-3), Real(0.01), Real(0.03)};	// tol-ok: positions in a step, not tolerances

	/// Follows the signs of all event functions along the solution and finds where they change.
	///
	/// The callables that the functions take are
	///   event(i, t, state) -> value of event function i
	///   stateAt(t)         -> state at a time inside the step
	///   nudge(state, k)    -> state with the k-th component moved by a few roundings; false if there is no such k
	///
	/// Values that are not finite count as zero, but not as a crossing.
	class CrossingFinder {
		// Per event: sign of the event function at the current time, and the size below which it counts as zero.
		// The latter is nonzero only just after an event, whose state is not exactly on the zero.
		std::vector<int> _sign;
		std::vector<Real> _zeroBand;

		int SignOf(size_t i, Real g) const {
			if (!std::isfinite(g) || std::abs(g) <= _zeroBand[i]) return 0;
			return g > 0 ? 1 : -1;
		}

		/// How much rounding errors in the state change an event function. Without this, a solution that
		/// leaves zero slowly would seem to cross it a few times.
		template<class State, class Event, class Nudge>
		static Real RoundingBand(int i, Real t, const State& state, Event& event, Nudge& nudge) {
			const Real g = event(i, t, state);
			Real band = std::abs(event(i, t + 4 * Spacing(t), state) - g);
			for (int k = 0;; ++k) {
				State nudged = state;
				if (!nudge(nudged, k)) break;
				band += std::abs(event(i, t, nudged) - g);
			}
			return std::isfinite(band) ? band : Real(0);
		}

		/// Locates a crossing between tLow and tHigh, where the event function has different signs. Uses the
		/// secant through both ends (the Illinois method), with a bisection every third time.
		template<class Event, class StateAt>
		static Crossing Locate(int index, EventDirection direction, Real tLow, Real gLow, Real tHigh, Real gHigh,
			Real tolerance, int maxIterations, Event& event, StateAt& stateAt) {
			if (gHigh == 0) return {index, tHigh, direction, 0, true};

			// Finer than asked for: it costs one or two evaluations, and leaves the event function closer to zero
			const Real width = TimeTolerance(tHigh, tolerance / 16);
			const Real margin = std::copysign(Real(0.4) * width, tHigh - tLow);
			Real weightLow = gLow, weightHigh = gHigh;
			int lastSide = 0;
			bool located = true;
			for (int iteration = 1; std::abs(tHigh - tLow) > width; ++iteration) {
				if (iteration > maxIterations) {
					located = false;
					break;
				}
				Real t = tHigh - weightHigh / (weightHigh - weightLow) * (tHigh - tLow);
				if (iteration % 3 == 0 || !std::isfinite(t))
					t = std::midpoint(tLow, tHigh);
				// Stay away from the ends, so that the bracket closes from both sides
				const auto [first, last] = std::minmax({tLow + margin, tHigh - margin});
				t = std::clamp(t, first, last);

				const Real g = event(index, t, stateAt(t));
				if (g == 0) return {index, t, direction, 0, true};
				if (std::signbit(g) == std::signbit(gLow)) {
					tLow = t;
					gLow = weightLow = g;
					if (lastSide < 0) weightHigh /= 2;
					lastSide = -1;
				} else {
					tHigh = t;
					gHigh = weightHigh = g;
					if (lastSide > 0) weightLow /= 2;
					lastSide = 1;
				}
			}
			return {index, tLow, direction, std::max(std::abs(gLow), std::abs(gHigh)), located};
		}

		std::vector<Real> InteriorTimes(Real tOld, Real tNew) const {
			std::vector<Real> times;
			const Real h = tNew - tOld;
			auto add = [&](Real fraction) {
				const Real t = tOld + fraction * h;
				if (t != (times.empty() ? tOld : times.back()) && t != tNew) times.push_back(t);
			};
			if (std::find(_sign.begin(), _sign.end(), 0) != _sign.end())
				for (Real fraction : CheckPointsAfterEvent) add(fraction);
			for (Real fraction : CheckPoints) add(fraction);
			return times;
		}

	public:
		explicit CrossingFinder(int eventCount)
			: _sign(static_cast<size_t>(eventCount)), _zeroBand(static_cast<size_t>(eventCount)) {}

		/// Sets the signs at the start or after the given crossings.
		template<class State, class Event, class Nudge>
		void Reset(Real t, const State& state, const std::vector<Crossing>& crossings, Event event, Nudge nudge) {
			std::fill(_zeroBand.begin(), _zeroBand.end(), Real(0));
			for (const auto& crossing : crossings)
				_zeroBand[static_cast<size_t>(crossing.index)] = crossing.zero_band;
			for (size_t i = 0; i < _sign.size(); ++i) {
				const int index = static_cast<int>(i);
				_sign[i] = SignOf(i, event(index, t, state));
				_zeroBand[i] = _sign[i] != 0 ? Real(0) : std::max(_zeroBand[i], RoundingBand(index, t, state, event, nudge));
			}
		}

		/// Whether the states given by stateAt show more sign changes than the ends of the step do. This lets a
		/// cheap approximation decide if the interior points are worth the cost of accurate states.
		template<class State, class Event, class StateAt>
		bool NeedsInteriorPoints(Real tOld, Real tNew, const State& stateNew, Event event, StateAt stateAt) const {
			std::vector<int> expected(_sign.size());
			for (size_t i = 0; i < _sign.size(); ++i)
				expected[i] = SignOf(i, event(static_cast<int>(i), tNew, stateNew));

			// Until the sign first changes it is the old one, and after that it must be the new one
			std::vector<bool> changed(_sign.size(), false);
			for (Real t : InteriorTimes(tOld, tNew)) {
				const State state = stateAt(t);
				for (size_t i = 0; i < _sign.size(); ++i) {
					const int sign = SignOf(i, event(static_cast<int>(i), t, state));
					if (sign == _sign[i] && !changed[i]) continue;
					if (sign != expected[i]) return true;
					changed[i] = true;
				}
			}
			return false;
		}

		/// Finds the crossings in the step from tOld to tNew, in the order of the integration, and moves the
		/// signs to tNew.
		/// @param directionOf i -> wanted EventDirection
		/// @param checkInterior False to look only at the end of the step
		template<class State, class Event, class StateAt, class DirectionOf, class Nudge>
		std::vector<Crossing> FindCrossings(Real tOld, const State& stateOld, Real tNew, const State& stateNew,
			bool checkInterior, Real tolerance, int maxIterations, Event event, StateAt stateAt,
			DirectionOf directionOf, Nudge nudge) {
			std::vector<Crossing> crossings;
			if (_sign.empty()) return crossings;

			std::vector<Real> times;
			if (checkInterior) times = InteriorTimes(tOld, tNew);
			std::vector<State> states;
			for (Real t : times) states.push_back(stateAt(t));
			times.push_back(tNew);
			states.push_back(stateNew);

			for (size_t i = 0; i < _sign.size(); ++i) {
				const int index = static_cast<int>(i);
				const EventDirection wanted = directionOf(index);
				Real tLow = tOld;
				Real gLow = event(index, tOld, stateOld);
				for (size_t k = 0; k < times.size(); ++k) {
					const Real g = event(index, times[k], states[k]);
					const int before = _sign[i];
					const int after = SignOf(i, g);
					if (before != 0 && after != before && std::isfinite(g)) {
						const EventDirection direction = before < 0 ? EventDirection::Increasing : EventDirection::Decreasing;
						if (wanted == EventDirection::Both || wanted == direction)
							crossings.push_back(Locate(index, direction, tLow, gLow, times[k], g, tolerance, maxIterations,
								event, stateAt));
					}
					_sign[i] = after;
					if (after != 0) _zeroBand[i] = 0;
					tLow = times[k];
					gLow = g;
				}
				if (_sign[i] == 0)
					_zeroBand[i] = std::max(_zeroBand[i], RoundingBand(index, tNew, stateNew, event, nudge));
			}

			const bool forward = tNew > tOld;
			std::stable_sort(crossings.begin(), crossings.end(), [forward](const Crossing& a, const Crossing& b) {
				return forward ? a.time < b.time : a.time > b.time;
			});
			return crossings;
		}
	};

	/// Detects restarts that pile up at one moment, as for a ball that comes to rest after infinitely many
	/// bounces. The integration cannot pass such a moment.
	class RestartMonitor {
		std::vector<Real> _last;

	public:
		explicit RestartMonitor(int eventCount)
			: _last(static_cast<size_t>(eventCount), std::numeric_limits<Real>::infinity()) {}

		/// Registers a restart; true if the previous one by the same event was at practically the same time.
		bool Stalls(int index, Real t, Real tolerance) {
			Real& last = _last[static_cast<size_t>(index)];
			const bool stalls = std::abs(t - last) <= 10 * TimeTolerance(t, tolerance);
			last = t;
			return stalls;
		}
	};

} // namespace MML::EventDetail

#endif // MML_EVENT_LOCATION_H
