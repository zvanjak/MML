///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///  Backward Euler DAE integration with zero-crossing event handling                ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_DAE_EVENT_DETECTION_H
#define MML_DAE_EVENT_DETECTION_H

#include <mml/algorithms/DAESolvers/DAEBackwardEuler.h>
#include <mml/algorithms/ODESolvers/EventLocation.h>
#include <algorithm>
#include <mml/interfaces/IODESystemDAEWithEvents.h>

#include <string>
#include <vector>

namespace MML {

	struct DAEEventConfig {
		Real event_tolerance = PrecisionValues<Real>::IntegrationTolerance;	///< Accuracy of the event time
		int max_root_iterations = 80;
		bool recompute_consistent_ic = true;
	};

	struct DAEEventInfo {
		int event_index = -1;
		Real time = 0.0;
		Vector<Real> differential_state;
		Vector<Real> algebraic_state;
		EventDirection direction = EventDirection::Both;
		Real event_value = 0.0;
	};

	struct DAEEventResult {
		DAESolverResult integration;
		std::vector<DAEEventInfo> events;
		bool terminated_by_event = false;
		Real final_time = 0.0;
		Vector<Real> final_differential_state;
		Vector<Real> final_algebraic_state;

		DAEEventResult(Real t0, Real tEnd, int diffDim, int algDim, int capacity)
			: integration(t0, tEnd, diffDim, algDim, capacity), final_time(t0),
			  final_differential_state(diffDim), final_algebraic_state(algDim) {
			integration.algorithm_name = "DAEBackwardEulerEvents";
		}
	};

	namespace Detail {
		struct DAEEventState {
			Vector<Real> x, y;
		};

		/// Thrown when a state inside a step cannot be made consistent; caught by the event driver.
		struct DAEEventProjectionFailure {
			ConsistentICResult ic;
		};

		inline void AccumulateDAESegmentDiagnostics(DAESolverResult& target,
			const DAESolverResult& segment) {
			target.newton_iterations += segment.newton_iterations;
			target.jacobian_evaluations += segment.jacobian_evaluations;
			target.lu_factorizations += segment.lu_factorizations;
			target.linear_solves += segment.linear_solves;
			target.last_step_newton_iterations = segment.last_step_newton_iterations;
			target.max_step_newton_iterations = std::max(target.max_step_newton_iterations,
				segment.max_step_newton_iterations);
			target.final_residual_norm = segment.final_residual_norm;
			target.max_residual_norm = std::max(target.max_residual_norm, segment.max_residual_norm);
			target.final_constraint_norm = segment.final_constraint_norm;
			target.max_constraint_violation = std::max(target.max_constraint_violation,
				segment.max_constraint_violation);
		}
	}

	/// @brief Backward Euler integration of a DAE that finds the zero crossings of event functions.
	///
	/// Each step is searched for sign changes of the event functions, also inside the step, and the first
	/// crossing is located on the linear interpolant of the step, projected onto the constraints. The
	/// integration continues from there. Events closer together than the event tolerance count as
	/// simultaneous and are all handled.
	///
	/// When restarts pile up at one moment, as for a ball that comes to rest after infinitely many bounces,
	/// the integration cannot pass that moment and ends with AlgorithmStatus::Stalled.
	inline DAEEventResult SolveDAEBackwardEulerWithEvents(IODESystemDAEWithEvents& system,
		Real t0, const Vector<Real>& x0, const Vector<Real>& y0, Real tEnd,
		const DAESolverConfig& config = DAESolverConfig(),
		const DAEEventConfig& eventConfig = DAEEventConfig()) {
		const int diffDim = system.getDiffDim();
		const int algDim = system.getAlgDim();
		const int numEvents = system.getNumEvents();
		if (!std::isfinite(tEnd - t0) || !std::isfinite(config.step_size) || config.step_size <= 0)
			throw ArgumentError("DAE event integration requires finite endpoints and a positive step magnitude");
		const Real direction = tEnd >= t0 ? Real(1) : Real(-1);
		DAEEventResult result(t0, tEnd, diffDim, algDim, 0);
		Vector<Real> x = x0;
		Vector<Real> y = y0;
		Real t = t0;
		Real stepSize = config.step_size;	// stays smaller after Newton retries, as in SolveDAEBackwardEuler
		int savedPoint = 0;
		result.integration.solution.fillValues(savedPoint++, t, x, y);
		if (!ValidateDAEInitialState(system, t, x, y, config, result.integration)) {
			result.integration.solution.setFinalSize(0);
			return result;
		}

		auto eventValue = [&system](int i, Real time, const Detail::DAEEventState& state) {
			return system.eventFunction(i, time, state.x, state.y);
		};
		auto nudge = [diffDim, algDim](Detail::DAEEventState& state, int k) {
			if (k >= diffDim + algDim) return false;
			Real& component = k < diffDim ? state.x[k] : state.y[k - diffDim];
			component += 4 * EventDetail::Spacing(component);
			return true;
		};
		EventDetail::CrossingFinder finder(numEvents);
		EventDetail::RestartMonitor restarts(numEvents);
		finder.Reset(t, Detail::DAEEventState{x, y}, {}, eventValue, nudge);

		while (direction * (tEnd - t) > 0 && result.integration.accepted_steps + result.integration.rejected_steps < config.max_steps) {
			if (!PrepareDAETrajectoryPoint(result.integration, savedPoint)) break;
			const Real stepEnd = LimitDAETimeStep(t, tEnd, direction * stepSize, result.integration.accepted_steps).nextTime;
			if (!ValidateDAETimeStep(t, stepEnd, result.integration, "DAE events")) break;
			DAESolverConfig stepConfig = config;
			stepConfig.step_size = std::abs(stepEnd - t);
			stepConfig.max_steps = 1;
			DAESolverResult segment = SolveDAEBackwardEuler(system, t, x, y, stepEnd, stepConfig);
			Detail::AccumulateDAESegmentDiagnostics(result.integration, segment);
			if (segment.failure_reason == DAEFailureReason::MaxStepsExceeded) {
				// Newton failed above the minimum step: retry with half of it. The step must stay one piece,
				// because events are located on the interpolant between its ends.
				++result.integration.rejected_steps;
				result.integration.solution.incrementRejectedSteps();
				stepSize = std::max(config.min_step_size, stepConfig.step_size / 2);
				continue;
			}
			if (segment.status != AlgorithmStatus::Success) {
				result.integration.status = segment.status;
				result.integration.failure_reason = segment.failure_reason;
				result.integration.error_message = segment.error_message;
				break;
			}

			const Detail::DAEEventState start{x, y};
			const Detail::DAEEventState end{segment.solution.getXValuesAtEnd(), segment.solution.getYValuesAtEnd()};
			auto interpolate = [&](Real time) {
				const Real fraction = (time - t) / (stepEnd - t);
				return Detail::DAEEventState{start.x + (end.x - start.x) * fraction, start.y + (end.y - start.y) * fraction};
			};
			auto stateAt = [&](Real time) {
				if (time == stepEnd) return end;
				auto state = interpolate(time);
				ConsistentICResult ic = ComputeConsistentICDetailed(system, time, state.x, state.y,
					config.max_newton_iter, config.constraint_tol);
				if (!ic.converged) throw Detail::DAEEventProjectionFailure{ic};
				return state;
			};

			std::vector<EventDetail::Crossing> crossings;
			std::vector<Detail::DAEEventState> eventStates;
			try {
				// The projection is expensive, so the interior is searched only where the interpolant alone
				// shows more crossings than the ends of the step.
				const bool checkInterior = finder.NeedsInteriorPoints(t, stepEnd, end, eventValue, interpolate);
				crossings = finder.FindCrossings(t, start, stepEnd, end, checkInterior, eventConfig.event_tolerance,
					eventConfig.max_root_iterations, eventValue, stateAt,
					[&system](int i) { return system.getEventDirection(i); }, nudge);
				if (!crossings.empty()) {
					// The integration continues from the first crossing, so only events at the same time belong to it.
					const Real first = crossings.front().time;
					const Real tolerance = EventDetail::TimeTolerance(first, eventConfig.event_tolerance);
					std::erase_if(crossings, [&](const EventDetail::Crossing& crossing) {
						return crossing.located && direction * (crossing.time - first) > tolerance;
					});
				}
				for (const auto& crossing : crossings) eventStates.push_back(stateAt(crossing.time));
			} catch (const Detail::DAEEventProjectionFailure& failure) {
				result.integration.status = AlgorithmStatus::NumericalInstability;
				result.integration.failure_reason = failure.ic.failure_reason;
				result.integration.error_message = "DAE event root projection failed: " + failure.ic.message;
				break;
			}
			const auto unlocated = std::find_if(crossings.begin(), crossings.end(),
				[](const EventDetail::Crossing& crossing) { return !crossing.located; });
			if (unlocated != crossings.end()) {
				result.integration.status = AlgorithmStatus::MaxIterationsExceeded;
				result.integration.failure_reason = DAEFailureReason::MaxStepsExceeded;
				result.integration.error_message = "DAE event root location exhausted max_root_iterations="
					+ std::to_string(eventConfig.max_root_iterations) + " for event "
					+ std::to_string(unlocated->index);
				break;
			}

			result.integration.accepted_steps++;
			result.integration.solution.incrementSuccessfulSteps();
			if (crossings.empty()) {
				t = stepEnd;
				x = end.x;
				y = end.y;
				result.integration.solution.fillValues(savedPoint++, t, x, y);
				continue;
			}

			t = crossings.front().time;
			x = eventStates.front().x;
			y = eventStates.front().y;
			bool stopped = false, restarted = false;
			int stalledEvent = -1;
			for (size_t i = 0; i < crossings.size() && !stopped; ++i) {
				const int index = crossings[i].index;
				DAEEventInfo info;
				info.event_index = index;
				info.time = crossings[i].time;
				info.differential_state = eventStates[i].x;
				info.algebraic_state = eventStates[i].y;
				info.direction = crossings[i].direction;
				info.event_value = eventValue(index, info.time, eventStates[i]);
				result.events.push_back(info);

				const EventAction action = system.getEventAction(index);
				if (action == EventAction::Stop) stopped = true;
				else if (action == EventAction::Restart) {
					system.handleEvent(index, t, x, y);
					restarted = true;
					if (restarts.Stalls(index, t, eventConfig.event_tolerance)) stalledEvent = index;
				}
			}
			if (restarted && eventConfig.recompute_consistent_ic) {
				ConsistentICResult ic = ComputeConsistentICDetailed(system, t, x, y,
					config.max_newton_iter, config.constraint_tol);
				if (!ic.converged) {
					result.integration.status = AlgorithmStatus::NumericalInstability;
					result.integration.failure_reason = ic.failure_reason;
					result.integration.error_message = "DAE event reinitialization failed: " + ic.message;
					break;
				}
			}
			Vector<Real> constraints(algDim);
			system.algConstraints(t, x, y, constraints);
			if (!ValidateAcceptedDAEState(x, y, constraints, config, result.integration,
				"DAE event state")) break;
			result.integration.solution.fillValues(savedPoint++, t, x, y);

			if (stopped) {
				result.terminated_by_event = true;
				break;
			}
			if (stalledEvent >= 0) {
				result.integration.status = AlgorithmStatus::Stalled;
				result.integration.failure_reason = DAEFailureReason::StepSizeUnderflow;
				result.integration.error_message = "DAE event " + std::to_string(stalledEvent)
					+ " restarts the integration again and again at t = " + std::to_string(t)
					+ ", which never gets past this time";
				break;
			}
			finder.Reset(t, Detail::DAEEventState{x, y}, crossings, eventValue, nudge);
		}

		if (result.integration.status != AlgorithmStatus::ResourceLimitExceeded)
			result.integration.solution.setFinalSize(savedPoint - 1);
		result.integration.total_steps = result.integration.accepted_steps;
		if (direction * (tEnd - t) > 0 && !result.terminated_by_event && result.integration.status == AlgorithmStatus::Success) {
			result.integration.status = AlgorithmStatus::MaxIterationsExceeded;
			result.integration.failure_reason = DAEFailureReason::MaxStepsExceeded;
			result.integration.error_message = "Maximum DAE event step count reached before t_end";
		}
		result.final_time = t;
		result.final_differential_state = x;
		result.final_algebraic_state = y;
		return result;
	}

} // namespace MML

#endif // MML_DAE_EVENT_DETECTION_H
