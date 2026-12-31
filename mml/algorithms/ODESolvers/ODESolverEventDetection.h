///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        ODESolverEventDetection.h                                       ///
///  Description: Adaptive ODE integration with event detection (zero-crossing)       ///
///               Extends ODEAdaptiveIntegrator with event location on dense output   ///
///               Supports: state modification, terminal events, direction filtering  ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see LICENSE.md)                                         ///
///                                                                                   ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_ODE_SOLVER_EVENT_DETECTION_H
#define MML_ODE_SOLVER_EVENT_DETECTION_H

#include <mml/algorithms/ODESolvers/EventLocation.h>
#include <mml/algorithms/ODESolvers/ODESolverAdaptive.h>
#include <algorithm>
#include <limits>
#include <string>
#include <vector>
#include <mml/interfaces/IODESystemWithEvents.h>

namespace MML {

	//===================================================================================
	//                           EventResult
	//===================================================================================

	/**
	 * @brief Result of integration with event detection.
	 * 
	 * Contains both the solution trajectory and information about detected events.
	 */
	struct EventResult {
		ODESystemSolution solution;        ///< Solution trajectory
		std::vector<EventInfo> events;     ///< All detected events in chronological order
		bool terminatedByEvent;            ///< True if integration ended due to EventAction::Stop
		Real finalTime;                    ///< Actual final time (may differ from tEnd if stopped)
		Vector<Real> finalState;           ///< Final state vector
		AlgorithmStatus status = AlgorithmStatus::Success;
		std::string error_message;

		EventResult(Real t0, Real tEnd, int dim, int numPoints)
				: solution(t0, tEnd, dim, numPoints)
				, terminatedByEvent(false)
				, finalTime(0) {}
	};

	//===================================================================================
	//                        ODEEventDetectionIntegrator
	//===================================================================================
	/// @brief Adaptive ODE integrator with event detection support
	///
	/// Extends ODEAdaptiveIntegrator to monitor event functions g_i(t, x) during
	/// integration. When any event function crosses zero in the specified direction,
	/// the crossing is located precisely on dense output interpolation.
	///
	/// Key features:
	/// - All features of ODEAdaptiveIntegrator (adaptive step, dense output, FSAL)
	/// - Zero-crossing detection with configurable direction filtering
	/// - Crossings are also searched inside the steps. Two crossings of one function that are much
	///   closer together than the step size can still be missed.
	/// - Events closer together than the event tolerance count as simultaneous and are all handled
	/// - State modification via event handlers (e.g., velocity reversal)
	/// - Terminal events that stop integration
	///
	/// When restarts pile up at one moment, as for a ball that comes to rest after infinitely many
	/// bounces, the integration cannot pass that moment and ends with AlgorithmStatus::Stalled.
	///
	/// @tparam Stepper Adaptive stepper type (default: DormandPrince5_Stepper)
	///
	/// @example
	/// BouncingBall ball(9.81, 0.9);
	/// ODEEventDetectionIntegrator<> integrator(ball);
	/// auto result = integrator.integrateWithEvents(ball, x0, 0.0, 10.0, 0.01);
	template<typename Stepper = DormandPrince5_Stepper>
	class ODEEventDetectionIntegrator : public ODEAdaptiveIntegrator<Stepper> {
	public:
		/// @brief Construct event detection integrator for given ODE system
		explicit ODEEventDetectionIntegrator(const IODESystem& sys)
				: ODEAdaptiveIntegrator<Stepper>(sys) {}

		/**
		 * @brief Integrate ODE with event detection using zero-crossing detection.
		 * 
		 * Integrates the system while monitoring event functions g_i(t, x). When any
		 * event function crosses zero in the specified direction, the crossing is
		 * located precisely on dense output interpolation. The reported time is the last
		 * one before the crossing, within eventTol.
		 * 
		 * @param sys ODE system with event functions (must implement IODESystemWithEvents)
		 * @param x0 Initial state vector
		 * @param t0 Initial time
		 * @param tEnd Final time
		 * @param outputInterval Spacing between output points
		 * @param eps Error tolerance
		 * @param eventTol Tolerance for locating event time (default Precision::EventTolerance)
		 * @param h0 Initial step size (0 = auto-estimate)
		 * @return EventResult with solution and event information
		 */
		EventResult integrateWithEvents(const IODESystemWithEvents& sys, const Vector<Real>& x0, Real t0, Real tEnd, Real outputInterval,
																		Real eps = Precision::ODEDefaultTolerance, Real eventTol = Precision::EventTolerance, Real h0 = 0) {
			int n = sys.getDim();
			int numEvents = sys.getNumEvents();
			if (!std::isfinite(tEnd - t0) || !std::isfinite(outputInterval) || outputInterval <= 0)
				throw ODESolverError("Event integration requires finite endpoints and positive output spacing");
			const Real direction = tEnd >= t0 ? Real(1) : Real(-1);
			EventResult result(t0, tEnd, n, 0);
			const int numOutputPoints = static_cast<int>(std::min(
				std::ceil(std::abs(tEnd - t0) / outputInterval) + 1, Real(result.solution.max_size() + 1)));
			this->_stats.reset();
			this->_stepper.resetFSAL();

			// Current state
			Vector<Real> x = x0;
			Vector<Real> dxdt(n);
			Real t = t0;
			const ODEStepperDetail::CountingODESystem system(sys, this->_stats.totalFuncEvals);
			ODEStepperDetail::EvaluateRHS(system, t, x, dxdt);

			// Signs of the event functions at current time
			auto eventValue = [&sys](int i, Real time, const Vector<Real>& state) { return sys.eventFunction(i, time, state); };
			auto nudge = [](Vector<Real>& state, int k) {
				if (k >= state.size()) return false;
				state[k] += 4 * EventDetail::Spacing(state[k]);
				return true;
			};
			EventDetail::CrossingFinder finder(numEvents);
			EventDetail::RestartMonitor restarts(numEvents);
			finder.Reset(t, x, {}, eventValue, nudge);

			// Initial step size
			Real h = (h0 > 0) ? h0 : this->EstimateInitialStepBounded(t0, x0, tEnd, eps, std::numeric_limits<Real>::infinity());
			h = direction * std::min(h, std::abs(tEnd - t0));

			// Output management
			Real tNextOutput = t0;
			int outputIdx = 0;
			result.solution.fillValues(outputIdx++, t0, x0);
			auto storePoint = [&](Real time, const Vector<Real>& state) {
				if (!detail::PrepareTrajectoryPoint(result.solution, outputIdx, result.status, result.error_message)) {
					this->_stats.status = result.status;
					this->_stats.error_message = result.error_message;
					result.terminatedByEvent = false;
					result.finalTime = result.solution.getTValue(result.solution.size() - 1);
					result.finalState = result.solution.getXValuesAtEnd();
					while (!result.events.empty() && direction * (result.events.back().time - result.finalTime) > 0)
						result.events.pop_back();
					return false;
				}
				result.solution.fillValues(outputIdx++, time, state);
				return true;
			};
			int outputStep = 0;
			auto advanceOutput = [&]() { tNextOutput = std::fma(direction * outputInterval, Real(++outputStep), t0); };
			advanceOutput();
			// Output times this close to the current time are not worth a step of their own
			const Real timeRounding = Constants::Eps * std::min(Real(1), std::abs(tEnd - t0));

			auto fail = [&](AlgorithmStatus status, const std::string& message) {
				this->_stats.status = result.status = status;
				this->_stats.error_message = result.error_message = message;
			};

			// Main integration loop
			struct InterpolationCounter {
				ODEEventDetectionIntegrator& integrator;
				~InterpolationCounter() { integrator.CountInterpolationEvaluations(); }
			} interpolationCounter{*this};

			while (direction * (tEnd - t) > 0) {
				if (direction * (t + h - tEnd) > 0) {
					h = tEnd - t;
				}
				if (t + h == t)
					throw ODESolverError("Event step cannot advance floating-point time");

				const Vector<Real> xOld = x;
				StepResult stepResult;
				{
					typename ODEAdaptiveIntegrator<Stepper>::StepWorkRecorder work(
						this->_stats, this->_stepper, stepResult, result.solution);
					stepResult = this->_stepper.doStep(t, x, dxdt, h, eps);
					work.recordReturn();
					work.recordStep();
				}

				if (stepResult.accepted) {
					Real tNew = stepResult.hDone == tEnd - t ? tEnd : t + stepResult.hDone;

					// State inside the step, which ended at (tNew, x)
					const Vector<Real> xNew = x;
					auto stateAt = [&](Real time) { return time == tNew ? xNew : this->_stepper.interpolate(time); };
					auto crossings = finder.FindCrossings(t, xOld, tNew, xNew, true, eventTol, std::numeric_limits<int>::max(),
						eventValue, stateAt, [&sys](int i) { return sys.getEventDirection(i); }, nudge);

					// The first crossing that ends the step early, if any. Everything after it belongs to a
					// solution that does not continue, except for events at the same time.
					auto first = std::find_if(crossings.begin(), crossings.end(), [&sys](const EventDetail::Crossing& crossing) {
						return sys.getEventAction(crossing.index) != EventAction::Continue;
					});
					const bool interrupted = first != crossings.end();
					const Real eventTime = interrupted ? first->time : tNew;
					const auto firstIndex = first - crossings.begin();
					if (interrupted) {
						const Real tolerance = EventDetail::TimeTolerance(eventTime, eventTol);
						std::erase_if(crossings, [&](const EventDetail::Crossing& crossing) {
							return direction * (crossing.time - eventTime) > tolerance;
						});
					}
					auto record = [&](const EventDetail::Crossing& crossing) {
						const Vector<Real> state = stateAt(crossing.time);
						result.events.emplace_back(crossing.index, crossing.time, state, crossing.direction,
							sys.eventFunction(crossing.index, crossing.time, state));
					};

					if (interrupted) {
						// Stop ends the integration at once; later events of the same moment do not happen
						const auto stop = std::find_if(crossings.begin() + firstIndex, crossings.end(),
							[&sys](const EventDetail::Crossing& crossing) {
								return sys.getEventAction(crossing.index) == EventAction::Stop;
							});
						const bool stopped = stop != crossings.end();
						if (stopped) crossings.erase(stop + 1, crossings.end());
						for (const auto& crossing : crossings) record(crossing);

						// Dense output up to event time
						while (direction * (tNextOutput - eventTime) <= timeRounding && outputIdx < numOutputPoints) {
							if (direction * (tNextOutput - eventTime) <= 0) {
								if (!storePoint(tNextOutput, stateAt(tNextOutput))) return result;
							}
							advanceOutput();
						}

						t = eventTime;
						x = stateAt(eventTime);
						int stalledEvent = -1;
						for (auto crossing = crossings.begin() + firstIndex; crossing != crossings.end(); ++crossing) {
							if (sys.getEventAction(crossing->index) != EventAction::Restart) continue;
							sys.handleEvent(crossing->index, t, x);
							if (restarts.Stalls(crossing->index, t, eventTol)) stalledEvent = crossing->index;
						}

						if (stopped || stalledEvent >= 0) {
							if (!stopped)
								fail(AlgorithmStatus::Stalled, "Event " + std::to_string(stalledEvent) +
									" restarts the integration again and again at t = " + std::to_string(t) +
									", which never gets past this time");
							result.terminatedByEvent = stopped;
							result.finalTime = t;
							result.finalState = x;
							if (result.solution.getTValue(result.solution.size() - 1) != t)
								storePoint(t, x);
							return result;
						}

						// Reset integration from event point; later crossings of this step
						// belong to the discarded trajectory and are re-detected afterwards.
						if (direction * (tEnd - t) <= 0) break;
						ODEStepperDetail::EvaluateRHS(system, t, x, dxdt);
						finder.Reset(t, x, crossings, eventValue, nudge);
						this->_stepper.resetFSAL();

						// Re-estimate step size; a state of zero makes the estimate very small
						h = this->EstimateInitialStepBounded(t, x, tEnd, eps, std::numeric_limits<Real>::infinity());
						h = std::max(h, 16 * std::max(EventDetail::Spacing(t), timeRounding));
						h = direction * std::min(h, std::abs(tEnd - t));
						continue; // Skip normal update
					}
					for (const auto& crossing : crossings) record(crossing);

					// Dense output for this step
					while (direction * (tNextOutput - tNew) <= timeRounding && outputIdx < numOutputPoints) {
						if (direction * (tNextOutput - tNew) <= 0) {
							Vector<Real> xInterp = this->_stepper.interpolate(tNextOutput);
							if (!storePoint(tNextOutput, xInterp)) return result;
						}
						advanceOutput();
					}

					// Update for next step
					t = tNew;
					h = stepResult.hNext;
				} else {
					h = stepResult.hNext;
				}

				if (std::abs(h) < timeRounding && direction * (tEnd - t) > 0) {
					throw ODESolverError("Step size too small in integrateWithEvents");
				}
			}

			// Ensure final point
			if (result.solution.getTValue(result.solution.size() - 1) != tEnd) {
				if (!storePoint(tEnd, x)) return result;
			}

			result.finalTime = t;
			result.finalState = x;
			return result;
		}
	};

	// Convenient type aliases for event detection integrators
	using DormandPrince5EventIntegrator = ODEEventDetectionIntegrator<DormandPrince5_Stepper>;
	using CashKarpEventIntegrator = ODEEventDetectionIntegrator<CashKarp_Stepper>;
	using DormandPrince8EventIntegrator = ODEEventDetectionIntegrator<DormandPrince8_Stepper>;
	using BulirschStoerEventIntegrator = ODEEventDetectionIntegrator<BulirschStoer_Stepper>;

} // namespace MML

#endif // MML_ODE_SOLVER_EVENT_DETECTION_H
