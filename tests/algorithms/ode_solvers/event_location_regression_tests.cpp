///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML) Tests                            ///
///  Events that ODE and DAE integration used to miss, lose or locate wrongly         ///
///////////////////////////////////////////////////////////////////////////////////////////
#include <catch2/catch_all.hpp>
#include "../../TestPrecision.h"

#include <functional>
#include <memory>

#ifdef MML_USE_SINGLE_HEADER
#include <MML.h>
#else
#include <mml/algorithms/DAESolvers.h>
#include <mml/algorithms/ODESolvers/ODESolverEventDetection.h>
#endif

using namespace MML;
using Catch::Matchers::WithinAbs;

namespace MML::Tests::Algorithms::EventLocationRegressionTests {

	struct Event {
		std::function<Real(Real, const Vector<Real>&)> value;
		EventAction action = EventAction::Continue;
		EventDirection direction = EventDirection::Both;
		std::function<void(Vector<Real>&)> handler = [](Vector<Real>&) {};
	};

	/// A body with position x[0] and velocity x[1] under constant acceleration.
	class Body : public IODESystemWithEvents {
	public:
		Real acceleration = 0;
		std::vector<Event> events;

		int getDim() const override { return 2; }
		void derivs(Real, const Vector<Real>& x, Vector<Real>& dxdt) const override {
			dxdt[0] = x[1];
			dxdt[1] = acceleration;
		}
		int getNumEvents() const override { return static_cast<int>(events.size()); }
		Real eventFunction(int i, Real t, const Vector<Real>& x) const override { return events[i].value(t, x); }
		EventDirection getEventDirection(int i) const override { return events[i].direction; }
		EventAction getEventAction(int i) const override { return events[i].action; }
		void handleEvent(int i, Real, Vector<Real>& x) const override { events[i].handler(x); }
	};

	template<class Integrator = DormandPrince5EventIntegrator>
	EventResult Run(const Body& body, const Vector<Real>& x0, Real t0, Real tEnd, Real h0 = 0) {
		Integrator integrator(body);
		return integrator.integrateWithEvents(body, x0, t0, tEnd, Real(0.125), TOL(1e-10, 1e-5),
			Precision::EventTolerance, h0);
	}

	Event Floor(Real restitution) {
		return {[](Real, const Vector<Real>& x) { return x[0]; }, EventAction::Restart, EventDirection::Decreasing,
			[restitution](Vector<Real>& x) { x[1] *= -restitution; }};
	}

	TEST_CASE("Events - Two crossings of one function inside a step are both found", "[ODEEventDetection][event-location]") {
		Body body;
		body.acceleration = -2;	// x = t(1-t) crosses 0.09 at 0.1 and 0.9
		body.events = {{[](Real, const Vector<Real>& x) { return x[0] - Real(0.09); }}};
		auto check = [](const EventResult& result) {
			REQUIRE(result.events.size() == 2);
			REQUIRE_THAT(result.events[0].time, WithinAbs(Real(0.1), TOL(1e-9, 1e-4)));
			REQUIRE_THAT(result.events[1].time, WithinAbs(Real(0.9), TOL(1e-9, 1e-4)));
			REQUIRE(result.events[0].direction == EventDirection::Increasing);
			REQUIRE(result.events[1].direction == EventDirection::Decreasing);
		};
		check(Run(body, Vector<Real>{0, 1}, 0, 1, 1));
		check(Run<CashKarpEventIntegrator>(body, Vector<Real>{0, 1}, 0, 1, 1));
		check(Run<DormandPrince8EventIntegrator>(body, Vector<Real>{0, 1}, 0, 1, 1));
		check(Run<BulirschStoerEventIntegrator>(body, Vector<Real>{0, 1}, 0, 1, 1));

		SECTION("Backward") {
			auto result = Run(body, Vector<Real>{0, -1}, 1, 0, 1);
			REQUIRE(result.events.size() == 2);
			REQUIRE_THAT(result.events[0].time, WithinAbs(Real(0.9), TOL(1e-9, 1e-4)));
			REQUIRE_THAT(result.events[1].time, WithinAbs(Real(0.1), TOL(1e-9, 1e-4)));
			REQUIRE(result.events[0].direction == EventDirection::Increasing);
		}
	}

	TEST_CASE("Events - A bouncing ball stays above the floor", "[ODEEventDetection][event-location]") {
		Body ball;
		ball.acceleration = Real(-9.81);
		ball.events = {Floor(1)};
		// Every flight takes 2*sqrt(2/9.81), and the integrator can cover it in one step
		const Real flight = 2 * std::sqrt(2 / Real(9.81));
		auto result = Run(ball, Vector<Real>{1, 0}, 0, 10);
		REQUIRE(result.status == AlgorithmStatus::Success);
		REQUIRE(result.events.size() == 11);
		for (size_t i = 0; i < result.events.size(); ++i)
			REQUIRE_THAT(result.events[i].time, WithinAbs((Real(i) + Real(0.5)) * flight, TOL(1e-7, 2e-2)));
		for (int i = 0; i < result.solution.size(); ++i)
			REQUIRE(result.solution.getXValue(i, 0) > TOL(-1e-9, -1e-3));
	}

	TEST_CASE("Events - Bounces that pile up end with Stalled", "[ODEEventDetection][event-location]") {
		Body ball;
		ball.acceleration = Real(-9.81);
		ball.events = {Floor(Real(0.5))};
		auto result = Run(ball, Vector<Real>{1, 0}, 0, 10);
		const Real rest = std::sqrt(2 / Real(9.81)) * 3;	// t1 (1 + 2 (1/2 + 1/4 + ...))
		REQUIRE(result.status == AlgorithmStatus::Stalled);
		REQUIRE_FALSE(result.error_message.empty());
		REQUIRE_FALSE(result.terminatedByEvent);
		REQUIRE_THAT(result.finalTime, WithinAbs(rest, TOL(1e-7, 1e-3)));
		REQUIRE_THAT(result.finalState[0], WithinAbs(Real(0), TOL(1e-7, 1e-3)));
		REQUIRE(result.solution.getTValue(result.solution.size() - 1) == result.finalTime);
	}

	TEST_CASE("Events - Simultaneous events are all handled", "[ODEEventDetection][event-location]") {
		Body body;
		auto clock = [](Real t, const Vector<Real>&) { return t - Real(0.3); };
		auto position = [](Real, const Vector<Real>& x) { return x[0] - Real(0.3); };
		body.events = {
			{clock, EventAction::Restart, EventDirection::Both, [](Vector<Real>& x) { x[0] += 10; }},
			{position, EventAction::Restart, EventDirection::Both, [](Vector<Real>& x) { x[1] += 1; }},
			{clock, EventAction::Continue}};
		auto result = Run(body, Vector<Real>{0, 1}, 0, 1, 1);
		REQUIRE(result.status == AlgorithmStatus::Success);
		REQUIRE(result.events.size() == 3);
		REQUIRE_THAT(result.finalState[0], WithinAbs(Real(0.3) + 10 + 2 * Real(0.7), TOL(1e-9, 1e-4)));
		REQUIRE_THAT(result.finalState[1], WithinAbs(Real(2), TOL(1e-12, 1e-6)));

		SECTION("A Stop at the same time as a Restart still stops") {
			body.events[1].action = EventAction::Stop;
			auto stopped = Run(body, Vector<Real>{0, 1}, 0, 1, 1);
			REQUIRE(stopped.terminatedByEvent);
			REQUIRE_THAT(stopped.finalTime, WithinAbs(Real(0.3), TOL(1e-9, 1e-4)));
		}
	}

	TEST_CASE("Events - The time tolerance is not compared with the event function", "[ODEEventDetection][event-location]") {
		// Values far below the time tolerance used to end the search at its first guess
		for (Real scale : {TOL(1e-15, 1e-9), Real(1), TOL(1e15, 1e9)}) {
			CAPTURE(scale);
			Body body;
			body.events = {{[scale](Real t, const Vector<Real>&) { return scale * (t * t * t - Real(0.008)); }}};
			auto result = Run(body, Vector<Real>{0, 1}, 0, 1, 1);
			REQUIRE(result.events.size() == 1);
			REQUIRE_THAT(result.events[0].time, WithinAbs(Real(0.2), TOL(1e-11, 1e-5)));
		}
	}

	TEST_CASE("Events - A restart at the final time ends the integration", "[ODEEventDetection][event-location]") {
		Body body;
		body.events = {{[](Real t, const Vector<Real>&) { return t - 1; }, EventAction::Restart, EventDirection::Both,
			[](Vector<Real>& x) { x[0] = 5; }}};
		auto result = Run(body, Vector<Real>{0, 1}, 0, 1, 1);
		REQUIRE(result.status == AlgorithmStatus::Success);
		REQUIRE(result.events.size() == 1);
		REQUIRE(result.finalState[0] == Real(5));
	}

	/// x' = 1, y = x
	class MovingDAE : public IODESystemDAEWithEvents {
	public:
		struct DAEEvent {
			std::function<Real(Real, Real)> value;
			EventAction action = EventAction::Continue;
			std::function<void(Vector<Real>&)> handler = [](Vector<Real>&) {};
		};
		std::vector<DAEEvent> events;

		int getDiffDim() const override { return 1; }
		int getAlgDim() const override { return 1; }
		void diffEqs(Real, const Vector<Real>&, const Vector<Real>&, Vector<Real>& dxdt) const override { dxdt[0] = 1; }
		void algConstraints(Real, const Vector<Real>& x, const Vector<Real>& y, Vector<Real>& g) const override { g[0] = y[0] - x[0]; }
		void jacobian_fx(Real, const Vector<Real>&, const Vector<Real>&, Matrix<Real>& m) const override { m(0, 0) = 0; }
		void jacobian_fy(Real, const Vector<Real>&, const Vector<Real>&, Matrix<Real>& m) const override { m(0, 0) = 0; }
		void jacobian_gx(Real, const Vector<Real>&, const Vector<Real>&, Matrix<Real>& m) const override { m(0, 0) = -1; }
		void jacobian_gy(Real, const Vector<Real>&, const Vector<Real>&, Matrix<Real>& m) const override { m(0, 0) = 1; }
		int getNumEvents() const override { return static_cast<int>(events.size()); }
		Real eventFunction(int i, Real t, const Vector<Real>&, const Vector<Real>& y) const override { return events[i].value(t, y[0]); }
		EventAction getEventAction(int i) const override { return events[i].action; }
		void handleEvent(int i, Real, Vector<Real>& x, Vector<Real>&) const override { events[i].handler(x); }

		DAEEventResult Run() {
			DAESolverConfig config;
			config.step_size = 1;
			return SolveDAEBackwardEulerWithEvents(*this, 0, Vector<Real>{0}, Vector<Real>{0}, 1, config);
		}
	};

	TEST_CASE("DAE events - Double, simultaneous and small-valued crossings", "[dae][events][event-location]") {
		MovingDAE dae;
		SECTION("Two crossings of one function inside a step") {
			dae.events = {{[](Real, Real y) { return (y - Real(0.25)) * (y - Real(0.65)); }}};
			auto result = dae.Run();
			REQUIRE(result.integration.status == AlgorithmStatus::Success);
			REQUIRE(result.events.size() == 2);
			REQUIRE_THAT(result.events[0].time, WithinAbs(Real(0.25), TOL(1e-9, 1e-4)));
			REQUIRE_THAT(result.events[1].time, WithinAbs(Real(0.65), TOL(1e-9, 1e-4)));
		}
		SECTION("Simultaneous restarts are both handled") {
			dae.events = {
				{[](Real t, Real) { return t - Real(0.3); }, EventAction::Restart, [](Vector<Real>& x) { x[0] += 10; }},
				{[](Real, Real y) { return y - Real(0.3); }, EventAction::Restart, [](Vector<Real>& x) { x[0] *= 2; }}};
			auto result = dae.Run();
			REQUIRE(result.integration.status == AlgorithmStatus::Success);
			REQUIRE(result.events.size() == 2);
			const Real afterEvents = result.events[0].event_index == 0 ? Real(20.6) : Real(10.6);
			REQUIRE_THAT(result.final_differential_state[0], WithinAbs(afterEvents + Real(0.7), TOL(1e-8, 1e-4)));
			REQUIRE_THAT(result.final_algebraic_state[0], WithinAbs(result.final_differential_state[0], TOL(1e-8, 1e-4)));
		}
		SECTION("Event values below the time tolerance") {
			dae.events = {{[](Real t, Real) { return TOL(1e-12, 1e-8) * (t * t * t - Real(0.008)); }, EventAction::Stop}};
			auto result = dae.Run();
			REQUIRE(result.terminated_by_event);
			REQUIRE_THAT(result.final_time, WithinAbs(Real(0.2), TOL(1e-9, 1e-4)));
		}
		SECTION("Restarts that pile up at one moment") {
			auto remaining = std::make_shared<Real>(Real(0.3));
			// Every restart halves the distance to the next one
			dae.events = {{[remaining](Real, Real y) { return y - *remaining; }, EventAction::Restart,
				[remaining](Vector<Real>& x) { x[0] = 0; *remaining /= 2; }}};
			auto result = dae.Run();
			INFO(result.integration.error_message << " t = " << result.final_time);
			REQUIRE(result.integration.status == AlgorithmStatus::Stalled);
			REQUIRE_FALSE(result.integration.error_message.empty());
		}
	}

} // namespace MML::Tests::Algorithms::EventLocationRegressionTests
