// Regressions for the bugs of the DAE and boundary value solvers found while porting them to MML.NET (wewi.38).
#include "../TestPrecision.h"
#ifndef MML_SINGLE_HEADER_INCLUDE
#include <mml/algorithms/DAESolvers.h>
#include <mml/algorithms/ODESolvers/BVPShootingMethod.h>
#endif
#include <catch2/catch_all.hpp>
#include <cmath>
#include <functional>

using namespace MML;

namespace {
	using Solver = DAESolverResult (*)(IODESystemDAEWithJacobian&, Real, const Vector<Real>&, const Vector<Real>&,
		Real, const DAESolverConfig&);

	struct NamedSolver { const char* name; Solver solve; };

	/// x' = -y, 0 = g(x, y)
	class ConstrainedDecay : public IODESystemDAE {
		std::function<Real(Real, Real)> _g;
	public:
		explicit ConstrainedDecay(std::function<Real(Real, Real)> g) : _g(std::move(g)) {}
		int getDiffDim() const override { return 1; }
		int getAlgDim() const override { return 1; }
		void diffEqs(Real, const Vector<Real>&, const Vector<Real>& y, Vector<Real>& f) const override { f[0] = -y[0]; }
		void algConstraints(Real, const Vector<Real>& x, const Vector<Real>& y, Vector<Real>& g) const override { g[0] = _g(x[0], y[0]); }
	};

	/// x' = 1, y = slope * x, with a constraint on which Newton only converges from nearby
	class SteepConstraint : public IODESystemDAEWithEvents {
	public:
		static constexpr Real slope = 5;
		static Real distance(const Vector<Real>& x, const Vector<Real>& y) { return y[0] - slope * x[0]; }
		int getDiffDim() const override { return 1; }
		int getAlgDim() const override { return 1; }
		void diffEqs(Real, const Vector<Real>&, const Vector<Real>&, Vector<Real>& f) const override { f[0] = 1; }
		void algConstraints(Real, const Vector<Real>& x, const Vector<Real>& y, Vector<Real>& g) const override { g[0] = std::atan(distance(x, y)); }
		void jacobian_fx(Real, const Vector<Real>&, const Vector<Real>&, Matrix<Real>& J) const override { J(0, 0) = 0; }
		void jacobian_fy(Real, const Vector<Real>&, const Vector<Real>&, Matrix<Real>& J) const override { J(0, 0) = 0; }
		void jacobian_gx(Real, const Vector<Real>& x, const Vector<Real>& y, Matrix<Real>& J) const override {
			J(0, 0) = -slope / (1 + distance(x, y) * distance(x, y));
		}
		void jacobian_gy(Real, const Vector<Real>& x, const Vector<Real>& y, Matrix<Real>& J) const override {
			J(0, 0) = 1 / (1 + distance(x, y) * distance(x, y));
		}
		int getNumEvents() const override { return 1; }
		Real eventFunction(int, Real, const Vector<Real>& x, const Vector<Real>&) const override { return x[0] - Real(0.77); }
	};

	/// y'' = f(y)
	class SecondOrder : public IODESystem {
		std::function<Real(Real)> _f;
	public:
		explicit SecondOrder(std::function<Real(Real)> f) : _f(std::move(f)) {}
		int getDim() const override { return 2; }
		void derivs(Real, const Vector<Real>& x, Vector<Real>& f) const override { f[0] = x[1]; f[1] = _f(x[0]); }
	};
}

TEST_CASE("DAE solvers iterate nonlinear constraints down to the tolerance of a step", "[dae][dae-bvp-regressions]") {
	// 0 = y^3 - x: x(t) = (1 - 2t/3)^1.5. With the default settings the first step was refused, because
	// Newton stopped at newton_tol, which is larger than constraint_tol.
	ConstrainedDecay equations([](Real x, Real y) { return y * y * y - x; });
	DAESystemNumericalJacobian system(equations);
	const NamedSolver solver = GENERATE(NamedSolver{"BE", SolveDAEBackwardEuler}, NamedSolver{"BDF2", SolveDAEBDF2},
		NamedSolver{"BDF4", SolveDAEBDF4}, NamedSolver{"Radau", SolveDAERadauIIA}, NamedSolver{"adaptive", SolveDAEBackwardEulerAdaptive});
	CAPTURE(solver.name);
	DAESolverConfig config;
	config.step_size = Real(0.05);
	config.abs_tolerance = config.rel_tolerance = Real(1e-4);
	const auto result = solver.solve(system, 0, Vector<Real>{1}, Vector<Real>{1}, 1, config);
	CAPTURE(result.error_message);
	REQUIRE(result.status == AlgorithmStatus::Success);
	CHECK(result.max_constraint_violation <= config.constraint_tol);
	CHECK(std::abs(result.solution.getXValuesAtEnd()[0] - std::pow(Real(1) / 3, Real(1.5))) < Real(0.01));
}

TEST_CASE("DAE solvers do not add a step for the rounding errors of the time", "[dae][dae-bvp-regressions]") {
	// Ten steps of 0.1 end at 0.9999999999999999; another step of 1e-16 spoiled the spline of the solution.
	ConstrainedDecay equations([](Real x, Real y) { return y - x; });
	DAESystemNumericalJacobian system(equations);
	const NamedSolver solver = GENERATE(NamedSolver{"BE", SolveDAEBackwardEuler}, NamedSolver{"BDF2", SolveDAEBDF2},
		NamedSolver{"BDF4", SolveDAEBDF4}, NamedSolver{"linearly implicit", SolveDAELinearlyImplicit}, NamedSolver{"Radau", SolveDAERadauIIA});
	const int steps = GENERATE(10, 49, 1000);
	const Real direction = GENERATE(Real(1), Real(-1));
	CAPTURE(solver.name, steps, direction);
	DAESolverConfig config;
	config.step_size = Real(1) / steps;
	const auto result = solver.solve(system, 0, Vector<Real>{1}, Vector<Real>{1}, direction, config);
	REQUIRE(result.status == AlgorithmStatus::Success);
	REQUIRE(result.solution.size() == steps + 1);
	CHECK(result.solution.getTValue(steps) == direction);
	const Real last = std::abs(result.solution.getTValue(steps) - result.solution.getTValue(steps - 1));
	CHECK(std::abs(last * steps - 1) < Real(0.01));
}

TEST_CASE("DAE event integration retries a step after a Newton failure", "[dae][events][dae-bvp-regressions]") {
	SteepConstraint system;
	DAESolverConfig config;
	config.step_size = Real(0.5);
	config.max_newton_iter = 6;
	REQUIRE(SolveDAEBackwardEuler(system, 0, Vector<Real>{0}, Vector<Real>{0}, 1, config).status == AlgorithmStatus::Success);
	const auto result = SolveDAEBackwardEulerWithEvents(system, 0, Vector<Real>{0}, Vector<Real>{0}, 1, config);
	CAPTURE(result.integration.error_message);
	REQUIRE(result.integration.status == AlgorithmStatus::Success);
	CHECK(result.integration.rejected_steps > 0);
	CHECK(result.integration.solution.getNumStepsBad() == result.integration.rejected_steps);
	REQUIRE(result.events.size() == 1);
	CHECK(std::abs(result.events[0].time - Real(0.77)) < Real(1e-4));
	CHECK(result.final_time == 1);
}

TEST_CASE("Numerical DAE Jacobians adapt to small variables and to the domain", "[dae][numjac][dae-bvp-regressions]") {
	const Real tolerance = std::is_same_v<Real, float> ? Real(0.01) : Real(1e-6);
	const Real small = std::is_same_v<Real, float> ? Real(1e-3) : Real(1e-6);
	const Vector<Real> at{small};
	Matrix<Real> fx(1, 1), fy(1, 1), gx(1, 1), gy(1, 1);
	SECTION("A saturating term with a small constant") {
		const Real K = small;		// the fixed step was far larger than K and gave nearly 0 instead of -1/4
		ConstrainedDecay equations([K](Real x, Real y) { return y - K * x / (K + x); });
		DAESystemNumericalJacobian(equations).allJacobians(0, at, at, fx, fy, gx, gy);
		CHECK(std::abs(gx(0, 0) + Real(0.25)) < tolerance);
		CHECK(std::abs(gy(0, 0) - 1) < tolerance);
		CHECK(std::abs(fx(0, 0)) < tolerance);
		CHECK(std::abs(fy(0, 0) + 1) < tolerance);
	}
	SECTION("A square root of a small value") {
		ConstrainedDecay equations([](Real x, Real y) { return std::sqrt(y) - std::sqrt(x); });	// was NaN
		DAESystemNumericalJacobian system(equations);
		system.jacobian_gy(0, at, at, gy);
		system.jacobian_gx(0, at, at, gx);
		CHECK(std::abs(gy(0, 0) * 2 * std::sqrt(small) - 1) < tolerance);
		CHECK(std::abs(gx(0, 0) * 2 * std::sqrt(small) + 1) < tolerance);
	}
	SECTION("A variable that is nearly zero next to values around 1") {
		// Its own size is no useful step: 3x disappears in the rounding of 2y - 1.
		const Real tiny = std::numeric_limits<Real>::epsilon() * GENERATE(Real(1e-3), Real(1), Real(30), Real(1e4), Real(1e5));
		ConstrainedDecay equations([](Real x, Real y) { return 3 * x + 2 * y - 1; });
		DAESystemNumericalJacobian(equations).allJacobians(0, Vector<Real>{tiny}, Vector<Real>{Real(0.5)}, fx, fy, gx, gy);
		CHECK(std::abs(gx(0, 0) - 3) < 3 * tolerance);
		CHECK(std::abs(gy(0, 0) - 2) < 3 * tolerance);
	}
}

TEST_CASE("Shooting methods do not depend on the unit of the solution", "[bvp_shooting][dae-bvp-regressions]") {
	// y'' = y, y(0) = 0, y(1) = size: y'(0) = size / sinh(1)
	SecondOrder system([](Real y) { return y; });
	const Real size = GENERATE(Real(1e-12), Real(1e-5), Real(1), Real(1e6), Real(1e9));
	const Real slope = size / std::sinh(Real(1));
	const Real tolerance = std::is_same_v<Real, float> ? Real(1e-4) : Real(1e-9);
	CAPTURE(size);

	const auto single = BVPShootingSolver(system, 200).solvePositionBVP(0, 1, 0, size, 0, 1);
	CAPTURE(single.failureDetails);
	REQUIRE(single.success());
	CHECK(std::abs(single.shootingParams[0] / slope - 1) < tolerance);

	ShootingConfig config;
	config.unknownIndices = {1};
	config.unknownGuesses = {0};
	config.targetIndices = {0};
	config.targetValues = {size};
	const auto multiple = BVPShootingSolverND(system, 200).solve(0, 1, Vector<Real>(2), config);
	CAPTURE(multiple.failureDetails);
	REQUIRE(multiple.success());
	CHECK(std::abs(multiple.shootingParams[0] / slope - 1) < tolerance);
}

TEST_CASE("Shooting reports a problem without a solution", "[bvp_shooting][dae-bvp-regressions]") {
	// y'' = -y with y(0) = 0 gives y(pi) = 0 for every slope. A huge slope makes the error at the end
	// small in comparison with the solution, and must not count as a solution.
	SecondOrder oscillator([](Real y) { return -y; });
	const auto single = BVPShootingSolver<>(oscillator).solvePositionBVP(0, Constants::PI, 0, 1, 0, 1);
	CHECK_FALSE(single.converged);
	CHECK_FALSE(single.failureDetails.empty());

	ShootingConfig config;
	config.unknownIndices = {1};
	config.unknownGuesses = {Real(0.5)};
	config.targetIndices = {0};
	config.targetValues = {1};
	const auto newton = BVPShootingSolverND<>(oscillator).solve(0, Constants::PI, Vector<Real>(2), config);
	CHECK_FALSE(newton.converged);
	CHECK_FALSE(newton.failureDetails.empty());
}

TEST_CASE("Shooting resolves a parameter that is far smaller than its bracket", "[bvp_shooting][dae-bvp-regressions]") {
	// y' = rate * s: the root 1 / rate was not found, because s was only resolved to an absolute 1e-10.
	const Real rate = 4 / Precision::BVPTolerance;
	struct Linear : IODESystem {
		Real rate;
		explicit Linear(Real r) : rate(r) {}
		int getDim() const override { return 2; }
		void derivs(Real, const Vector<Real>& x, Vector<Real>& f) const override { f[0] = rate * x[1]; f[1] = 0; }
	} system(rate);
	const auto result = BVPShootingSolver(system, 1).solvePositionBVP(0, 1, 0, 1, 0, 1);
	REQUIRE(result.success());
	CHECK(std::abs(result.shootingParams[0] * rate - 1) < Real(1e-4));
}

TEST_CASE("Shooting finds both solutions of the Bratu problem", "[bvp_shooting][dae-bvp-regressions]") {
	// y'' = -exp(y), y(0) = y(1) = 0 with y'(0) = 0.549352728... and 10.846899...
	SecondOrder system([](Real y) { return -std::exp(y); });
	const auto lower = BVPShootingSolver(system).solvePositionBVP(0, 1, 0, 0, 0, 1);
	const auto upper = BVPShootingSolver(system).solvePositionBVP(0, 1, 0, 0, 8, 12);
	REQUIRE(lower.success());
	REQUIRE(upper.success());
	CHECK(std::abs(lower.shootingParams[0] - Real(0.5493527)) < Real(1e-4));
	CHECK(std::abs(upper.shootingParams[0] - Real(10.846899)) < Real(2e-3));
}
