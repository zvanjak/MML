// Regressions found while comparing the dynamical-systems code with known results (Release 2.1).
#include "../TestPrecision.h"
#ifndef MML_SINGLE_HEADER_INCLUDE
#include <mml/systems/DynamicalSystem.h>
#endif
#include <catch2/catch_all.hpp>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <vector>

using namespace MML;
using namespace MML::Systems;

namespace {
	/// Fails instead of running for hours when the step size collapses.
	template<typename System>
	class Limited : public System {
	public:
		mutable int calls = 0;
		int limit = 2000000;
		void derivs(Real time, const Vector<Real>& state, Vector<Real>& derivative) const override {
			if (++calls > limit) throw std::runtime_error("step size collapsed at t = " + std::to_string(time));
			System::derivs(time, state, derivative);
		}
	};

	class NumericalJacobianPendulum : public Limited<DoublePendulumSystem> {
	public:
		void jacobian(Real time, const Vector<Real>& state, Matrix<Real>& J) const override {
			IDynamicalSystem::jacobian(time, state, J);
		}
	};

	class Pendulum : public DynamicalSystemBase<2, 0> {
	public:
		void derivs(Real, const Vector<Real>& y, Vector<Real>& dydt) const override {
			dydt[0] = y[1];
			dydt[1] = -std::sin(y[0]);
		}
		void jacobian(Real, const Vector<Real>& y, Matrix<Real>& J) const override {
			J = Matrix<Real>(2, 2, {0, 1, -std::cos(y[0]), 0});
		}
	};

	std::vector<std::unique_ptr<IDynamicalSystem>> AllModels() {
		std::vector<std::unique_ptr<IDynamicalSystem>> models;
		models.push_back(std::make_unique<LorenzSystem>());
		models.push_back(std::make_unique<RosslerSystem>());
		models.push_back(std::make_unique<VanDerPolSystem>());
		models.push_back(std::make_unique<DuffingSystem>());
		models.push_back(std::make_unique<ChuaCircuit>());
		models.push_back(std::make_unique<HenonHeilesSystem>());
		models.push_back(std::make_unique<DoublePendulumSystem>(Real(1), Real(2), Real(1), Real(1.5), Real(9)));
		return models;
	}
}

TEST_CASE("Regular motion is not reported as chaotic", "[DynamicalRegressions]") {
	SECTION("limit cycle") {
		VanDerPolSystem system;
		CHECK_FALSE(LyapunovAnalyzer::Compute(system, system.getDefaultInitialCondition(), 200).isChaotic);
	}
	SECTION("pendulum, whose exponent estimate is ln(t)/t") {
		Pendulum system;
		const Vector<Real> start{1, 0};
		const auto result = LyapunovAnalyzer::Compute(system, start, 200);
		CHECK(result.maxExponent > Precision::LyapunovChaosThreshold);
		CHECK_FALSE(result.isChaotic);
		CHECK(std::isinf(DynamicalSystemAnalyzer<>(system).GetLyapunovTime(start, 200)));
		const auto report = DynamicalSystemAnalyzer<>(system).Analyze(start, {}, 200);
		CHECK_FALSE(report.isChaotic);
		CHECK(std::isinf(report.lyapunovTime));
	}
	SECTION("Henon-Heiles at low energy") {
		HenonHeilesSystem system(Real(0.05));
		CHECK_FALSE(LyapunovAnalyzer::Compute(system, system.getDefaultInitialCondition(), 200).isChaotic);
	}
}

TEST_CASE("Chaotic motion is still reported as chaotic", "[DynamicalRegressions]") {
	LorenzSystem lorenz;
	RosslerSystem rossler;
	ChuaCircuit chua;
	CHECK(LyapunovAnalyzer::Compute(lorenz, lorenz.getDefaultInitialCondition(), 50).isChaotic);
	CHECK(LyapunovAnalyzer::Compute(rossler, Vector<Real>{1, 1, 0}, 400).isChaotic);
	const auto result = LyapunovAnalyzer::Compute(chua, chua.getDefaultInitialCondition(), 200);
	CHECK(result.isChaotic);
	CHECK(result.maxExponent < 1);	// 3.5 when the solution stays at the unstable origin
}

TEST_CASE("Double pendulum exponents finish and do not depend on how the Jacobian is computed", "[DynamicalRegressions]") {
	Limited<DoublePendulumSystem> exact;
	NumericalJacobianPendulum numerical;
	for (const auto& start : {Vector<Real>{Real(0.5), Real(0.5), 0, 0}, Vector<Real>{2, 2, 0, 0}}) {
		const auto first = LyapunovAnalyzer::Compute(exact, start, 5);
		const auto second = LyapunovAnalyzer::Compute(numerical, start, 5);
		CHECK(IsWithinAbs(first.maxExponent, second.maxExponent, Real(0.001)));
	}
	const auto chaotic = LyapunovAnalyzer::Compute(exact, Vector<Real>{2, 2, 0, 0}, 40);
	CHECK(chaotic.isChaotic);
}

TEST_CASE("Models that declare an analytical Jacobian return the derivatives of their equations", "[DynamicalRegressions]") {
	const Real h = std::cbrt(std::numeric_limits<Real>::epsilon());
	for (const auto& model : AllModels()) {
		REQUIRE(model->hasAnalyticalJacobian());
		const int n = model->getDim();
		Vector<Real> state(n), forward(n), backward(n);
		for (int i = 0; i < n; ++i) state[i] = Real(0.7) - Real(0.4) * i;
		Matrix<Real> J(n, n);
		model->jacobian(0, state, J);
		for (int column = 0; column < n; ++column) {
			Vector<Real> shifted = state;
			shifted[column] = state[column] + h;
			model->derivs(0, shifted, forward);
			shifted[column] = state[column] - h;
			model->derivs(0, shifted, backward);
			for (int row = 0; row < n; ++row)
				CHECK(IsWithinAbs(J(row, column), (forward[row] - backward[row]) / (2 * h), 1000 * h * h + 100 * h * h));
		}
	}
}

TEST_CASE("Default initial states are not equilibria", "[DynamicalRegressions]") {
	for (const auto& model : AllModels()) {
		Vector<Real> derivative(model->getDim());
		model->derivs(0, model->getDefaultInitialCondition(), derivative);
		CHECK(derivative.NormL2() > Real(0.01));
	}
}

TEST_CASE("Henon-Heiles starts with the energy it was given", "[DynamicalRegressions]") {
	for (Real energy : {Real(0), Real(0.05), Real(0.125)}) {
		HenonHeilesSystem system(energy);
		CHECK(IsWithinAbs(system.getEnergy(system.getDefaultInitialCondition()), energy, Precision::LooseTolerance));
	}
}

TEST_CASE("Model properties follow the equations and parameters", "[DynamicalRegressions]") {
	CHECK(RosslerSystem().isDissipative());
	CHECK(VanDerPolSystem().isDissipative());
	CHECK(ChuaCircuit().isDissipative());
	CHECK(DuffingSystem().isDissipative());
	CHECK_FALSE(DuffingSystem(0).isDissipative());
	CHECK_FALSE(VanDerPolSystem(0).isDissipative());

	DuffingSystem duffing;
	REQUIRE(duffing.isAutonomous());
	const auto report = DynamicalSystemAnalyzer<>(duffing).Analyze(Vector<Real>{Real(0.1), 0, 0}, {}, 20);
	CHECK(report.fixedPoints.empty());
	CHECK(IsWithinAbs(report.lyapunov.sum, Real(-0.3), Real(0.001)));
}

TEST_CASE("A state at rest gives one point in the bifurcation diagram", "[DynamicalRegressions]") {
	LorenzSystem lorenz;
	const auto diagram = BifurcationAnalyzer::Sweep(lorenz, 1, 5, 15, 3, Vector<Real>{1, 1, 1}, 2, 100, 20);
	for (int i = 0; i < 3; ++i) {
		REQUIRE(diagram.attractorValues[i].size() == 1);
		CHECK(IsWithinAbs(diagram.attractorValues[i][0], diagram.parameterValues[i] - 1, Real(0.001)));
	}
}

TEST_CASE("Bifurcation maxima do not depend on the initial step", "[DynamicalRegressions]") {
	VanDerPolSystem system;
	for (Real step : {Real(0.01), Real(0.5), Real(2)}) {
		const auto diagram = BifurcationAnalyzer::Sweep(system, 0, 1, 1, 1, Vector<Real>{2, 0}, 0, 50, 30, step);
		const auto& maxima = diagram.attractorValues.front();
		REQUIRE(maxima.size() >= 4);	// the period is 6.66
		REQUIRE(maxima.size() <= 5);
		for (Real maximum : maxima)
			CHECK(IsWithinAbs(maximum, Real(2.00862), Real(0.0001)));
	}
}

TEST_CASE("Exact exponents of maps agree with the computed ones", "[DynamicalRegressions]") {
	for (Real r : {Real(0.5), Real(1.5), Real(2.8), Real(3.2), Real(3.4)}) {
		LogisticMap map(r);
		const auto computed = DiscreteMapLyapunov<1>::Compute(map, Vector<Real>{Real(0.3)}, 10000, 1000);
		CHECK(IsWithinAbs(map.analyticalLyapunov(), computed.maxExponent, Real(0.001)));
	}
	CHECK(IsWithinAbs(LogisticMap(4).analyticalLyapunov(), std::log(Real(2)), Precision::LooseTolerance));
	CHECK(std::isnan(LogisticMap(Real(3.9)).analyticalLyapunov()));
	CHECK(IsWithinAbs(TentMap(-2).analyticalLyapunov(), std::log(Real(2)), Precision::LooseTolerance));
}
