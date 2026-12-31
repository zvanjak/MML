/////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML) Tests                            ///
///  Optimizers must not report convergence away from a minimum                       ///
/////////////////////////////////////////////////////////////////////////////////////////
#include <catch2/catch_all.hpp>
#include "../../TestPrecision.h"

#include <random>

#ifdef MML_USE_SINGLE_HEADER
#include <MML.h>
#else
#include <mml/algorithms/Optimization/OptimizationMultidim.h>
#include <mml/algorithms/Optimization/Constraints/BoxConstrainedNelderMead.h>
#include <mml/algorithms/Optimization/Constraints/BoxConstrainedPowell.h>
#endif

using namespace MML;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using namespace MML::Optimization;

namespace MML::Tests::Algorithms::FalseConvergenceRegressionTests {

	/// (x - 0.5)^2 + (y - 0.5)^2
	const ScalarFunctionFromStdFunc<2> Paraboloid([](const VectorN<Real, 2>& x) {
		return (x[0] - Real(0.5)) * (x[0] - Real(0.5)) + (x[1] - Real(0.5)) * (x[1] - Real(0.5));
	});

	void CheckMinimum(const MultidimOptimizationResult& result, Real x, Real y) {
		INFO(result.algorithm_name << ": (" << result.xmin[0] << ", " << result.xmin[1] << "), f = " << result.fmin);
		CHECK(result.converged);
		CHECK_THAT(result.xmin[0], WithinAbs(x, TOL(1e-4, 2e-2)));
		CHECK_THAT(result.xmin[1], WithinAbs(y, TOL(1e-4, 2e-2)));
	}

	TEST_CASE("False convergence - Nelder-Mead with equal values around the minimum", "[Optimization][NelderMead][false-convergence]") {
		// All corners of the first simplex have the value 0.5
		CheckMinimum(NelderMead().Minimize(Paraboloid, VectorN<Real, 2>{0, 0}), Real(0.5), Real(0.5));
		const BoundConstraints box(VectorN<Real, 2>{0, 0}, VectorN<Real, 2>{1, 1});
		CheckMinimum(BoxConstrainedNelderMeadMinimize(Paraboloid, VectorN<Real, 2>{0, 0}, box), Real(0.5), Real(0.5));
	}

	TEST_CASE("False convergence - Powell within bounds", "[Optimization][BoxPowell][false-convergence]") {
		const BoundConstraints box(VectorN<Real, 2>{0, 0}, VectorN<Real, 2>{1, 1});
		int outside = 0;
		// Minimum of the second function on the edge x = 1, at y = 0.75
		const ScalarFunctionFromStdFunc<2> interior([&](const VectorN<Real, 2>& x) {
			if (!box.IsFeasible(x, 0)) ++outside;
			return Paraboloid(x);
		});
		const ScalarFunctionFromStdFunc<2> edge([&](const VectorN<Real, 2>& x) {
			if (!box.IsFeasible(x, 0)) ++outside;
			const Real u = x[0] - 2, v = x[1] - Real(1.25);
			return u * u + v * v - u * v;
		});
		for (Real x : {Real(0), Real(0.3), Real(1)})
			for (Real y : {Real(0), Real(0.7), Real(1)}) {
				CAPTURE(x, y);
				CheckMinimum(BoxConstrainedPowellMinimize(interior, VectorN<Real, 2>{x, y}, box), Real(0.5), Real(0.5));
				CheckMinimum(BoxConstrainedPowellMinimize(edge, VectorN<Real, 2>{x, y}, box), Real(1), Real(0.75));
			}
		CHECK(outside == 0);
	}

	TEST_CASE("False convergence - Powell within half-open bounds", "[Optimization][BoxPowell][false-convergence]") {
		const Real infinity = std::numeric_limits<Real>::infinity();
		const BoundConstraints bounds(VectorN<Real, 2>{1, -infinity}, VectorN<Real, 2>{infinity, 100});
		const ScalarFunctionFromStdFunc<2> f([](const VectorN<Real, 2>& x) { return x[0] * x[0] + (x[1] + 30) * (x[1] + 30); });
		CheckMinimum(BoxConstrainedPowellMinimize(f, VectorN<Real, 2>{5, 5}, bounds), 1, -30);
		const ScalarFunctionFromStdFunc<2> unbounded([](const VectorN<Real, 2>& x) { return -x[0]; });
		CHECK_THROWS_AS(BoxConstrainedPowellMinimize(unbounded, VectorN<Real, 2>{5, 5}, bounds), MultidimOptimizationError);
	}

	/// (x - 1)^2 + (y - 2)^2 with a wrong gradient
	class WrongGradient : public IDifferentiableScalarFunction<2> {
		bool _constant;

	public:
		explicit WrongGradient(bool constant) : _constant(constant) {}
		Real operator()(const VectorN<Real, 2>& x) const override {
			return (x[0] - 1) * (x[0] - 1) + (x[1] - 2) * (x[1] - 2);
		}
		void Gradient(const VectorN<Real, 2>& x, VectorN<Real, 2>& gradient) const override {
			gradient[0] = _constant ? Real(1000) : -2 * (x[0] - 1);
			gradient[1] = _constant ? 2 * (x[1] - 2) : -2 * (x[1] - 2);
		}
	};

	TEST_CASE("False convergence - Gradient methods with a wrong gradient", "[Optimization][BFGS][LBFGS][CG][false-convergence]") {
		const VectorN<Real, 2> start{0, 0};
		for (bool constant : {false, true}) {
			CAPTURE(constant);
			const WrongGradient f(constant);
			for (const auto& result : {BFGS().Minimize(f, start), LBFGS().Minimize(f, start)}) {
				CHECK_FALSE(result.converged);
				CHECK(result.status == AlgorithmStatus::Stalled);
				CHECK_FALSE(result.error_message.empty());
			}
		}
		const auto result = ConjugateGradient().Minimize(WrongGradient(true), start);
		CHECK_FALSE(result.converged);
		CHECK(result.status == AlgorithmStatus::Stalled);
	}

} // namespace MML::Tests::Algorithms::FalseConvergenceRegressionTests
