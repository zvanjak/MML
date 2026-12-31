/////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML) Tests                            ///
///  Integrals where adaptive refinement used to give up, or lost the sign            ///
/////////////////////////////////////////////////////////////////////////////////////////
#include <catch2/catch_all.hpp>
#include "../../TestPrecision.h"

#include <random>

#ifdef MML_USE_SINGLE_HEADER
#include <MML.h>
#else
#include <mml/core/Integration/GaussKronrod.h>
#include <mml/core/Integration/Integration2DAdaptive.h>
#include <mml/core/Integration/Integration3DAdaptive.h>
#endif

using namespace MML;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using namespace MML::Integration;

namespace MML::Tests::Core::AdaptiveRefinementRegressionTests {

	const Real Tolerance = TOL(1e-9, 1e-3);

	template<class Result>
	void CheckConverged(const Result& result, Real expected) {
		INFO("value " << result.value << ", expected " << expected << ", estimate " << result.error_estimate);
		CHECK(result.status == AlgorithmStatus::Success);
		CHECK_THAT(result.value, WithinAbs(expected, Tolerance));
	}

	TEST_CASE("Adaptive refinement - Many oscillations", "[adaptive][integration][refinement]") {
		// At the loose tolerances of float, a few nodes per period can agree by chance
		if constexpr (!std::is_same_v<Real, float>) {
			// The error does not fall before the cells are shorter than a period
			const Real expected = 5 - std::sin(Real(20000)) / 4000;
			auto f = [](Real x) { const Real s = std::sin(1000 * x); return s * s; };
			for (GKRule rule : {GKRule::GK15, GKRule::GK21, GKRule::GK31})
				CheckConverged(IntegrateGKAdaptiveDetailed(f, 0, 10, Tolerance, Tolerance, 50, rule), expected);
		}
	}

	TEST_CASE("Adaptive refinement - Singularities at the ends", "[adaptive][integration][refinement]") {
		CheckConverged(IntegrateGKAdaptiveDetailed([](Real x) { return 1 / std::sqrt(x); }, 0, 1, Tolerance), 2);
		CheckConverged(IntegrateGKAdaptiveDetailed([](Real x) { return std::log(x); }, 0, 1, Tolerance), -1);

		// Away from zero the nodes cannot come as close to the singularity. That limits the accuracy, but the
		// integrand must not be evaluated at the singularity.
		for (bool upper : {false, true}) {
			auto f = [upper](Real x) { return 1 / std::sqrt(upper ? 2 - x : x - 1); };
			auto result = IntegrateGKAdaptiveDetailed(f, 1, 2, Tolerance);
			INFO(result.error_message);
			CHECK((result.status == AlgorithmStatus::Success || result.status == AlgorithmStatus::ToleranceUnachievable));
			CHECK_THAT(result.value, WithinAbs(Real(2), TOL(1e-6, 1e-2)));
			CHECK(std::abs(result.value - 2) <= 2 * result.error_estimate);
		}
	}

	TEST_CASE("Adaptive refinement - Reversed bounds change the sign", "[adaptive][integration][refinement]") {
		auto f = [](Real x, Real y) { return x * y; };
		CheckConverged(IntegrateAdaptive2DDetailed(f, 1, 0, 0, 1, Tolerance), Real(-0.25));
		CheckConverged(IntegrateAdaptive2DDetailed(f, 0, 1, 1, 0, Tolerance), Real(-0.25));
		CheckConverged(IntegrateAdaptive2DDetailed(f, 1, 0, 1, 0, Tolerance), Real(0.25));
		auto g = [](Real x, Real y, Real z) { return x * y * z; };
		CheckConverged(IntegrateAdaptive3DDetailed(g, 1, 0, 0, 1, 0, 1, Tolerance), Real(-0.125));
		CheckConverged(IntegrateAdaptive3DDetailed(g, 1, 0, 1, 0, 1, 0, Tolerance), Real(-0.125));
	}

	TEST_CASE("Adaptive refinement - Only the difficult axis is divided", "[adaptive][integration][refinement]") {
		auto singular = IntegrateAdaptive2DDetailed([](Real x, Real y) { return std::cos(y) / std::sqrt(x); }, 0, 1, 0, 1, Tolerance);
		CheckConverged(singular, 2 * std::sin(Real(1)));
		CHECK(singular.function_evaluations < 100000);
		CheckConverged(IntegrateAdaptive2DDetailed([](Real x, Real) { return x < Real(0.3) ? Real(1) : Real(0); }, 0, 1, 0, 1, Tolerance), Real(0.3));
		CheckConverged(IntegrateAdaptive2DDetailed([](Real x, Real y) { return 1 / std::sqrt(x * x + y * y); }, 0, 1, 0, 1, Tolerance),
			2 * std::log(1 + std::sqrt(Real(2))));
		CheckConverged(IntegrateAdaptive3DDetailed([](Real x, Real y, Real z) { return x * y / std::sqrt(z); }, 0, 1, 0, 1, 0, 1, Tolerance), Real(0.5));
	}

} // namespace MML::Tests::Core::AdaptiveRefinementRegressionTests
