/////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML) Tests                            ///
///  Distributions with large parameters, small probabilities and values at the ends  ///
/////////////////////////////////////////////////////////////////////////////////////////
#include <catch2/catch_all.hpp>
#include "../../TestPrecision.h"

#include <random>

#ifdef MML_USE_SINGLE_HEADER
#include <MML.h>
#else
#include <mml/algorithms/Statistics/DiscreteDistributions.h>
#include <mml/algorithms/Statistics/Distributions.h>
#endif

using namespace MML;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using namespace MML::Statistics;

namespace MML::Tests::Algorithms::DistributionAccuracyRegressionTests {

	const Real Infinity = std::numeric_limits<Real>::infinity();

	TEST_CASE("Distribution accuracy - Densities at the end of the range", "[distributions][accuracy]") {
		CHECK(ChiSquareDistribution(1).pdf(0) == Infinity);
		CHECK_THAT(ChiSquareDistribution(2).pdf(0), WithinRel(Real(0.5), TOL(1e-14, 1e-6)));
		CHECK(ChiSquareDistribution(3).pdf(0) == Real(0));
		CHECK(FDistribution(1, 5).pdf(0) == Infinity);
		CHECK_THAT(FDistribution(2, 5).pdf(0), WithinRel(Real(1), TOL(1e-14, 1e-6)));
		CHECK(FDistribution(3, 5).pdf(0) == Real(0));
	}

	TEST_CASE("Distribution accuracy - Densities do not overflow to NaN", "[distributions][accuracy]") {
		CHECK(LogisticDistribution().pdf(-800) < Real(1e-30));
		CHECK_THAT(LogisticDistribution().pdf(-20), WithinRel(LogisticDistribution().pdf(20), TOL(1e-13, 1e-5)));
		CHECK_THAT(ParetoDistribution(200, 1000).pdf(1000), WithinRel(Real(0.2), TOL(1e-12, 1e-4)));
		CHECK(WeibullDistribution(100, 1).pdf(1e5) == Real(0));
	}

	TEST_CASE("Distribution accuracy - Small probabilities keep their digits", "[distributions][accuracy]") {
		const Real p = Real(1e-17), rel = TOL(1e-14, 1e-5);
		CHECK_THAT(ExponentialDistribution(1).cdf(p), WithinRel(p, rel));
		CHECK_THAT(ExponentialDistribution(1).inverseCdf(p), WithinRel(p, rel));
		CHECK_THAT(WeibullDistribution(1).cdf(p), WithinRel(p, rel));
		CHECK_THAT(WeibullDistribution(1).inverseCdf(p), WithinRel(p, rel));
		CHECK_THAT(CauchyDistribution().cdf(Real(-1e17)), WithinRel(p / Constants::PI, rel));
		CHECK_THAT(CauchyDistribution().inverseCdf(p), WithinRel(-1 / (Constants::PI * p), rel));
		CHECK_THAT(ParetoDistribution(p).cdf(2), WithinRel(p * std::log(Real(2)), rel));
		CHECK_THAT(LogNormalDistribution(0, Real(1e-9)).variance(), WithinRel(Real(1e-18), rel));
	}

	TEST_CASE("Distribution accuracy - Large degrees of freedom", "[distributions][accuracy]") {
		const Real rel = TOL(1e-12, 2e-5);
		CHECK_THAT(TDistribution(100000000).pdf(Real(1.5)), WithinRel(Real(0.12951759552423184924), rel));
		CHECK_THAT(TDistribution(1000000).twoTailedPValue(3), WithinRel(2 * Real(0.0013499312707108985294), rel));
		CHECK_THAT(FDistribution(100000, 100000).pdf(Real(1.01)), WithinRel(Real(18.11636624889840465), TOL(1e-10, 2e-2)));
		// For 2 degrees of freedom in the numerator the tail has a closed form
		CHECK_THAT(FDistribution(2, 100000).rightTailPValue(Real(1.01)), WithinRel(Real(0.3642226949382506036), rel));
		CHECK_THAT(FDistribution(2, 100000).cdf(Real(1.01)), WithinRel(1 - Real(0.3642226949382506036), rel));
	}

	TEST_CASE("Distribution accuracy - Large counts", "[distributions][accuracy]") {
		const Real rel = TOL(1e-12, 2e-5);
		CHECK_THAT(PoissonDistribution(Real(1e9)).pmf(1000000000), WithinRel(Real(0.000012615662609049495024), rel));
		CHECK_THAT(BinomialDistribution(1000000000, Real(0.5)).pmf(500000000), WithinRel(Real(0.000025231325213893769178), rel));
		const HypergeometricDistribution cards(2000000, 1000000, 1000000);
		CHECK_THAT(cards.pmf(500000), WithinRel(Real(0.0011283787439534042523), rel));
		CHECK_THAT(cards.cdf(500000), WithinRel(Real(0.50056418937197670213), TOL(1e-12, 1e-3)));
	}

	TEST_CASE("Distribution accuracy - Beta samples with small parameters", "[distributions][accuracy]") {
		std::mt19937 generator(1);
		const BetaDistribution beta(Real(0.001), Real(0.001));
		int high = 0;
		const int count = 10000;
		for (int i = 0; i < count; ++i) {
			const Real sample = beta.sample(generator);
			REQUIRE((sample >= 0 && sample <= 1));
			if (sample > Real(0.5)) ++high;
		}
		CHECK(std::abs(high - count / 2) < 300);	// 6 standard deviations
	}

} // namespace MML::Tests::Algorithms::DistributionAccuracyRegressionTests
