/////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML) Tests                            ///
///  Accuracy of long transforms and of Kaiser windows with a large beta              ///
/////////////////////////////////////////////////////////////////////////////////////////
#include <catch2/catch_all.hpp>
#include "../../TestPrecision.h"

#include <random>

#ifdef MML_USE_SINGLE_HEADER
#include <MML.h>
#else
#include <mml/algorithms/Fourier/Fourier.h>
#include <mml/algorithms/Fourier/FourierWindowing.h>
#endif

using namespace MML;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

namespace MML::Tests::Algorithms::FourierAccuracyRegressionTests {

	TEST_CASE("Fourier accuracy - A long transform of one frequency", "[fourier][accuracy]") {
		// A power of 2 and a prime, which use different algorithms
		for (int n : {1 << 17, 100003}) {
			CAPTURE(n);
			const int frequency = 12345;
			Vector<Complex> x(n);
			for (int i = 0; i < n; ++i) {
				const double angle = 2 * 3.14159265358979323846 * static_cast<double>(static_cast<long long>(i) * frequency % n) / n;
				x[i] = Complex(static_cast<Real>(std::cos(angle)), static_cast<Real>(std::sin(angle)));
			}
			const Vector<Complex> y = Fourier::FFT::Forward(x);
			Real error = 0;
			for (int i = 0; i < n; ++i)
				error = std::max(error, std::abs(y[i] / Real(n) - Complex(i == frequency ? Real(1) : Real(0), Real(0))));
			CHECK(error < TOL(3e-15, 2e-6));
		}
	}

	TEST_CASE("Fourier accuracy - Kaiser window with a large beta", "[fourier][windowing][accuracy]") {
		const auto window100 = Fourier::Windows::Kaiser(5, 100);
		CHECK_THAT(window100[1], WithinRel(Real(1.6325887570331622753e-6), TOL(1e-12, 1e-4)));
		CHECK_THAT(window100[2], WithinRel(Real(1), TOL(1e-14, 1e-6)));
		const auto window700 = Fourier::Windows::Kaiser(9, 700);
		CHECK_THAT(window700[3], WithinRel(Real(2.2570914409571591821e-10), TOL(1e-11, 1e-3)));
		const auto window100000 = Fourier::Windows::Kaiser(5, 100000);
		for (int i = 0; i < 5; ++i)
			CHECK(window100000[i] == Real(i == 2 ? 1 : 0));
	}

} // namespace MML::Tests::Algorithms::FourierAccuracyRegressionTests
