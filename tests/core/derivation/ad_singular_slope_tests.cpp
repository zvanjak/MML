// Slopes that are infinite, cancel or overflow in automatic differentiation
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "../../TestPrecision.h"

#ifndef MML_SINGLE_HEADER_INCLUDE
#include <mml/core/Derivation/ADJacobians.h>
#endif

#include <cmath>
#include <limits>
#include <vector>

using namespace MML;
using namespace MML::AD;
using Catch::Matchers::WithinRel;

TEST_CASE("An infinite slope does not spoil derivatives by other variables", "[ad-singular-slope]") {
	const auto check = [](const auto& f, Real x, bool positive) {
		const std::vector<Real> point{x, 5};
		for (const auto& gradient : {CalcGradientForwardAD(f, point), CalcGradientReverseAD(f, point)}) {
			CHECK(std::isinf(gradient[0]));
			CHECK((gradient[0] > 0) == positive);
			CHECK(gradient[1] == 1);
		}
	};
	check([](const auto& p) { using std::sqrt; return sqrt(p[0]) + p[1]; }, 0, true);
	check([](const auto& p) { using std::asin; return asin(p[0]) + p[1]; }, 1, true);
	check([](const auto& p) { using std::acos; return acos(p[0]) + p[1]; }, -1, false);

	const auto h = CalcHessianForwardAD([](const auto& p) { using std::sqrt; return sqrt(p[0]) + p[1] * p[1]; },
		std::vector<Real>{0, 5});
	CHECK(h(1, 1) == 2);
	CHECK(std::isnan(sqrt(Dual<Real>(-1, 0)).deriv));
}

TEST_CASE("The slope of tanh keeps its digits far from zero", "[ad-singular-slope]") {
	for (Real x : {Real(-20), Real(-5), Real(0.3), Real(15), Real(20)}) {
		const Real expected = 1 / std::cosh(x) / std::cosh(x);
		CHECK_THAT(tanh(Dual<Real>(x, 1)).deriv, WithinRel(expected, TOL(1e-13, 1e-5)));
		Tape tape;
		ADVar v(&tape, x);
		tanh(v).backward();
		CHECK_THAT(v.adjoint(), WithinRel(expected, TOL(1e-13, 1e-5)));
	}
	const auto h = CalcHessianForwardAD([](const auto& p) { using std::tanh; return tanh(p[0]); }, std::vector<Real>{20});
	CHECK_THAT(h(0, 0), WithinRel(-2 / std::cosh(Real(20)) / std::cosh(Real(20)), TOL(1e-13, 1e-5)));
	const auto far = CalcHessianForwardAD([](const auto& p) { using std::tanh; return tanh(p[0]); }, std::vector<Real>{-20000});
	CHECK(far(0, 0) == 0);
}

TEST_CASE("The slope of atan2 does not overflow or underflow", "[ad-singular-slope]") {
	const int half = std::numeric_limits<Real>::max_exponent * 3 / 4;
	for (int exponent : {-half, 0, half}) {
		const Real s = std::ldexp(Real(1), exponent);
		CHECK_THAT(atan2(Dual<Real>(3 * s, 1), Dual<Real>(4 * s, 0)).deriv, WithinRel(Real(0.16) / s, TOL(1e-14, 1e-6)));
		CHECK_THAT(atan2(Dual<Real>(3 * s, 0), Dual<Real>(4 * s, 1)).deriv, WithinRel(Real(-0.12) / s, TOL(1e-14, 1e-6)));
	}
}
