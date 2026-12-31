// Regressions for the bugs of the base layer found by the review for Release 2.1.
// Most of them are the same mistake: a threshold that only suits values of size one.
#include "../TestPrecision.h"
#ifndef MML_SINGLE_HEADER_INCLUDE
#include <mml/base/BaseUtils.h>

#include <mml/base/Geometry/Geometry.h>
#include <mml/base/Geometry/Geometry2D.h>
#include <mml/base/Geometry/Geometry3D.h>
#include <mml/base/Geometry/Geometry3DBodies.h>
#include <mml/base/InterpolatedFunctions/InterpolatedFunctionSpline.h>
#include <mml/base/InterpolatedFunctions/InterpolatedRealFunctionAdvanced.h>
#include <mml/base/Intervals.h>
#include <mml/base/Matrix/Matrix.h>
#include <mml/base/Matrix/MatrixNM.h>
#include <mml/base/Polynom.h>
#include <mml/base/Quaternions.h>
#include <mml/base/SpecialFunctions.h>
#include <mml/base/StandardFunctions.h>
#endif
#include <catch2/catch_all.hpp>
#include <cmath>
#include <limits>
#include <sstream>

using namespace MML;

namespace {
	Real RelativeError(Real actual, Real expected) { return std::abs(actual / expected - 1); }
}

TEST_CASE("Review21 - ErfInv is accurate up to the ends of its interval", "[special-functions][review21]") {
	for (Real x : {Real(0.1), Real(0.9), Real(0.9999), 1 - 100 * std::numeric_limits<Real>::epsilon()}) {
		const Real y = SpecialFunctions::ErfInv(x);
		// Compare the complements: near one, erf itself carries no information about y
		CHECK(RelativeError(std::erfc(y), 1 - x) < TOL(1e-12, 1e-4));
		CHECK(SpecialFunctions::ErfInv(-x) == -y);
	}
}

TEST_CASE("Review21 - Digamma and Trigamma reach working precision", "[special-functions][review21]") {
	const Real euler = Real(0.577215664901532860606512090082402431L);
	const Real pi2 = Constants::PI * Constants::PI;
	CHECK(RelativeError(SpecialFunctions::Digamma(1), -euler) < TOL(1e-14, 1e-6));
	CHECK(RelativeError(SpecialFunctions::Digamma(5), Real(25) / 12 - euler) < TOL(1e-14, 1e-6));
	CHECK(RelativeError(SpecialFunctions::Trigamma(1), pi2 / 6) < TOL(1e-14, 1e-6));
	CHECK(RelativeError(SpecialFunctions::Trigamma(Real(0.5)), pi2 / 2) < TOL(1e-14, 1e-6));
}

TEST_CASE("Review21 - Exponential, Fresnel and Dawson integrals", "[special-functions][review21]") {
	using namespace SpecialFunctions;
	const Real inf = std::numeric_limits<Real>::infinity();
	CHECK(ExpIntegralEn(1, inf) == 0);
	CHECK(ExpIntegralEn(5, inf) == 0);
	CHECK(std::abs(FresnelC(inf) - Real(0.5)) < TOL(1e-15, 1e-7));
	CHECK(std::abs(FresnelS(Real(1e10)) - Real(0.5)) < TOL(1e-9, 1e-6));
	CHECK(RelativeError(Dawson(1), Real(0.538079506912768419136387420407556L)) < TOL(1e-12, 1e-5));
	CHECK(RelativeError(Dawson(3), Real(0.178271030610558287342581224571047L)) < TOL(1e-12, 1e-5));
}

TEST_CASE("Review21 - Airy functions satisfy the Wronskian on both sides of the method switch", "[special-functions][review21]") {
	for (Real x = -12; x < 9; x += Real(0.0625)) {
		Real ai, bi, aip, bip;
		SpecialFunctions::Airy(x, ai, bi, aip, bip);
		INFO("x = " << x);
		CHECK(std::abs((ai * bip - aip * bi) * Constants::PI - 1) < TOL(1e-9, 1e-3));
	}
}

TEST_CASE("Review21 - Reciprocal functions accept every argument but their poles", "[standard-functions][review21]") {
	const Real tiny = Real(1e-20);
	CHECK(RelativeError(Functions::Csc(tiny), 1 / tiny) < TOL(1e-14, 1e-6));
	CHECK(RelativeError(Functions::Ctg(-tiny), -1 / tiny) < TOL(1e-14, 1e-6));
	CHECK(RelativeError(Functions::Csch(tiny), 1 / tiny) < TOL(1e-14, 1e-6));
	CHECK(RelativeError(Functions::Ctgh(tiny), 1 / tiny) < TOL(1e-14, 1e-6));
	CHECK_THROWS_AS(Functions::Csc(Real(0)), DomainError);
	CHECK_THROWS_AS(Functions::Csc(Constants::PI), DomainError);
	CHECK_THROWS_AS(Functions::Ctg(Real(0)), DomainError);
	CHECK_THROWS_AS(Functions::Csch(Real(0)), DomainError);
}

TEST_CASE("Review21 - Polynomial division may write into its own operands", "[polynom][review21]") {
	const PolynomReal u({Real(1), Real(2)}), v({Real(1), Real(0), Real(1)});
	PolynomReal quotient, remainder = u;
	PolynomReal::poldiv(remainder, v, quotient, remainder);
	CHECK(quotient(Real(3)) == 0);
	CHECK(remainder(Real(3)) == 7);

	quotient = u;
	PolynomReal::poldiv(quotient, v, quotient, remainder);
	CHECK(quotient(Real(3)) == 0);
	CHECK(remainder(Real(3)) == 7);
}

TEST_CASE("Review21 - Printing leaves the format of the stream alone", "[polynom][review21]") {
	std::ostringstream os;
	os.precision(4);
	PolynomReal({Real(1), Real(2)}).Print(os, 12, 9);
	Matrix<Real>(2, 2, {1, 2, 3, 4}).Print(os, 12, 9);
	Vector<Real>{1, 2}.Print(os, 12, 9);
	CHECK(os.precision() == 4);
}

TEST_CASE("Review21 - Scaling by an element of the same object", "[matrix][vector][review21]") {
	Matrix<Real> m(2, 2, {2, 4, 6, 8});
	m /= m(0, 0);
	CHECK(m(1, 1) == 4);
	m *= m(0, 1);
	CHECK(m(1, 1) == 8);

	MatrixNM<Real, 2, 2> f{2, 4, 6, 8};
	f *= f(0, 0);
	CHECK(f(1, 1) == 16);

	VectorN<Real, 3> n{2, 4, 6};
	n /= n[0];
	CHECK(n[2] == 3);

	Vector<Real> v{2, 4, 2, 6};
	v /= v[0];
	CHECK(v[3] == 3);
	v.eraseValue(v[0]);
	REQUIRE(v.size() == 2);
	CHECK(v[0] == 2);
	CHECK(v[1] == 3);
}

TEST_CASE("Review21 - Matrix functions of matrices that are not small", "[matrixops][review21]") {
	for (Real t : {Real(1), Real(5), Real(20)}) {
		INFO("t = " << t);
		const auto rotation = Utils::Exp(Matrix<Real>(2, 2, {0, -t, t, 0}));
		CHECK(std::abs(rotation(0, 0) - std::cos(t)) < TOL(1e-12, 1e-4));
		CHECK(std::abs(rotation(1, 0) - std::sin(t)) < TOL(1e-12, 1e-4));
		const Matrix<Real> diagonal(2, 2, {t, 0, 0, -t / 2});
		CHECK(std::abs(Utils::Sin(diagonal)(0, 0) - std::sin(t)) < TOL(1e-12, 1e-4));
		CHECK(std::abs(Utils::Cos(diagonal)(1, 1) - std::cos(t / 2)) < TOL(1e-12, 1e-4));
		CHECK(RelativeError(Utils::Sinh(diagonal)(0, 0), std::sinh(t)) < TOL(1e-12, 1e-4));
		CHECK(RelativeError(Utils::Cosh(diagonal)(0, 0), std::cosh(t)) < TOL(1e-12, 1e-4));
	}
}

TEST_CASE("Review21 - Quaternion keeps the angle and axis of a tiny rotation", "[quaternion][review21]") {
	const Real angle = TOL(1e-9, 1e-5);
	const auto q = Quaternion::FromAxisAngle(Vec3Cart(1, 0, 0), angle);
	CHECK(RelativeError(q.getRotationAngle(), angle) < TOL(1e-12, 1e-4));
	CHECK(RelativeError(q.getRotationAxis()[0], 1) < TOL(1e-12, 1e-4));
}

TEST_CASE("Review21 - Interpolation does not depend on the unit of the data", "[interpolation][review21]") {
	const Vector<Real> x{0, 1, 2, 3, 4, 5, 6}, y{0, 1, 4, 5, Real(5.5), 9, 20};
	const Real mono = MonotoneCubicInterpRealFunc(x, y)(Real(2.3));
	const Real akima = AkimaInterpRealFunc(x, y)(Real(2.3));
	const Real scale = TOL(1e-170, 1e-25);
	Vector<Real> small = y;
	for (int i = 0; i < small.size(); ++i)
		small[i] *= scale;
	CHECK(RelativeError(MonotoneCubicInterpRealFunc(x, small)(Real(2.3)) / scale, mono) < TOL(1e-12, 1e-4));
	CHECK(RelativeError(AkimaInterpRealFunc(x, small)(Real(2.3)) / scale, akima) < TOL(1e-12, 1e-4));
}

TEST_CASE("Review21 - Shape predicates and formulas do not depend on the unit of length", "[geometry][review21]") {
	for (Real s : {Real(1e-6), Real(1), Real(1e6)}) {
		INFO("size " << s);
		const Triangle right(3 * s, 4 * s, 5 * s), equal(s, s, s);
		CHECK(right.IsRight());
		CHECK_FALSE(right.IsIsosceles());
		CHECK_FALSE(right.IsEquilateral());
		CHECK_FALSE(equal.IsRight());
		CHECK(equal.IsEquilateral());
		CHECK(RelativeError(right.AngleA() + right.AngleB() + right.AngleC(), Constants::PI) < TOL(1e-14, 1e-6));

		const Triangle2D shifted({100 * s, 0}, {103 * s, 0}, {100 * s, 4 * s});
		const auto center = shifted.Circumcenter();
		CHECK(std::abs(center.X() / s - Real(101.5)) < TOL(1e-9, 1e-3));
		CHECK(std::abs(center.Y() / s - 2) < TOL(1e-9, 1e-3));
		CHECK(shifted.Contains({101 * s, s}));
		CHECK_FALSE(shifted.Contains({103 * s, 4 * s}));

		// Three mutually perpendicular edges s, 2s, 3s at one vertex: half the diagonal of the box
		const Tetrahedron box(s, 2 * s, 3 * s, std::sqrt(Real(5)) * s, std::sqrt(Real(10)) * s, std::sqrt(Real(13)) * s);
		CHECK(RelativeError(box.Circumradius(), std::sqrt(Real(14)) / 2 * s) < TOL(1e-12, 1e-4));

		const Spheroid spheroid(s, 2 * s);
		CHECK_FALSE(spheroid.IsSphere());
		CHECK(RelativeError(spheroid.SurfaceArea() / s / s, Spheroid(1, 2).SurfaceArea()) < TOL(1e-12, 1e-4));
		CHECK_FALSE(BoundingSphere3D(Pnt3Cart(0, 0, 0), s / 1000).Contains(Pnt3Cart(s / 500, 0, 0)));
	}
	// Thin triangle: Heron's formula loses everything here
	const Real thin = TOL(1e-9, 1e-4);
	CHECK(RelativeError(Triangle(1, 1, thin).Area(), thin / 2) < TOL(1e-12, 1e-4));
}

TEST_CASE("Review21 - Complete elliptic integral of the first kind at and beyond the end of its range", "[functions][review21]") {
	CHECK(Functions::Comp_ellint_1(1) == Constants::PosInf);
	CHECK(Functions::Comp_ellint_1(-1) == Constants::PosInf);
	CHECK_THROWS_AS(Functions::Comp_ellint_1(Real(1.5)), DomainError);
	CHECK(std::isnan(Functions::Comp_ellint_1(std::numeric_limits<Real>::quiet_NaN())));
	CHECK(RelativeError(Functions::Comp_ellint_1(Real(0.5)), Real(1.6857503548125960429L)) < TOL(1e-14, 1e-6));
	// K(k) = ln(4/k') + O(k'^2 ln k') with k' = sqrt(1 - k^2)
	const Real k = 1 - TOL(1e-12, 1e-5);
	CHECK(RelativeError(Functions::Comp_ellint_1(k), std::log(4 / std::sqrt((1 - k) * (1 + k)))) < TOL(1e-10, 1e-4));
}
