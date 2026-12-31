/**
 * Regression tests for vector calculus results that used to be wrong: the directions of two predefined fields,
 * derivatives close to a singularity or in large units, path lengths and the flux through a parametric surface.
 */
#include <catch2/catch_all.hpp>
#include "../../TestPrecision.h"
#ifndef MML_SINGLE_HEADER_INCLUDE
#include <mml/base/Function.h>
#include <mml/core/Fields/FieldOperations.h>
#include <mml/core/Fields/Fields.h>
#include <mml/core/Integration/PathIntegration.h>
#include <mml/core/Integration/SurfaceIntegration.h>
#include <mml/core/MetricTensor.h>
#endif
#include <cmath>
#include <limits>

using namespace MML;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

namespace VectorCalculusAccuracy {
	using Vec = VectorN<Real, 3>;

	/// A curve that fails the test when it is evaluated outside [lower, upper].
	template<class Function>
	struct BoundedCurve : IParametricCurve<3> {
		Function function;
		Real lower, upper;
		mutable int calls = 0;
		BoundedCurve(Function f, Real a, Real b) : function(f), lower(a), upper(b) {}
		Real getMinT() const override { return lower; }
		Real getMaxT() const override { return upper; }
		Vec operator()(Real t) const override {
			++calls;
			if (t < lower || t > upper) throw DomainError("curve evaluated outside its range");
			return function(t);
		}
	};

	struct UnitSphere : IParametricSurfaceRect<3> {
		Vec operator()(Real theta, Real phi) const override {
			return {std::sin(theta) * std::cos(phi), std::sin(theta) * std::sin(phi), std::cos(theta)};
		}
		Vec operator()(const VectorN<Real, 2>& x) const override { return (*this)(x[0], x[1]); }
		Real getMinU() const override { return 0; }
		Real getMaxU() const override { return Constants::PI; }
		Real getMinW() const override { return 0; }
		Real getMaxW() const override { return 2 * Constants::PI; }
	};
}
using namespace VectorCalculusAccuracy;

TEST_CASE("Inverse radial force is minus the gradient of its potential", "[fields][vector-calculus]") {
	const Vec pos{1, -2, 2};
	for (Real constant : {Real(-1), Real(3)}) {
		const Fields::InverseRadialFieldCart potential(constant);
		const Fields::InverseRadialForceFieldCart force(constant);
		const Vec expected = Real(-1) * ScalarFieldOperations::GradientCart<3>(potential, pos);
		const Vec value = force(pos), function = Fields::InverseRadialPotentialForceFieldCart(constant, pos);
		for (int i = 0; i < 3; ++i) {
			CHECK_THAT(value[i], WithinAbs(expected[i], TOL(1e-10, 1e-4)));
			CHECK_THAT(function[i], WithinAbs(value[i], TOL(1e-15, 1e-6)));
		}
		const Vec spherical = Fields::InverseRadialForceFieldSpher(constant)({3, 1, 1});
		CHECK_THAT(spherical[0], WithinRel(constant / 9, TOL(1e-14, 1e-6)));
		CHECK_THAT(Fields::InverseRadialPotentialForceFieldSph(constant, Vec{3, 1, 1})[0], WithinRel(constant / 9, TOL(1e-14, 1e-6)));
	}
	// Gravity attracts by default
	CHECK(Fields::InverseRadialForceFieldCart()({2, 0, 0})[0] < 0);
	CHECK(Fields::InverseRadialForceFieldSpher()({2, 1, 0})[0] < 0);
}

TEST_CASE("Current sheet follows the right-hand rule", "[fields][vector-calculus]") {
	// Wires along x next to each other must add up to the sheet: B = K/2 (current x normal), here with K/2 = 1
	const Fields::InfinitePlaneCurrentField sheet;
	for (Real z : {Real(1), Real(-1)}) {
		Vec sum{0, 0, 0};
		for (int i = -200; i <= 200; ++i) {
			const Line3D wire(Pnt3Cart(0, Real(i) / 2, 0), Vec3Cart(1, 0, 0));
			sum += Fields::InfiniteLineCurrentFieldGeneral(wire, Real(0.5) / Constants::PI)({0, 0, z});
		}
		const Vec field = sheet({0, 0, z});
		CHECK_THAT(field[1], WithinAbs(-z, TOL(1e-15, 1e-6)));
		CHECK_THAT(sum[1], WithinAbs(field[1], Real(0.02)));
		CHECK_THAT(sum[2], WithinAbs(Real(0), Real(1e-3)));
	}
	const Vec direction{1, 0, 0};
	CHECK(Fields::InfinitePlaneCurrentField(2, direction)({0, 0, 1})[0] == 2);
}

TEST_CASE("Laplacian of harmonic fields vanishes close to their singularity", "[fields][laplacian][vector-calculus]") {
	ScalarFunction<2> logarithm([](const VectorN<Real, 2>& p) { return std::log(p.NormL2()); });
	ScalarFunction<3> inverse([](const Vec& p) { return 1 / p.NormL2(); });
	ScalarFunction<3> inverseRadius([](const Vec& p) { return 1 / p[0]; });
	ScalarFunction<3> logRadius([](const Vec& p) { return std::log(p[0]); });
	for (Real r : {Real(1), Real(0.01), Real(1e-4)}) {
		CAPTURE(r);
		// The terms of the Laplacian are of the size of f / r^2
		const Real tol = TOL3(1e-6, 2e-2, 1e-6);
		CHECK_THAT(ScalarFieldOperations::LaplacianCart<2>(logarithm, {r * Real(0.6), r * Real(0.8)}) * r * r, WithinAbs(Real(0), tol));
		CHECK_THAT(ScalarFieldOperations::LaplacianCart<3>(inverse, {r * Real(0.6), 0, r * Real(0.8)}) * POW3(r), WithinAbs(Real(0), tol));
		CHECK_THAT(ScalarFieldOperations::LaplacianSpher(inverseRadius, Vec3Sph(r, 1, 1)) * POW3(r), WithinAbs(Real(0), tol));
		CHECK_THAT(ScalarFieldOperations::LaplacianCyl(logRadius, Vec3Cyl(r, 1, 1)) * r * r, WithinAbs(Real(0), tol));
	}
}

TEST_CASE("Field operations work in SI units far from the origin", "[fields][laplacian][vector-calculus]") {
	constexpr Real gm = Real(3.986e14), r = Real(7e6);
	ScalarFunction<3> potential([](const Vec& p) { return -Real(3.986e14) / p.NormL2(); });
	const Vec pos{r * Real(0.6), r * Real(0.8), 0};
	const Real scale = gm / r / r / r;		// size of the second derivatives
	CHECK_THAT(ScalarFieldOperations::LaplacianCart<3>(potential, pos) / scale, WithinAbs(Real(0), TOL3(1e-6, 2e-2, 1e-6)));
	const Vec gradient = ScalarFieldOperations::GradientCart<3>(potential, pos);
	CHECK_THAT(gradient[0], WithinRel(gm / r / r * Real(0.6), TOL(1e-9, 1e-4)));
	CHECK_THAT(gradient[1], WithinRel(gm / r / r * Real(0.8), TOL(1e-9, 1e-4)));

	const Fields::InverseRadialForceFieldCart force(-gm);
	CHECK_THAT(VectorFieldOperations::DivCart<3>(force, pos) / scale, WithinAbs(Real(0), TOL(1e-8, 1e-3)));
	const Vec curl = VectorFieldOperations::CurlCart(force, pos);
	for (int i = 0; i < 3; ++i) CHECK_THAT(curl[i] / scale, WithinAbs(Real(0), TOL(1e-8, 1e-3)));
}

TEST_CASE("Spherical operations work at a very small radius", "[fields][laplacian][vector-calculus]") {
	// f = r^2 has the Laplacian 6 everywhere, f = r cos(theta) = z has 0
	ScalarFunction<3> square([](const Vec& p) { return p[0] * p[0]; });
	ScalarFunction<3> height([](const Vec& p) { return p[0] * std::cos(p[1]); });
	ScalarFunction<3> xy([](const Vec& p) { return POW2(p[0] * std::sin(p[1])) * std::sin(2 * p[2]) / 2; });
	for (Real r : {Real(1e-6), Real(1e-7), Real(1e-9)}) {
		if (r <= Singularity::DEFAULT_SINGULARITY_TOL) continue;
		CAPTURE(r);
		const Vec3Sph pos(r, Real(1), Real(0.5));
		CHECK_THAT(ScalarFieldOperations::LaplacianSpher(square, pos), WithinRel(Real(6), TOL(1e-7, 1e-2)));
		CHECK_THAT(ScalarFieldOperations::LaplacianSpher(height, pos) * r, WithinAbs(Real(0), TOL(1e-8, 1e-2)));
		CHECK_THAT(ScalarFieldOperations::LaplacianSpher(xy, pos), WithinAbs(Real(0), TOL(1e-7, 2e-2)));
		CHECK_THAT(ScalarFieldOperations::GradientSpher(height, pos)[1], WithinRel(-std::sin(Real(1)), TOL(1e-9, 1e-3)));
	}
	// The singularity itself still follows the policy
	CHECK_THROWS_AS(ScalarFieldOperations::LaplacianSpher(square, Vec3Sph(0, 1, 1)), DomainError);
	CHECK_THROWS_AS(ScalarFieldOperations::LaplacianSpher(square, Vec3Sph(1, 0, 1)), DomainError);
}

TEST_CASE("Detailed Laplacian estimates its error honestly", "[fields][laplacian][vector-calculus]") {
	ScalarFunction<2> logarithm([](const VectorN<Real, 2>& p) { return std::log(p.NormL2()); });
	const auto result = ScalarFieldOperations::LaplacianCartDetailed<2>(logarithm, {Real(0.01), 0});
	REQUIRE(result.IsSuccess());
	CHECK(std::abs(result.value) <= result.error);
	CHECK(result.error < TOL(1, 1000));

	// The domain of ln x ends within the first step; a point outside it has no derivative
	ScalarFunction<1> lnX([](const VectorN<Real, 1>& p) { return std::log(p[0]); });
	CHECK_THAT(ScalarFieldOperations::GradientCart<1>(lnX, {Real(0.05)})[0], WithinRel(Real(20), TOL(1e-9, 1e-3)));
	CHECK(std::isnan(ScalarFieldOperations::GradientCart<1>(lnX, {Real(-1)})[0]));
	FieldOperationConfig config;
	config.exception_policy = EvaluationExceptionPolicy::ConvertToStatus;
	CHECK(ScalarFieldOperations::GradientCartDetailed<1>(lnX, {Real(-1)}, config).status == AlgorithmStatus::NumericalInstability);
}

TEST_CASE("Divergence in general coordinates works close to the origin", "[fields][vector-calculus]") {
	const MetricTensorSpherical metric;
	VectorFunction<3> inverseSquare([](const Vec& p) { return Vec{1 / (p[0] * p[0]), 0, 0}; });
	const Real r = Real(0.01);
	const Real scale = 1 / POW3(r);
	CHECK_THAT(VectorFieldOperations::DivergenceViaDet<3>(inverseSquare, {r, 1, 1}, metric) / scale, WithinAbs(Real(0), TOL(1e-8, 1e-2)));
	CHECK_THAT(VectorFieldOperations::Divergence<3>(inverseSquare, {r, 1, 1}, metric) / scale, WithinAbs(Real(0), TOL(1e-6, 1e-2)));
}

TEST_CASE("Path length does not depend on the speed along the curve", "[path-integration][vector-calculus]") {
	const Real tol = TOL(1e-8, 1e-4);
	for (Real frequency : {Real(1), Real(100), Real(1e-3)}) {
		CAPTURE(frequency);
		const Real end = 2 * Constants::PI / frequency;
		const BoundedCurve circle([frequency](Real t) { return Vec{std::cos(frequency * t), std::sin(frequency * t), 0}; }, 0,
			end * (1 + 4 * Constants::Eps));
		const auto result = PathIntegration::ParametricCurveLengthDetailed<3>(circle, 0, end);
		REQUIRE(result.IsUsable());
		CHECK_THAT(result.value, WithinRel(2 * Constants::PI, tol));
		CHECK(std::abs(result.value - 2 * Constants::PI) <= result.error_estimate);
		CHECK_THAT(PathIntegration::ParametricCurveLength<3>(circle, 0, end, TRAP), WithinRel(2 * Constants::PI, TOL(1e-8, 1e-3)));
		CHECK_THAT(PathIntegration::ParametricCurveLength<3>(circle, end, 0, SIMPSON), WithinRel(2 * Constants::PI, TOL(1e-8, 1e-3)));
	}
	// One hundred turns in one call
	const BoundedCurve turns([](Real t) { return Vec{std::cos(100 * t), std::sin(100 * t), 0}; }, 0, 7);
	CHECK_THAT(PathIntegration::ParametricCurveLength<3>(turns, 0, 2 * Constants::PI), WithinRel(200 * Constants::PI, TOL(1e-7, 1e-4)));
}

TEST_CASE("Half circle as a graph has a length although its slope is infinite at the ends", "[path-integration][vector-calculus]") {
	const BoundedCurve half([](Real t) { return Vec{t, std::sqrt((1 - t) * (1 + t)), 0}; }, -1, 1);
	const Real eps = TOL(1e-5, 1e-2);
	CHECK_THAT(PathIntegration::ParametricCurveLength<3>(half, -1, 1, eps), WithinRel(Constants::PI, eps));
	RealFunction one([](Real) { return Real(1); });
	CHECK_THAT(PathIntegration::ParametricCurveMass<3>(half, one, -1, 1, eps), WithinRel(Constants::PI, eps));
	ScalarFunction<3> height([](const Vec& p) { return p[1]; });
	CHECK_THAT(PathIntegration::LineIntegral(height, half, -1, 1, eps), WithinRel(Real(2), eps));
	VectorFunction<3> rotation([](const Vec& p) { return Vec{-p[1], p[0], 0}; });
	CHECK_THAT(PathIntegration::LineIntegral(rotation, half, -1, 1, eps), WithinRel(-Constants::PI, eps));
	CHECK_THAT(PathIntegration::LineIntegral(rotation, half, 1, -1, eps), WithinRel(Constants::PI, eps));
}

TEST_CASE("Line integrals that vanish converge", "[path-integration][vector-calculus]") {
	const BoundedCurve circle([](Real t) { return Vec{std::cos(t), std::sin(t), 1}; }, 0, 7);
	VectorFunction<3> gradient([](const Vec& p) { return Vec{p[1], p[0], 2 * p[2]}; });
	VectorFunction<3> radial([](const Vec& p) { return Vec{p[0], p[1], 0}; });
	VectorFunction<3> zero([](const Vec&) { return Vec{0, 0, 0}; });
	for (const auto* field : {&gradient, &radial, &zero}) {
		const auto result = PathIntegration::LineIntegralDetailed(*field, circle, 0, 2 * Constants::PI);
		CHECK(result.IsUsable());
		CHECK_THAT(result.value, WithinAbs(Real(0), TOL(1e-10, 1e-4)));
	}
	const BoundedCurve point([](Real) { return Vec{1, 2, 3}; }, 0, 1);
	CHECK(PathIntegration::ParametricCurveLength<3>(point, 0, 1) == 0);
	CHECK(PathIntegration::ParametricCurveLength<3>(circle, 1, 1) == 0);
}

TEST_CASE("Path with a corner keeps its length", "[path-integration][vector-calculus]") {
	for (Real corner : {Real(0.3), Real(0.5), Real(0.9999)}) {
		CAPTURE(corner);
		const BoundedCurve path([corner](Real t) { return t < corner ? Vec{t, 0, 0} : Vec{corner, t - corner, 0}; }, 0, 1);
		CHECK_THAT(PathIntegration::ParametricCurveLength<3>(path, 0, 1), WithinRel(Real(1), TOL(1e-5, 1e-3)));
	}
}

TEST_CASE("Flux through a sphere is accurate by default", "[surface-integration][vector-calculus]") {
	const UnitSphere sphere;
	VectorFunction<3> position([](const Vec& p) { return p; });
	const Real pi = Constants::PI;
	const auto result = SurfaceIntegration::SurfaceIntegralDetailed(position, sphere, 0, pi, 0, 2 * pi);
	REQUIRE(result.IsUsable());
	CHECK(result.error_estimated);
	CHECK_THAT(result.value, WithinRel(4 * pi, TOL(1e-9, 1e-4)));
	CHECK(std::abs(result.value - 4 * pi) <= result.error_estimate);

	// Flux of a source is 4 pi times its strength
	const Fields::SourceSinkField source(2, Vec{Real(0.3), 0, Real(0.2)});
	CHECK_THAT(SurfaceIntegration::SurfaceIntegral(source, sphere, 0, pi, 0, 2 * pi), WithinRel(8 * pi, TOL(1e-6, 1e-3)));
	CHECK_THAT(SurfaceIntegration::SurfaceIntegral(source, sphere, 0, pi, 0, 2 * pi, 1e-3), WithinRel(8 * pi, Real(1e-3)));

	// A field without divergence has no flux through a closed surface
	VectorFunction<3> constant([](const Vec&) { return Vec{1, 2, 3}; });
	CHECK_THAT(SurfaceIntegration::SurfaceIntegral(constant, sphere, 0, pi, 0, 2 * pi), WithinAbs(Real(0), TOL(1e-10, 1e-3)));

	// A grid still selects the midpoint rule, which has no error estimate
	const auto grid = SurfaceIntegration::SurfaceIntegralDetailed(position, sphere, 0, pi, 0, 2 * pi, 40, 40);
	CHECK_FALSE(grid.error_estimated);
	CHECK(grid.function_evaluations == 1600);
	CHECK_THAT(grid.value, WithinRel(4 * pi, Real(1e-3)));
}
