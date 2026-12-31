// Regressions for the bugs of metric tensors and field analyzers found while porting them to MML.NET (wewi.41).
#include "../TestPrecision.h"
#ifndef MML_SINGLE_HEADER_INCLUDE
#include <mml/algorithms/Analyzers/FieldAnalyzers.h>
#include <mml/core/Fields/FieldOperations.h>
#include <mml/core/MetricTensor.h>
#endif
#include <catch2/catch_all.hpp>
#include <cmath>

using namespace MML;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

namespace {
	/// Schwarzschild metric for the coordinates (t, r, theta, phi) with the time in seconds
	class SchwarzschildSI : public LorentzianMetric<4> {
		Real _radius, _lightSpeed;
	public:
		SchwarzschildSI(Real radius, Real lightSpeed) : _radius(radius), _lightSpeed(lightSpeed) {}
		Real component(int i, int j, const VectorN<Real, 4>& pos) const override {
			if (i != j) return 0;
			const Real f = 1 - _radius / pos[1];
			switch (i) {
			case 0: return -f * _lightSpeed * _lightSpeed;
			case 1: return 1 / f;
			case 2: return pos[1] * pos[1];
			default: return POW2(pos[1] * std::sin(pos[2]));
			}
		}
	};

	/// Plane in sheared polar coordinates u = r, v = phi + r^2: flat, but neither diagonal nor constant
	class ShearedPolar : public MetricTensorField<2> {
	public:
		Real component(int i, int j, const VectorN<Real, 2>& pos) const override {
			const Real r = pos[0];
			if (i == 0 && j == 0) return 1 + 4 * r * r * r * r;
			return i == 1 && j == 1 ? r * r : -2 * r * r * r;
		}
	};

	/// Upper half plane with the constant curvature R = -2
	class HyperbolicPlane : public MetricTensorField<2> {
	public:
		Real component(int i, int j, const VectorN<Real, 2>& pos) const override {
			return i == j ? 1 / (pos[1] * pos[1]) : Real(0);
		}
	};
}

TEST_CASE("Curvature of a weak gravitational field is right in SI units", "[MetricTensor][Riemann][wewi.41]") {
	TEST_PRECISION_INFO();
	// With float, 1 - radius/r is not distinguishable from 1 at the surface of the Earth
	if (std::numeric_limits<Real>::digits < 53) return;
	const Real radius = Real(8.87e-3), lightSpeed = Real(299792458), r = Real(6.4e6);
	const SchwarzschildSI earth(radius, lightSpeed);
	const VectorN<Real, 4> pos{0, r, Real(1.1), Real(0.25)};
	const Real tidal = -radius * lightSpeed * lightSpeed * (1 - radius / r) / (r * r * r);
	REQUIRE_THAT(earth.GetRiemannCurvatureTensor(1, 0, 1, 0, pos), WithinRel(tidal, Real(1e-3)));
	REQUIRE_THAT(earth.GetRicciScalar(pos) * r * r, WithinAbs(0, 1e-10));
}

TEST_CASE("Curvature follows known answers for full and strongly varying metrics", "[MetricTensor][Riemann][wewi.41]") {
	TEST_PRECISION_INFO();
	const ShearedPolar plane;
	for (Real r : {Real(0.5), Real(1.3)}) {
		CAPTURE(r);
		REQUIRE_THAT(plane.GetRicciScalar({r, Real(0.4)}), WithinAbs(0, TOL(1e-9, 1e-2)));
	}
	const HyperbolicPlane hyperbolic;
	for (Real y : {Real(1e-3), Real(1), Real(1e3)}) {
		CAPTURE(y);
		REQUIRE_THAT(hyperbolic.GetRicciScalar({Real(0.3), y}), WithinRel(Real(-2), TOL(1e-7, 1e-2)));
	}
}

TEST_CASE("The class of an interval does not depend on the unit of length", "[MetricTensor][Minkowski][wewi.41]") {
	using Interval = LorentzianMetric<4>::IntervalType;
	const MetricTensorMinkowski metric;
	const VectorN<Real, 4> origin{0, 0, 0, 0};
	const Real root3 = std::sqrt(Real(3));
	for (Real unit : {Real(1e-30), Real(1e-9), Real(1), Real(3e8), Real(1e30)}) {
		CAPTURE(unit);
		REQUIRE(metric.ClassifyInterval({unit, 0, 0, 0}, origin) == Interval::Timelike);
		REQUIRE(metric.ClassifyInterval({0, unit, 0, 0}, origin) == Interval::Spacelike);
		REQUIRE(metric.ClassifyInterval({root3 * unit, unit, unit, unit}, origin) == Interval::Null);
	}
	REQUIRE(metric.IsNull(origin, origin));
}

TEST_CASE("Determinant divergence works for every radius", "[field_operations][divergence][wewi.41]") {
	TEST_PRECISION_INFO();
	const MetricTensorSpherical metric;
	VectorFunction<3> radial([](const VectorN<Real, 3>& p) { return VectorN<Real, 3>{p[0], 0, 0}; });
	for (Real r : {Real(1e-9), Real(1e-4), Real(1), Real(1e8), Real(1e12)}) {
		CAPTURE(r);
		REQUIRE_THAT(VectorFieldOperations::DivergenceViaDet(radial, {r, 1, Real(0.5)}, metric), WithinRel(Real(3), TOL(1e-9, 1e-3)));
	}
	REQUIRE_THROWS_AS(VectorFieldOperations::DivergenceViaDet(radial, {0, 1, Real(0.5)}, metric), DomainError);
}

TEST_CASE("Inverse spherical metric is defined close to the origin", "[MetricTensor][Spherical][wewi.41]") {
	const MetricTensorSphericalContravar metric;
	const Real r = TOL(1e-9, 1e-4);
	REQUIRE_THAT(metric.component(1, 1, {r, 1, 1}) * r * r, WithinRel(Real(1), TOL(1e-12, 1e-5)));
	REQUIRE_THAT(metric.component(2, 2, {r, 1, 1}) * POW2(r * std::sin(Real(1))), WithinRel(Real(1), TOL(1e-12, 1e-5)));
	REQUIRE_THROWS_AS(metric.component(2, 2, {Real(1e10), 0, 1}), DomainError);
}

TEST_CASE("Circulation follows the circle and not a polygon", "[field_analyzer][vector][circulation][wewi.41]") {
	TEST_PRECISION_INFO();
	VectorFunction<3> rotation([](const VectorN<Real, 3>& p) { return VectorN<Real, 3>{-p[1], p[0], 0}; });
	const VectorFieldAnalyzer analyzer(rotation);
	for (int points : {4, 100})
		REQUIRE_THAT(analyzer.CirculationAroundCircle(Vec3Cart(1, 2, 3), Vec3Cart(0, 0, 1), 2, points),
			WithinRel(8 * Constants::PI, TOL(1e-12, 1e-4)));
	REQUIRE_THAT(analyzer.CirculationAroundCircle(Vec3Cart(1, 2, 3), Vec3Cart(0, 0, -1), 2),
		WithinRel(-8 * Constants::PI, TOL(1e-12, 1e-4)));
}
