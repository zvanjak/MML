// Regressions for the bugs of the core layer found by the review for Release 2.1.
#include "../TestPrecision.h"
#ifndef MML_SINGLE_HEADER_INCLUDE
#include <mml/base/Function.h>
#include <mml/core/CoordTransf/CoordTransfSpherical.h>
#include <mml/core/Curves.h>
#include <mml/core/Derivation.h>
#include <mml/core/Derivation/ADAdapters.h>
#include <mml/core/Integration.h>
#include <mml/core/LinAlgEqSolvers.h>
#include <mml/core/MetricTensor.h>
#include <mml/core/Surfaces.h>
#endif
#include <catch2/catch_all.hpp>
#include <cmath>

using namespace MML;

namespace {
	Real RelativeError(Real actual, Real expected) { return std::abs(actual / expected - 1); }

	RealFunctionFromStdFunc Fn(std::function<Real(Real)> f) { return RealFunctionFromStdFunc(std::move(f)); }

	Real MinusOne(Real) { return -1; }
	Real PlusOne(Real) { return 1; }

	// Torus with radii 2 and 1/2. One turn takes the parameters from 0 to 2 pi unitU and 2 pi unitW.
	struct TorusInUnits : Surfaces::ISurfaceCartesian {
		Real unitU, unitW;
		TorusInUnits(Real u, Real w) : unitU(u), unitW(w) {}
		Real getMinU() const override { return 0; }
		Real getMaxU() const override { return 2 * Constants::PI * unitU; }
		Real getMinW() const override { return 0; }
		Real getMaxW() const override { return 2 * Constants::PI * unitW; }
		VectorN<Real, 3> operator()(Real u, Real w) const override {
			const Real distance = 2 + std::cos(w / unitW) / 2;
			return {distance * std::cos(u / unitU), distance * std::sin(u / unitU), std::sin(w / unitW) / 2};
		}
	};

	// Graph of u w + w^2 over [0, 1] x [0, 1], undefined outside
	struct BoundedPatch : Surfaces::ISurfaceCartesian {
		Real getMinU() const override { return 0; }
		Real getMaxU() const override { return 1; }
		Real getMinW() const override { return 0; }
		Real getMaxW() const override { return 1; }
		VectorN<Real, 3> operator()(Real u, Real w) const override {
			if (u < 0 || u > 1 || w < 0 || w > 1) throw DomainError("outside the patch");
			return {u, w, u * w + w * w};
		}
	};

	// Circular helix with radius 2 and pitch 2 pi, run through in time T
	struct TimedHelix : Curves::ICurveCartesian3D {
		Real T;
		explicit TimedHelix(Real t) : T(t) {}
		Real getMinT() const override { return 0; }
		Real getMaxT() const override { return T; }
		VectorN<Real, 3> operator()(Real t) const override {
			const Real a = 2 * Constants::PI * t / T;
			return VectorN<Real, 3>{2 * std::cos(a), 2 * std::sin(a), a};
		}
	};
}

TEST_CASE("Review21 - NDerAdaptive finds its own step", "[derivation][review21]") {
	const Real tolerance = TOL(1e-8, 2e-2);
	CHECK(RelativeError(Derivation::NDerAdaptive(Fn([](Real x) { return std::log(x); }), Real(0.05)), 20) < tolerance);
	CHECK(RelativeError(Derivation::NDerAdaptive(Fn([](Real x) { return 1 / x; }), Real(1e-3)), Real(-1e6)) < tolerance);
	CHECK(RelativeError(Derivation::NDerAdaptive(Fn([](Real x) { return std::sin(x / 1000); }), Real(1000)),
	                    std::cos(Real(1)) / 1000) < tolerance);
}

TEST_CASE("Review21 - Integrals that vanish by symmetry converge", "[integration][review21]") {
	const ScalarFunction<2> odd([](const VectorN<Real, 2>& v) -> Real { return std::sin(v[1] + Real(0.3) * v[0]); });
	for (auto method : {TRAP, SIMPSON, ROMBERG}) {
		const auto result = Integrate2DDetailed(odd, method, -1, 1, MinusOne, PlusOne);
		INFO("method " << int(method));
		CHECK(result.IsUsable());
		CHECK(std::abs(result.value) < TOL(1e-7, 1e-3));
	}
	const auto wave = Fn([](Real x) { return x * std::exp(-x * x); });
	const auto improper = IntegrateInfCore(wave);
	CHECK(improper.IsUsable());
	CHECK(std::abs(improper.value) < TOL(1e-7, 1e-3));
}

TEST_CASE("Review21 - Romberg error estimate covers the error at a square root", "[integration][review21]") {
	const auto result = IntegrateCore(Fn([](Real x) { return std::sqrt(x); }), 0, 1, ROMBERG, Defaults::RombergIntegrationEPS);
	CHECK(std::abs(result.value - Real(2) / 3) <= result.error_estimate + TOL(1e-12, 1e-5));
}

TEST_CASE("Review21 - Gauss rules with large parameters", "[integration][review21]") {
	const Real tolerance = TOL(1e-10, 1e-3);
	auto check = [&](const GaussQuadratureRule& rule, Real weight, Real mean) {
		Real sum = 0, first = 0;
		for (int i = 0; i < rule.n; ++i) {
			sum += rule.weights[i];
			first += rule.weights[i] * rule.nodes[i];
			if (i > 0)
				CHECK(rule.nodes[i] != rule.nodes[i - 1]);
		}
		CHECK(RelativeError(sum, weight) < tolerance);
		CHECK(std::abs(first / weight - mean) < tolerance * std::max(Real(1), std::abs(mean)));
	};
	const Real a = 5, b = Real(-0.9);
	const Real jacobi = std::pow(Real(2), a + b + 1) * std::tgamma(a + 1) * std::tgamma(b + 1) / std::tgamma(a + b + 2);
	check(GaussJacobiRule(3, a, b), jacobi, (b - a) / (a + b + 2));
	check(GaussLaguerreRule(20, 10), std::tgamma(Real(11)), 11);
	check(GaussHermiteRule(200), std::sqrt(Constants::PI), 0);
}

TEST_CASE("Review21 - Curvature and torsion do not depend on the parametrization", "[curves][review21]") {
	for (Real T : {Real(1e-3), Real(1), Real(1e4)}) {
		const TimedHelix helix(T);
		INFO("duration " << T);
		CHECK(RelativeError(helix.getCurvature(Real(0.3) * T), Real(0.4)) < TOL(1e-6, 5e-2));
		CHECK(RelativeError(helix.getTorsion(Real(0.3) * T), Real(0.2)) < TOL(1e-5, 2e-1));
	}
}

#if !defined(MML_USE_FLOAT)
TEST_CASE("Review21 - Flat space stays flat close to the origin of spherical coordinates", "[metric][review21]") {
	if (std::numeric_limits<Real>::digits < 53)
		SKIP("second numerical derivatives need double precision");
	const MetricTensorSpherical metric;
	for (Real r : {Real(1e-6), Real(1e-3), Real(1), Real(1e3)}) {
		INFO("r = " << r);
		CHECK(std::abs(metric.GetRicciScalar(VectorN<Real, 3>{r, Real(0.5), 1}) * r * r) < Real(1e-5));
	}
}
#endif

TEST_CASE("Review21 - Direct solvers accept systems in small units", "[linear-algebra][review21]") {
	const Real unit = TOL(1e-30, 1e-12);
	Matrix<Real> a(3, 3, {4, 1, 2, 1, 3, 0, 2, 0, 5});
	const Vector<Real> x{1, -2, 3};
	a *= unit;
	const Vector<Real> b = a * x;
	auto check = [&](const Vector<Real>& y) { CHECK((y - x).NormL2() < TOL(1e-12, 1e-4)); };
	check(LUSolver<Real>(a).Solve(b));
	check(QRSolver<Real>(a).Solve(b));
	check(CholeskySolver<Real>(a).Solve(b));
	Matrix<Real> copy = a;
	check(GaussJordanSolver<Real>::Solve(copy, b));
}

TEST_CASE("Review21 - Surface curvatures do not depend on the units of the parameters", "[surfaces][review21]") {
	const Real tolerance = TOL(1e-9, 2e-2);
	for (Real unitU : {Real(1e-6), Real(1e-3), Real(1), Real(1e3), Real(1e6)})
		for (Real unitW : {Real(1e-6), Real(1), Real(1e6)})
			for (Real u : {Real(0), Real(0.7), Real(5)})
				for (Real w : {Real(0), Real(0.4)}) {
					TorusInUnits torus(unitU, unitW);
					INFO("units " << unitU << ", " << unitW << " at " << u << ", " << w);
					const Real distance = 2 + std::cos(w) / 2;
					CHECK(RelativeError(torus.GaussianCurvature(u * unitU, w * unitW), 2 * std::cos(w) / distance) < tolerance);
					CHECK(RelativeError(torus.MeanCurvature(u * unitU, w * unitW), (2 + std::cos(w)) / distance) < tolerance);
					VectorN<Real, 3> tangentU, tangentW;
					torus.Tangents(u * unitU, w * unitW, tangentU, tangentW);
					CHECK(RelativeError(tangentU.NormL2() * unitU, distance) < tolerance);
					CHECK(RelativeError(tangentW.NormL2() * unitW, Real(0.5)) < tolerance);
				}
}

TEST_CASE("Review21 - Surfaces have tangents at the edge of their domain", "[surfaces][review21]") {
	const BoundedPatch patch;
	VectorN<Real, 3> tangentU, tangentW;
	patch.Tangents(0, 1, tangentU, tangentW);
	CHECK((tangentU - VectorN<Real, 3>{1, 0, 1}).NormL2() < TOL(1e-9, 1e-3));
	CHECK((tangentW - VectorN<Real, 3>{0, 1, 2}).NormL2() < TOL(1e-9, 1e-3));
}

TEST_CASE("Review21 - Small exact surfaces have a normal", "[surfaces][autodiff][review21]") {
	for (Real radius : {Real(1e-9), Real(1), Real(1e9)}) {
		auto sphere = AD::MakeADSurface([radius](const auto& u, const auto& w) {
			using std::cos;
			using std::sin;
			using S = std::decay_t<decltype(u * w)>;
			return std::array<S, 3>{radius * sin(u) * cos(w), radius * sin(u) * sin(w), radius * cos(u)};
		});
		INFO("radius " << radius);
		const Real u = Real(0.7), w = Real(0.4);
		const VectorN<Real, 3> outward{std::sin(u) * std::cos(w), std::sin(u) * std::sin(w), std::cos(u)};
		CHECK((sphere.Normal(u, w) - outward).NormL2() < TOL(1e-12, 1e-5));
		CHECK(RelativeError(sphere.MeanCurvature(u, w) * radius, 1) < TOL(1e-12, 1e-4));
	}
}
