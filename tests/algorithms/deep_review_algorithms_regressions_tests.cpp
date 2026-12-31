// Regressions for the bugs of the algorithms and systems layers found by the review for Release 2.1.
#include "../TestPrecision.h"
#ifndef MML_SINGLE_HEADER_INCLUDE
#include <mml/algorithms/Analyzers/FunctionsAnalyzer.h>
#include <mml/algorithms/CurveFitting.h>
#include <mml/algorithms/DAESolvers.h>
#include <mml/algorithms/EigenSystemSolvers.h>
#include <mml/algorithms/MatrixAlg.h>
#include <mml/algorithms/ODESolvers.h>
#include <mml/algorithms/Optimization/OptimizationMultidim.h>
#include <mml/algorithms/RootFinding.h>
#include <mml/algorithms/Statistics.h>
#include <mml/algorithms/Statistics/Histogram.h>
#include <mml/base/ODESystem.h>
#include <mml/systems/DynamicalSystem.h>
#include <mml/systems/LinearSystem.h>
#endif
#include <catch2/catch_all.hpp>
#include <algorithm>
#include <cmath>
#include <random>

using namespace MML;

namespace {
	Real RelativeError(Real actual, Real expected) { return std::abs(actual / expected - 1); }

	void Decay(Real, const Vector<Real>& x, Vector<Real>& d) { d[0] = -x[0]; }
	void Oscillator(Real, const Vector<Real>& x, Vector<Real>& d) {
		d[0] = x[1];
		d[1] = -x[0];
	}

	struct StiffDecay : IODESystemWithJacobian {
		int getDim() const override { return 1; }
		void derivs(Real, const Vector<Real>& x, Vector<Real>& d) const override { d[0] = -x[0]; }
		void jacobian(Real, const Vector<Real>&, Matrix<Real>& J) const override { J(0, 0) = -1; }
	};

	// Damped pendulum around 0.5, with all rates multiplied by one number
	struct Pendulum : Systems::DynamicalSystemBase<2, 0> {
		Real rate;
		explicit Pendulum(Real r) : rate(r) {}
		void derivs(Real, const Vector<Real>& x, Vector<Real>& d) const override {
			d[0] = rate * x[1];
			d[1] = rate * (-std::sin(x[0] - Real(0.5)) - Real(0.3) * x[1]);
		}
	};

	PolynomReal FromRoots(const std::vector<Real>& roots) {
		PolynomReal p({Real(1)});
		for (Real r : roots)
			p = p * PolynomReal({-r, Real(1)});
		return p;
	}

	template<class Roots>
	void CheckRoots(const Roots& found, const std::vector<Real>& expected, Real tolerance) {
		REQUIRE(int(found.size()) == int(expected.size()));
		std::vector<Real> real;
		for (int i = 0; i < int(found.size()); ++i)
			real.push_back(found[i].real());
		std::sort(real.begin(), real.end());
		for (size_t i = 0; i < real.size(); ++i)
			CHECK(RelativeError(real[i], expected[i]) < tolerance);
	}
}

TEST_CASE("Review21 - Polynomial roots do not depend on the unit of the variable", "[root-finding][review21]") {
	for (Real s : {TOL(1e-6, 1e-3), Real(1), TOL(1e6, 1e3)}) {
		INFO("scale " << s);
		const std::vector<Real> roots{s, 2 * s, 3 * s, 5 * s};
		const auto p = FromRoots(roots);
		const Real tolerance = TOL(1e-9, 5e-2);
		CheckRoots(RootFinding::LaguerreRoots(p), roots, tolerance);
		CheckRoots(RootFinding::EigenvalueRoots(p), roots, tolerance);
		CheckRoots(RootFinding::BairstowRoots(p), roots, tolerance);
		Complex a, b, c, d;
		SolveQuartic(p[4], p[3], p[2], p[1], p[0], a, b, c, d);
		CheckRoots(std::vector<Complex>{a, b, c, d}, roots, tolerance);
	}
}

TEST_CASE("Review21 - Bracketing root finders with small function values", "[root-finding][review21]") {
	const Real s = TOL(1e-19, 1e-12), root = std::log(Real(20)), xacc = TOL(1e-10, 1e-5);
	const auto f = [s](Real x) { return s * (std::exp(x) - 20); };
	const Real tolerance = TOL(1e-9, 1e-4);
	CHECK(std::abs(RootFinding::FindRootBisection(f, 0, 5, xacc) - root) < tolerance);
	CHECK(std::abs(RootFinding::FindRootBrent(f, 0, 5, xacc) - root) < tolerance);
	CHECK(std::abs(RootFinding::FindRootRidders(f, 0, 5, xacc) - root) < tolerance);
	CHECK(std::abs(RootFinding::FindRootNewton(f, 0, 5, xacc) - root) < tolerance);
	const auto none = RootFinding::FindAllRealRootsInInterval([s](Real x) { return s * (x * x + 1); }, Real(-2), Real(2.1));
	CHECK(none.roots.empty());
}

TEST_CASE("Review21 - Eigenvalues of a badly scaled companion matrix", "[eigensolver][review21]") {
	const std::vector<Real> roots{TOL(1000, 10), TOL(2000, 20), TOL(3000, 30), TOL(5000, 50)};
	const auto p = FromRoots(roots);
	Matrix<Real> companion(4, 4);
	for (int i = 0; i < 4; ++i) {
		companion(0, i) = -p[3 - i];
		if (i > 0)
			companion(i, i - 1) = 1;
	}
	const auto result = EigenSolver::Solve(companion);
	REQUIRE(result.converged);
	std::vector<Real> found;
	for (const auto& e : result.eigenvalues)
		found.push_back(e.real);
	std::sort(found.begin(), found.end());
	for (int i = 0; i < 4; ++i)
		CHECK(RelativeError(found[i], roots[i]) < TOL(1e-9, 1e-2));
}

TEST_CASE("Review21 - Eigenvectors of rank deficient and sparse matrices", "[eigensolver][review21]") {
	std::mt19937 generator(3);
	std::uniform_int_distribution<int> die(0, 8);
	for (int k = 0; k < 500; ++k) {
		const int n = 2 + k % 9;
		Matrix<Real> a(n, n);
		for (int i = 0; i < n; ++i)
			for (int j = 0; j < n; ++j) {
				const int value = die(generator);
				a(i, j) = value < 3 ? Real(value - 1) : Real(0);
			}
		const auto result = EigenSolver::Solve(a);
		INFO("matrix " << k);
		CHECK(result.converged);
		CHECK(result.maxResidual < TOL(1e-11, 1e-3));
	}
}

TEST_CASE("Review21 - Complex eigenvalues of cyclic permutations", "[eigensolver][review21]") {
	for (int n : {3, 4, 6}) {
		Matrix<Complex> cyclic(n, n);
		for (int i = 0; i < n; ++i)
			cyclic(i, (i + 1) % n) = Complex(1);
		const auto result = ComplexEigenSolver::Solve(cyclic);
		INFO("n = " << n);
		CHECK(result.converged);
		CHECK(result.maxResidual < TOL(1e-12, 1e-4));
	}
}

TEST_CASE("Review21 - Symmetric eigenvalues and matrix predicates in small units", "[eigensolver][matrix-alg][review21]") {
	const Real unit = Real(1e-12);
	MatrixSym<Real> symmetric(2);
	symmetric(0, 0) = symmetric(1, 1) = 2 * unit;
	symmetric(0, 1) = unit;
	const auto check = [&](const auto& result) {
		const Real low = std::min(result.eigenvalues[0], result.eigenvalues[1]);
		const Real high = std::max(result.eigenvalues[0], result.eigenvalues[1]);
		CHECK(RelativeError(low, unit) < TOL(1e-12, 1e-5));
		CHECK(RelativeError(high, 3 * unit) < TOL(1e-12, 1e-5));
	};
	check(SymmMatEigenSolverJacobi::Solve(symmetric));
	check(SymmMatEigenSolverQR::Solve(symmetric));
	const Matrix<Real> rotation(2, 2, {0, unit, -unit, 0});
	CHECK_FALSE(MatrixAlg::IsSymmetric(rotation));
	const Matrix<Real> identity(2, 2, {unit, 0, 0, unit});
	// Below its absolute tolerance a matrix counts as zero; the powers of this one do, it does not
	const Real small = TOL(1e-6, 1e-2);
	CHECK_FALSE(MatrixAlg::IsNilpotent(Matrix<Real>(2, 2, {small, 0, 0, small})));
	CHECK(MatrixAlg::RankGaussian(identity) == 2);
	CHECK(MatrixAlg::IsPositiveDefinite(identity));
}

TEST_CASE("Review21 - Polynomial fit does not depend on the unit of the abscissa", "[curve-fitting][review21]") {
	for (Real k : {Real(1e-4), Real(1), Real(1e4)}) {
		Vector<Real> x(20), y(20);
		for (int i = 0; i < 20; ++i) {
			const Real u = 1 + i * Real(0.3);
			x[i] = k * u;
			y[i] = 1 + 2 * u + 3 * u * u;
		}
		const auto fit = PolynomialFit(x, y, 2);
		INFO("unit " << k);
		CHECK(fit.effective_rank == 3);
		CHECK(std::abs(fit.coefficients[1] * k - 2) < TOL(1e-9, 1e-2));
		CHECK(std::abs(fit.coefficients[2] * k * k - 3) < TOL(1e-9, 1e-2));
	}
}

TEST_CASE("Review21 - Adaptive integrators end exactly at the requested time", "[ode][review21]") {
	const ODESystem system(1, Decay);
	std::mt19937 generator(1);
	std::uniform_real_distribution<Real> uniform(0, 1);
	const Real eps = TOL(1e-8, 1e-4);
	int failures = 0;
	for (int k = 0; k < 2000; ++k) {
		ODEAdaptiveIntegrator<DormandPrince5_Stepper> integrator(system);
		const Real start = uniform(generator), length = Real(0.1) + 3 * uniform(generator);
		try {
			const auto solution = integrator.integrate(Vector<Real>{1}, start, start + length, 0, eps);
			if (std::abs(solution.getXValuesAtEnd()[0] - std::exp(-length)) > 100 * eps)
				++failures;
		} catch (const std::exception&) {
			++failures;
		}
	}
	CHECK(failures == 0);
}

TEST_CASE("Review21 - Bulirsch-Stoer output between steps is as accurate as the steps", "[ode][review21]") {
	const ODESystem system(2, Oscillator);
	ODEAdaptiveIntegrator<BulirschStoer_Stepper> integrator(system);
	const auto solution = integrator.integrate(Vector<Real>{1, 0}, 0, 20, Real(0.1), TOL(1e-10, 1e-5));
	Real worst = 0;
	for (int i = 0; i < solution.size(); ++i)
		worst = std::max(worst, std::abs(solution.getXValue(i, 0) - std::cos(solution.getTValue(i))));
	CHECK(worst < TOL(1e-7, 1e-3));
}

TEST_CASE("Review21 - Stiff solvers in small and large units", "[ode][stiff][review21]") {
	StiffDecay system;
	const Real reference = SolveBDF2(system, 0, Vector<Real>{1}, 1, Real(0.01)).getXValuesAtEnd()[0];
	CHECK(RelativeError(reference, std::exp(Real(-1))) < Real(1e-3));
	for (Real unit : {Real(1e-9), Real(1e-6), Real(1e9)}) {
		const auto solution = SolveBDF2(system, 0, Vector<Real>{unit}, 1, Real(0.01));
		INFO("unit " << unit);
		CHECK(RelativeError(solution.getXValuesAtEnd()[0] / unit, reference) < TOL(1e-6, 1e-3));
	}
}

TEST_CASE("Review21 - Histogram of data in small units", "[statistics][histogram][review21]") {
	using namespace Statistics::Histogram;
	std::mt19937 generator(1);
	std::normal_distribution<Real> normal;
	Vector<Real> data(200), small(200);
	for (int i = 0; i < 200; ++i) {
		data[i] = normal(generator);
		small[i] = Real(1e-19) * data[i];
	}
	CHECK(ComputeHistogramAuto(small, BinningMethod::Scott).numBins == ComputeHistogramAuto(data, BinningMethod::Scott).numBins);
	for (int k = 1; k < 100; ++k) {
		const Real high = Real(0.1) * k;
		CHECK(CreateUniformBinEdges(Real(-0.3), high, k % 29 + 1)[k % 29 + 1] == high);
	}
	const Vector<Real> bad{1, std::numeric_limits<Real>::quiet_NaN(), 2};
	CHECK_THROWS(Statistics::Percentile(bad, 50));
}

TEST_CASE("Review21 - Function analyzer on flat and small functions", "[analyzers][review21]") {
	RealFunction quartic([](Real x) { return x * x * x * x; });
	RealFunctionAnalyzer flat(quartic);
	const auto optimums = flat.GetLocalOptimumsClassified(Real(-1.03), 1, TOL(1e-6, 1e-3));
	REQUIRE(optimums.size() == 1);
	CHECK(optimums[0].type == CriticalPointType::LOCAL_MINIMUM);

	RealFunction small([](Real x) { return Real(1e-9) * std::sin(x); });
	RealFunctionAnalyzer wave(small);
	const auto roots = wave.GetRoots(-1, 10, TOL(1e-6, 1e-4));
	REQUIRE(roots.size() == 4);
	for (int i = 0; i < 4; ++i)
		CHECK(std::abs(roots[i] - i * Constants::PI) < TOL(1e-5, 1e-3));

	RealFunction zero([](Real) { return Real(0); });
	const RealFunctionComparer comparer(quartic, zero);
	CHECK(comparer.getAbsDiffMax(0, 1, 10) == 1); // the largest difference is at the end point
}

TEST_CASE("Review21 - Consistency of a linear system does not depend on its right side's unit", "[linear-system][review21]") {
	const Matrix<Real> a(2, 2, {1, 2, 2, 4});
	auto status = [&](Real s, Real second) { return Systems::LinearSystem<Real>(a, Vector<Real>{s, second * s}).Analyze().solutionStatuses[0]; };
	for (Real s : {Real(1e-12), Real(1e12)}) {
		CHECK(status(s, 2) == status(1, 2));
		CHECK(status(s, 3) == status(1, 3));
	}
	CHECK(status(1, 2) != status(1, 3));
}

TEST_CASE("Review21 - Fixed points of slow and fast systems", "[dynamical-systems][review21]") {
	for (Real rate : {TOL(1e-12, 1e-6), Real(1), Real(1e4)}) {
		Pendulum system(rate);
		const auto point = Systems::FixedPointFinder::Find(system, Vector<Real>{Real(0.7), Real(0.2)});
		INFO("rate " << rate);
		CHECK(std::abs(point.location[0] - Real(0.5)) < TOL(1e-8, 1e-3));
		CHECK(std::abs(point.location[1]) < TOL(1e-8, 1e-3));
		CHECK(point.isStable);
		CHECK(point.type == Systems::FixedPointType::StableFocus);
	}
}
