#include <catch2/catch_all.hpp>
#include "../../TestPrecision.h"

#include <cmath>
#include <limits>

#ifdef MML_USE_SINGLE_HEADER
#include <MML.h>
#else
#include <mml/algorithms/ODESolvers/ODEStepCalculators.h>
#include <mml/interfaces/IODESystem.h>
#endif

using namespace MML;
using namespace MML::Testing;

namespace MML::Tests::Algorithms::ODEStepCalculatorTests
{
	/////////////////////////////////////////////////////////////////////////////////////
	///                         TEST ODE SYSTEMS                                      ///
	/////////////////////////////////////////////////////////////////////////////////////

	// Free particle: dx/dt = v, dv/dt = 0
	// Solution: x(t) = x0 + v0*t, v(t) = v0
	class FreeParticle1D final : public IODESystem
	{
	public:
		int getDim() const override { return 2; }

		void derivs(const Real /*t*/, const Vector<Real>& x, Vector<Real>& dxdt) const override
		{
			dxdt[0] = x[1];       // dx/dt = v
			dxdt[1] = static_cast<MML::Real>(0.0);  // dv/dt = 0
		}
	};

	// Simple harmonic oscillator: dx/dt = v, dv/dt = -x
	// Solution: x(t) = A*cos(t + φ), v(t) = -A*sin(t + φ)
	class SimpleHarmonicOscillator final : public IODESystem
	{
	public:
		int getDim() const override { return 2; }

		void derivs(const Real /*t*/, const Vector<Real>& x, Vector<Real>& dxdt) const override
		{
			dxdt[0] = x[1];        // dx/dt = v
			dxdt[1] = -x[0];       // dv/dt = -x (omega = 1)
		}
	};

	// Exponential decay: dy/dt = -y
	// Solution: y(t) = y0 * exp(-t)
	class ExponentialDecay final : public IODESystem
	{
	public:
		int getDim() const override { return 1; }

		void derivs(const Real /*t*/, const Vector<Real>& y, Vector<Real>& dydt) const override
		{
			dydt[0] = -y[0];
		}
	};

	// Exponential growth: dy/dt = y
	// Solution: y(t) = y0 * exp(t)
	class ExponentialGrowth final : public IODESystem
	{
	public:
		int getDim() const override { return 1; }

		void derivs(const Real /*t*/, const Vector<Real>& y, Vector<Real>& dydt) const override
		{
			dydt[0] = y[0];
		}
	};

	// Polynomial ODE: dy/dt = t^2
	// Solution: y(t) = y0 + t^3/3
	class PolynomialODE final : public IODESystem
	{
	public:
		int getDim() const override { return 1; }

		void derivs(const Real t, const Vector<Real>& /*y*/, Vector<Real>& dydt) const override
		{
			dydt[0] = t * t;
		}
	};

	// Coupled linear system: dx/dt = y, dy/dt = -x
	// (Same as SHO but framed differently for testing)
	class CoupledLinearSystem final : public IODESystem
	{
	public:
		int getDim() const override { return 2; }

		void derivs(const Real /*t*/, const Vector<Real>& x, Vector<Real>& dxdt) const override
		{
			dxdt[0] = x[1];
			dxdt[1] = -x[0];
		}
	};

	// Falling body with gravity: dx/dt = v, dv/dt = -g
	// Solution: x(t) = x0 + v0*t - 0.5*g*t^2, v(t) = v0 - g*t
	class FallingBody final : public IODESystem
	{
		Real _g;
	public:
		FallingBody(Real g = static_cast<MML::Real>(9.81)) : _g(g) {}
		int getDim() const override { return 2; }

		void derivs(const Real /*t*/, const Vector<Real>& x, Vector<Real>& dxdt) const override
		{
			dxdt[0] = x[1];    // dx/dt = v
			dxdt[1] = -_g;     // dv/dt = -g
		}
	};

	// Deliberately outside the Verlet/Leapfrog contract: acceleration depends on velocity.
	class LinearDragParticle final : public IODESystem
	{
		Real _drag;
	public:
		explicit LinearDragParticle(Real drag) : _drag(drag) {}
		int getDim() const override { return 2; }

		void derivs(const Real /*t*/, const Vector<Real>& x, Vector<Real>& dxdt) const override
		{
			dxdt[0] = x[1];
			dxdt[1] = -_drag * x[1];
		}
	};

	/////////////////////////////////////////////////////////////////////////////////////
	///                    HELPER: GENERIC STEP TESTER                                ///
	/////////////////////////////////////////////////////////////////////////////////////

	template <typename StepCalc>
	void TestStepCalculatorContract(const StepCalc& stepCalc, const char* name)
	{
		DYNAMIC_SECTION(name << " - basic contract")
		{
			TEST_PRECISION_INFO();

			FreeParticle1D sys;
			const Real t = static_cast<MML::Real>(1.23);
			const Real h = static_cast<MML::Real>(0.1);

			Vector<Real> x_start(2);
			x_start[0] = static_cast<MML::Real>(1.25);
			x_start[1] = static_cast<MML::Real>(-0.5);

			Vector<Real> dxdt(2);
			sys.derivs(t, x_start, dxdt);

			Vector<Real> x_out(2, std::numeric_limits<Real>::quiet_NaN());
			Vector<Real> x_err(2, std::numeric_limits<Real>::quiet_NaN());

			stepCalc.calcStep(sys, t, x_start, dxdt, h, x_out, x_err);

			const Vector<Real> expected{ x_start[0] + x_start[1] * h, x_start[1] };

			for (int i = 0; i < expected.size(); ++i)
			{
				REQUIRE(std::isfinite(x_out[i]));
				REQUIRE(std::isfinite(x_err[i]));
				REQUIRE_THAT(x_out[i], Catch::Matchers::WithinAbs(expected[i], TOL(1e-12, 1e-5)));
				REQUIRE_THAT(x_err[i], Catch::Matchers::WithinAbs(static_cast<MML::Real>(0.0), TOL(1e-12, 1e-5)));
			}
		}
	}

	template <typename StepCalc>
	void TestExponentialDecay(const StepCalc& stepCalc, const char* name, Real expectedTol)
	{
		DYNAMIC_SECTION(name << " - exponential decay")
		{
			TEST_PRECISION_INFO();

			ExponentialDecay sys;
			Real t = static_cast<MML::Real>(0.0);
			Real h = static_cast<MML::Real>(0.01);
			Real y0 = static_cast<MML::Real>(1.0);

			Vector<Real> y(1);
			y[0] = y0;
			Vector<Real> dydt(1);
			Vector<Real> y_out(1);
			Vector<Real> y_err(1);

			// Integrate for 100 steps to t=1.0
			for (int step = 0; step < 100; ++step)
			{
				sys.derivs(t, y, dydt);
				stepCalc.calcStep(sys, t, y, dydt, h, y_out, y_err);
				y = y_out;
				t += h;
			}

			Real expected = y0 * std::exp(-static_cast<MML::Real>(1.0));
			REQUIRE_THAT(y[0], Catch::Matchers::WithinRel(expected, expectedTol));
		}
	}

	template <typename StepCalc>
	void TestHarmonicOscillator(const StepCalc& stepCalc, const char* name, Real expectedTol)
	{
		DYNAMIC_SECTION(name << " - harmonic oscillator")
		{
			TEST_PRECISION_INFO();

			SimpleHarmonicOscillator sys;
			Real t = static_cast<MML::Real>(0.0);
			Real h = static_cast<MML::Real>(0.01);

			Vector<Real> x(2);
			x[0] = static_cast<MML::Real>(1.0);  // x(0) = 1
			x[1] = static_cast<MML::Real>(0.0);  // v(0) = 0, so A=1, φ=0

			Vector<Real> dxdt(2);
			Vector<Real> x_out(2);
			Vector<Real> x_err(2);

			// Integrate for one period (2*pi)
			int steps = static_cast<int>(2.0 * Constants::PI / h);
			for (int step = 0; step < steps; ++step)
			{
				sys.derivs(t, x, dxdt);
				stepCalc.calcStep(sys, t, x, dxdt, h, x_out, x_err);
				x = x_out;
				t += h;
			}

			// After one period, should return to initial conditions
			// Velocity tolerance is larger because it accumulates phase error differently
			REQUIRE_THAT(x[0], Catch::Matchers::WithinRel(static_cast<MML::Real>(1.0), expectedTol));
			REQUIRE_THAT(x[1], Catch::Matchers::WithinAbs(static_cast<MML::Real>(0.0), static_cast<MML::Real>(10.0) * expectedTol));
		}
	}

	template <typename StepCalc>
	void TestPolynomialODE(const StepCalc& stepCalc, const char* name, Real expectedTol)
	{
		DYNAMIC_SECTION(name << " - polynomial dy/dt = t^2")
		{
			TEST_PRECISION_INFO();

			PolynomialODE sys;
			Real t = static_cast<MML::Real>(0.0);
			Real h = static_cast<MML::Real>(0.01);

			Vector<Real> y(1);
			y[0] = static_cast<MML::Real>(0.0);  // y(0) = 0

			Vector<Real> dydt(1);
			Vector<Real> y_out(1);
			Vector<Real> y_err(1);

			// Integrate to t=1.0
			int steps = std::lround(static_cast<MML::Real>(1.0) / h);
			for (int step = 0; step < steps; ++step)
			{
				sys.derivs(t, y, dydt);
				stepCalc.calcStep(sys, t, y, dydt, h, y_out, y_err);
				y = y_out;
				t += h;
			}

			// y(1) = 1^3/3 = 1/3
			Real expected = static_cast<MML::Real>(1.0) / static_cast<MML::Real>(3.0);
			REQUIRE_THAT(y[0], Catch::Matchers::WithinRel(expected, expectedTol));
		}
	}

	template <typename StepCalc>
	void TestFallingBody(const StepCalc& stepCalc, const char* name, Real expectedTol)
	{
		DYNAMIC_SECTION(name << " - falling body")
		{
			TEST_PRECISION_INFO();

			Real g = static_cast<MML::Real>(10.0);  // Simple gravity for easy calculation
			FallingBody sys(g);
			Real t = static_cast<MML::Real>(0.0);
			Real h = static_cast<MML::Real>(0.001);  // Small step for accuracy

			Vector<Real> x(2);
			x[0] = static_cast<MML::Real>(100.0);  // x0 = 100
			x[1] = static_cast<MML::Real>(0.0);    // v0 = 0

			Vector<Real> dxdt(2);
			Vector<Real> x_out(2);
			Vector<Real> x_err(2);

			// Integrate for 1 second
			int steps = std::lround(static_cast<MML::Real>(1.0) / h);
			for (int step = 0; step < steps; ++step)
			{
				sys.derivs(t, x, dxdt);
				stepCalc.calcStep(sys, t, x, dxdt, h, x_out, x_err);
				x = x_out;
				t += h;
			}

			// x(1) = 100 + 0*1 - 0.5*10*1^2 = 100 - 5 = 95
			// v(1) = 0 - 10*1 = -10
			REQUIRE_THAT(x[0], Catch::Matchers::WithinRel(static_cast<MML::Real>(95.0), expectedTol));
			REQUIRE_THAT(x[1], Catch::Matchers::WithinRel(static_cast<MML::Real>(-10.0), expectedTol));
		}
	}

	/////////////////////////////////////////////////////////////////////////////////////
	///                         EULER STEP CALCULATOR                                 ///
	/////////////////////////////////////////////////////////////////////////////////////

	TEST_CASE("Euler step calculator - basic contract", "[ODE][stepcalc][Euler]")
	{
		TestStepCalculatorContract(StepCalculators::EulerStepCalc, "Euler");
	}

	TEST_CASE("Euler step calculator - exponential decay", "[ODE][stepcalc][Euler]")
	{
		TestExponentialDecay(StepCalculators::EulerStepCalc, "Euler", static_cast<MML::Real>(0.01)); // 1% tolerance (1st order)
	}

	TEST_CASE("Euler step calculator - polynomial", "[ODE][stepcalc][Euler]")
	{
		TestPolynomialODE(StepCalculators::EulerStepCalc, "Euler", static_cast<MML::Real>(0.05)); // 5% tolerance (1st order, accumulated)
	}

	TEST_CASE("Euler step calculator - falling body", "[ODE][stepcalc][Euler]")
	{
		TestFallingBody(StepCalculators::EulerStepCalc, "Euler", static_cast<MML::Real>(0.001));
	}

	/////////////////////////////////////////////////////////////////////////////////////
	///                      EULER-CROMER STEP CALCULATOR                             ///
	/////////////////////////////////////////////////////////////////////////////////////

	TEST_CASE("Euler-Cromer step calculator - basic contract", "[ODE][stepcalc][EulerCromer]")
	{
		TestStepCalculatorContract(StepCalculators::EulerCromerStepCalc, "Euler-Cromer");
	}

	TEST_CASE("Euler-Cromer step calculator - exponential decay", "[ODE][stepcalc][EulerCromer]")
	{
		TestExponentialDecay(StepCalculators::EulerCromerStepCalc, "Euler-Cromer", static_cast<MML::Real>(0.001)); // Better than Euler
	}

	TEST_CASE("Euler-Cromer step calculator - provides error estimate", "[ODE][stepcalc][EulerCromer]")
	{
		TEST_PRECISION_INFO();

		ExponentialDecay sys;
		Vector<Real> y(1);
		y[0] = static_cast<MML::Real>(1.0);
		Vector<Real> dydt(1);
		Vector<Real> y_out(1);
		Vector<Real> y_err(1);

		sys.derivs(static_cast<MML::Real>(0.0), y, dydt);
		StepCalculators::EulerCromerStepCalc.calcStep(sys, static_cast<MML::Real>(0.0), y, dydt, static_cast<MML::Real>(0.1), y_out, y_err);

		// Euler-Cromer should provide non-zero error estimate
		REQUIRE(std::abs(y_err[0]) > static_cast<MML::Real>(0.0));
	}

	/////////////////////////////////////////////////////////////////////////////////////
	///                     VELOCITY VERLET STEP CALCULATOR                           ///
	/////////////////////////////////////////////////////////////////////////////////////

	TEST_CASE("Velocity Verlet step calculator - basic contract", "[ODE][stepcalc][VelocityVerlet]")
	{
		TestStepCalculatorContract(StepCalculators::VelocityVerletStepCalc, "VelocityVerlet");
	}

	TEST_CASE("Velocity Verlet step calculator - harmonic oscillator energy conservation", "[ODE][stepcalc][VelocityVerlet][symplectic]")
	{
		TEST_PRECISION_INFO();

		SimpleHarmonicOscillator sys;
		Real t = static_cast<MML::Real>(0.0);
		Real h = static_cast<MML::Real>(0.01);

		Vector<Real> x(2);
		x[0] = static_cast<MML::Real>(1.0);
		x[1] = static_cast<MML::Real>(0.0);

		Vector<Real> dxdt(2);
		Vector<Real> x_out(2);
		Vector<Real> x_err(2);

		// Initial energy: E = 0.5*(v^2 + x^2) = 0.5*(0 + 1) = 0.5
		Real E0 = static_cast<MML::Real>(0.5) * (x[0] * x[0] + x[1] * x[1]);

		// Integrate for many periods
		int steps = static_cast<int>(10.0 * 2.0 * Constants::PI / h);
		Real maxEnergyDeviation = static_cast<MML::Real>(0.0);

		for (int step = 0; step < steps; ++step)
		{
			sys.derivs(t, x, dxdt);
			StepCalculators::VelocityVerletStepCalc.calcStep(sys, t, x, dxdt, h, x_out, x_err);
			x = x_out;
			t += h;

			Real E = static_cast<MML::Real>(0.5) * (x[0] * x[0] + x[1] * x[1]);
			maxEnergyDeviation = std::max(maxEnergyDeviation, std::abs(E - E0));
		}

		// Symplectic integrators conserve energy well
		REQUIRE(maxEnergyDeviation < static_cast<MML::Real>(0.01));
	}

	/////////////////////////////////////////////////////////////////////////////////////
	///                      LEAPFROG STEP CALCULATOR                                 ///
	/////////////////////////////////////////////////////////////////////////////////////

	TEST_CASE("Leapfrog step calculator - basic contract", "[ODE][stepcalc][Leapfrog]")
	{
		TestStepCalculatorContract(StepCalculators::LeapfrogStepCalc, "Leapfrog");
	}

	TEST_CASE("Leapfrog step calculator - harmonic oscillator energy conservation", "[ODE][stepcalc][Leapfrog][symplectic]")
	{
		TEST_PRECISION_INFO();

		SimpleHarmonicOscillator sys;
		Real t = static_cast<MML::Real>(0.0);
		Real h = static_cast<MML::Real>(0.01);

		Vector<Real> x(2);
		x[0] = static_cast<MML::Real>(1.0);
		x[1] = static_cast<MML::Real>(0.0);

		Vector<Real> dxdt(2);
		Vector<Real> x_out(2);
		Vector<Real> x_err(2);

		Real E0 = static_cast<MML::Real>(0.5) * (x[0] * x[0] + x[1] * x[1]);

		int steps = static_cast<int>(10.0 * 2.0 * Constants::PI / h);
		Real maxEnergyDeviation = static_cast<MML::Real>(0.0);

		for (int step = 0; step < steps; ++step)
		{
			sys.derivs(t, x, dxdt);
			StepCalculators::LeapfrogStepCalc.calcStep(sys, t, x, dxdt, h, x_out, x_err);
			x = x_out;
			t += h;

			Real E = static_cast<MML::Real>(0.5) * (x[0] * x[0] + x[1] * x[1]);
			maxEnergyDeviation = std::max(maxEnergyDeviation, std::abs(E - E0));
		}

		REQUIRE(maxEnergyDeviation < static_cast<MML::Real>(0.01));
	}

	TEST_CASE("Leapfrog and Velocity Verlet are equivalent for position-only acceleration", "[ODE][stepcalc][VelocityVerlet][Leapfrog]")
	{
		SimpleHarmonicOscillator sys;
		const Real t = static_cast<MML::Real>(0.37);
		const Real h = static_cast<MML::Real>(0.125);
		Vector<Real> x{ static_cast<MML::Real>(1.25), static_cast<MML::Real>(-0.75) };
		Vector<Real> dxdt(2);
		Vector<Real> verletOut(2), verletErr(2), leapfrogOut(2), leapfrogErr(2);
		sys.derivs(t, x, dxdt);

		StepCalculators::VelocityVerletStepCalc.calcStep(sys, t, x, dxdt, h, verletOut, verletErr);
		StepCalculators::LeapfrogStepCalc.calcStep(sys, t, x, dxdt, h, leapfrogOut, leapfrogErr);

		REQUIRE(leapfrogOut == verletOut);
		REQUIRE(leapfrogErr == verletErr);
	}

	TEST_CASE("Velocity Verlet rejects odd-dimensional states", "[ODE][stepcalc][VelocityVerlet][Leapfrog]")
	{
		ExponentialDecay oddDimensionalSystem;
		Vector<Real> x{ static_cast<MML::Real>(1.0) };
		Vector<Real> dxdt(1), xOut(1), xErr(1);
		oddDimensionalSystem.derivs(static_cast<MML::Real>(0.0), x, dxdt);

		REQUIRE_THROWS_AS(StepCalculators::VelocityVerletStepCalc.calcStep(
			oddDimensionalSystem, static_cast<MML::Real>(0.0), x, dxdt, static_cast<MML::Real>(0.1), xOut, xErr), ODESolverError);
		REQUIRE_THROWS_AS(StepCalculators::LeapfrogStepCalc.calcStep(
			oddDimensionalSystem, static_cast<MML::Real>(0.0), x, dxdt, static_cast<MML::Real>(0.1), xOut, xErr), ODESolverError);
	}

	TEST_CASE("Velocity-dependent acceleration is outside the Verlet contract", "[ODE][stepcalc][VelocityVerlet][contract]")
	{
		const Real drag = static_cast<MML::Real>(0.5);
		const Real h = static_cast<MML::Real>(0.1);
		LinearDragParticle sys(drag);
		Vector<Real> x{ static_cast<MML::Real>(0.0), static_cast<MML::Real>(2.0) };
		Vector<Real> dxdt(2), xOut(2), xErr(2);
		sys.derivs(static_cast<MML::Real>(0.0), x, dxdt);

		StepCalculators::VelocityVerletStepCalc.calcStep(
			sys, static_cast<MML::Real>(0.0), x, dxdt, h, xOut, xErr);

		const Real velocityHalfStep = x[1] + static_cast<MML::Real>(0.5) * h * dxdt[1];
		const Real velocityVerletVelocity = x[1] + static_cast<MML::Real>(0.5) * h
			* (dxdt[1] - drag * x[1]);
		const Real kickDriftKickVelocity = velocityHalfStep
			- static_cast<MML::Real>(0.5) * h * drag * velocityHalfStep;

		// For a(v), evaluating the final force at v_n or v_{n+1/2} gives different maps.
		// Neither map is covered by this calculator's symplectic or accuracy guarantees.
		REQUIRE_THAT(xOut[1], Catch::Matchers::WithinAbs(velocityVerletVelocity, TOL(1e-12, 1e-5)));
		REQUIRE(std::abs(xOut[1] - kickDriftKickVelocity) > static_cast<MML::Real>(1e-6));
	}

	/////////////////////////////////////////////////////////////////////////////////////
	///                      MIDPOINT STEP CALCULATOR                                 ///
	/////////////////////////////////////////////////////////////////////////////////////

	TEST_CASE("Midpoint step calculator - basic contract", "[ODE][stepcalc][Midpoint]")
	{
		TestStepCalculatorContract(StepCalculators::MidpointStepCalc, "Midpoint");
	}

	TEST_CASE("Midpoint step calculator - exponential decay", "[ODE][stepcalc][Midpoint]")
	{
		TestExponentialDecay(StepCalculators::MidpointStepCalc, "Midpoint", static_cast<MML::Real>(0.0001)); // 2nd order
	}

	TEST_CASE("Midpoint step calculator - polynomial", "[ODE][stepcalc][Midpoint]")
	{
		TestPolynomialODE(StepCalculators::MidpointStepCalc, "Midpoint", static_cast<MML::Real>(0.0001));
	}

	/////////////////////////////////////////////////////////////////////////////////////
	///                         RK4 STEP CALCULATOR                                   ///
	/////////////////////////////////////////////////////////////////////////////////////

	TEST_CASE("RK4 step calculator - basic contract", "[ODE][stepcalc][RK4]")
	{
		TestStepCalculatorContract(StepCalculators::RK4_Basic, "RK4");
	}

	TEST_CASE("RK4 step calculator - exponential decay", "[ODE][stepcalc][RK4]")
	{
		TestExponentialDecay(StepCalculators::RK4_Basic, "RK4", static_cast<MML::Real>(1e-6)); // 4th order - very accurate
	}

	TEST_CASE("RK4 step calculator - harmonic oscillator", "[ODE][stepcalc][RK4]")
	{
		TestHarmonicOscillator(StepCalculators::RK4_Basic, "RK4", static_cast<MML::Real>(1e-2)); // Accumulated over 628 steps
	}

	TEST_CASE("RK4 step calculator - polynomial", "[ODE][stepcalc][RK4]")
	{
		TestPolynomialODE(StepCalculators::RK4_Basic, "RK4", TOL(1e-8, 1e-4)); // Exact for polynomials degree <= 4
	}

	TEST_CASE("RK4 step calculator - falling body", "[ODE][stepcalc][RK4]")
	{
		TestFallingBody(StepCalculators::RK4_Basic, "RK4", TOL(1e-8, 2e-3));
	}

	/////////////////////////////////////////////////////////////////////////////////////
	///                     RK5 CASH-KARP STEP CALCULATOR                             ///
	/////////////////////////////////////////////////////////////////////////////////////

	TEST_CASE("RK5 Cash-Karp step calculator - basic contract", "[ODE][stepcalc][RK5CashKarp]")
	{
		TestStepCalculatorContract(StepCalculators::RK5_CashKarp, "RK5-CashKarp");
	}

	TEST_CASE("RK5 Cash-Karp step calculator - exponential decay", "[ODE][stepcalc][RK5CashKarp]")
	{
		TestExponentialDecay(StepCalculators::RK5_CashKarp, "RK5-CashKarp", TOL(1e-8, 1e-4)); // 5th order
	}

	TEST_CASE("RK5 Cash-Karp step calculator - harmonic oscillator", "[ODE][stepcalc][RK5CashKarp]")
	{
		TestHarmonicOscillator(StepCalculators::RK5_CashKarp, "RK5-CashKarp", static_cast<MML::Real>(1e-2)); // Accumulated over 628 steps
	}

	TEST_CASE("RK5 Cash-Karp step calculator - provides error estimate", "[ODE][stepcalc][RK5CashKarp]")
	{
		TEST_PRECISION_INFO();

		ExponentialDecay sys;
		Vector<Real> y(1);
		y[0] = static_cast<MML::Real>(1.0);
		Vector<Real> dydt(1);
		Vector<Real> y_out(1);
		Vector<Real> y_err(1);

		sys.derivs(static_cast<MML::Real>(0.0), y, dydt);
		StepCalculators::RK5_CashKarp.calcStep(sys, static_cast<MML::Real>(0.0), y, dydt, static_cast<MML::Real>(0.1), y_out, y_err);

		// Should provide non-zero error estimate
		REQUIRE(std::abs(y_err[0]) > static_cast<MML::Real>(0.0));
		// Error estimate should be O(h^5) so relatively small
		REQUIRE(std::abs(y_err[0]) < static_cast<MML::Real>(1e-4));
	}

	/////////////////////////////////////////////////////////////////////////////////////
	///                   DORMAND-PRINCE 5 STEP CALCULATOR                            ///
	/////////////////////////////////////////////////////////////////////////////////////

	TEST_CASE("Dormand-Prince 5 step calculator - basic contract", "[ODE][stepcalc][DormandPrince5]")
	{
		TestStepCalculatorContract(StepCalculators::DormandPrince5StepCalc, "DormandPrince5");
	}

	TEST_CASE("Dormand-Prince 5 step calculator - exponential decay", "[ODE][stepcalc][DormandPrince5]")
	{
		TestExponentialDecay(StepCalculators::DormandPrince5StepCalc, "DormandPrince5", TOL(1e-8, 1e-4));
	}

	TEST_CASE("Dormand-Prince 5 step calculator - harmonic oscillator", "[ODE][stepcalc][DormandPrince5]")
	{
		TestHarmonicOscillator(StepCalculators::DormandPrince5StepCalc, "DormandPrince5", static_cast<MML::Real>(1e-2)); // Accumulated over 628 steps
	}

	TEST_CASE("Dormand-Prince 5 step calculator - provides error estimate", "[ODE][stepcalc][DormandPrince5]")
	{
		TEST_PRECISION_INFO();

		SimpleHarmonicOscillator sys;
		Vector<Real> x(2);
		x[0] = static_cast<MML::Real>(1.0);
		x[1] = static_cast<MML::Real>(0.0);
		Vector<Real> dxdt(2);
		Vector<Real> x_out(2);
		Vector<Real> x_err(2);

		sys.derivs(static_cast<MML::Real>(0.0), x, dxdt);
		StepCalculators::DormandPrince5StepCalc.calcStep(sys, static_cast<MML::Real>(0.0), x, dxdt, static_cast<MML::Real>(0.1), x_out, x_err);

		// Should provide non-zero error estimate
		REQUIRE((std::abs(x_err[0]) > static_cast<MML::Real>(0.0) || std::abs(x_err[1]) > static_cast<MML::Real>(0.0)));
	}

	/////////////////////////////////////////////////////////////////////////////////////
	///                   DORMAND-PRINCE 8 STEP CALCULATOR                            ///
	/////////////////////////////////////////////////////////////////////////////////////

	TEST_CASE("Dormand-Prince 8 step calculator - basic contract", "[ODE][stepcalc][DormandPrince8]")
	{
		TestStepCalculatorContract(StepCalculators::DormandPrince8StepCalc, "DormandPrince8");
	}

	TEST_CASE("Dormand-Prince 8 step calculator - exponential decay", "[ODE][stepcalc][DormandPrince8]")
	{
		TestExponentialDecay(StepCalculators::DormandPrince8StepCalc, "DormandPrince8", TOL(1e-10, 1e-5)); // 8th order - very accurate
	}

	TEST_CASE("Dormand-Prince 8 step calculator - harmonic oscillator", "[ODE][stepcalc][DormandPrince8]")
	{
		TestHarmonicOscillator(StepCalculators::DormandPrince8StepCalc, "DormandPrince8", static_cast<MML::Real>(1e-2)); // Accumulated over 628 steps
	}

	TEST_CASE("Dormand-Prince 8 step calculator - polynomial", "[ODE][stepcalc][DormandPrince8]")
	{
		TestPolynomialODE(StepCalculators::DormandPrince8StepCalc, "DormandPrince8", TOL(1e-12, 1e-5));
	}

	TEST_CASE("Dormand-Prince 8 step calculator - provides error estimate", "[ODE][stepcalc][DormandPrince8]")
	{
		TEST_PRECISION_INFO();

		ExponentialDecay sys;
		Vector<Real> y(1);
		y[0] = static_cast<MML::Real>(1.0);
		Vector<Real> dydt(1);
		Vector<Real> y_out(1);
		Vector<Real> y_err(1);

		sys.derivs(static_cast<MML::Real>(0.0), y, dydt);
		StepCalculators::DormandPrince8StepCalc.calcStep(sys, static_cast<MML::Real>(0.0), y, dydt, static_cast<MML::Real>(0.1), y_out, y_err);

		// Should provide non-zero error estimate
		REQUIRE(std::abs(y_err[0]) > static_cast<MML::Real>(0.0));
		// Error should be very small for 8th order
		REQUIRE(std::abs(y_err[0]) < TOL(1e-8, 1e-4));
	}

	/////////////////////////////////////////////////////////////////////////////////////
	///                        ORDER VERIFICATION TESTS                               ///
	/////////////////////////////////////////////////////////////////////////////////////

	TEST_CASE("Step calculators - order verification via step halving", "[ODE][stepcalc][order]")
	{
		TEST_PRECISION_INFO();

		ExponentialDecay sys;
		Real t0 = static_cast<MML::Real>(0.0);
		Real y0 = static_cast<MML::Real>(1.0);
		Real h = static_cast<MML::Real>(0.1);

		// Expected solution at t=h
		Real exact = y0 * std::exp(-h);

		// Test that higher-order methods have smaller errors
		Vector<Real> y(1), dydt(1), y_out(1), y_err(1);

		// Euler (1st order)
		y[0] = y0;
		sys.derivs(t0, y, dydt);
		StepCalculators::EulerStepCalc.calcStep(sys, t0, y, dydt, h, y_out, y_err);
		Real eulerErr = std::abs(y_out[0] - exact);

		// Midpoint (2nd order)
		y[0] = y0;
		sys.derivs(t0, y, dydt);
		StepCalculators::MidpointStepCalc.calcStep(sys, t0, y, dydt, h, y_out, y_err);
		Real midpointErr = std::abs(y_out[0] - exact);

		// RK4 (4th order)
		y[0] = y0;
		sys.derivs(t0, y, dydt);
		StepCalculators::RK4_Basic.calcStep(sys, t0, y, dydt, h, y_out, y_err);
		Real rk4Err = std::abs(y_out[0] - exact);

		// Dormand-Prince 5 (5th order)
		y[0] = y0;
		sys.derivs(t0, y, dydt);
		StepCalculators::DormandPrince5StepCalc.calcStep(sys, t0, y, dydt, h, y_out, y_err);
		Real dp5Err = std::abs(y_out[0] - exact);

		// Dormand-Prince 8 (8th order)
		y[0] = y0;
		sys.derivs(t0, y, dydt);
		StepCalculators::DormandPrince8StepCalc.calcStep(sys, t0, y, dydt, h, y_out, y_err);
		Real dp8Err = std::abs(y_out[0] - exact);

		// Higher order should mean smaller error
		REQUIRE(midpointErr < eulerErr);
		REQUIRE(rk4Err < midpointErr);
		REQUIRE(dp5Err < rk4Err);
		if constexpr (std::is_same_v<Real, float>) {
			// Both dp8 and dp5 errors underflow to 0 with float, so just verify dp8 <= dp5
			REQUIRE(dp8Err <= dp5Err);
		} else {
			REQUIRE(dp8Err < dp5Err);
		}
	}

	/////////////////////////////////////////////////////////////////////////////////////
	///                     ALL STEPPERS CONTRACT TEST                                ///
	/////////////////////////////////////////////////////////////////////////////////////

	TEST_CASE("All step calculators - unified contract test", "[ODE][stepcalc][AllSteppers]")
	{
		TestStepCalculatorContract(StepCalculators::EulerStepCalc, "Euler");
		TestStepCalculatorContract(StepCalculators::EulerCromerStepCalc, "Euler-Cromer");
		TestStepCalculatorContract(StepCalculators::VelocityVerletStepCalc, "VelocityVerlet");
		TestStepCalculatorContract(StepCalculators::LeapfrogStepCalc, "Leapfrog");
		TestStepCalculatorContract(StepCalculators::MidpointStepCalc, "Midpoint");
		TestStepCalculatorContract(StepCalculators::RK4_Basic, "RK4");
		TestStepCalculatorContract(StepCalculators::RK5_CashKarp, "RK5 Cash-Karp");
		TestStepCalculatorContract(StepCalculators::DormandPrince5StepCalc, "Dormand-Prince 5");
		TestStepCalculatorContract(StepCalculators::DormandPrince8StepCalc, "Dormand-Prince 8");
	}

	/////////////////////////////////////////////////////////////////////////////////////
	///                     CALLER-OWNED WORKSPACE                                    ///
	/////////////////////////////////////////////////////////////////////////////////////

	TEST_CASE("All step calculators - reused workspace gives identical steps", "[ODE][stepcalc][workspace]")
	{
		const IODESystemStepCalculator* calculators[] = {
			&StepCalculators::EulerStepCalc, &StepCalculators::EulerCromerStepCalc,
			&StepCalculators::VelocityVerletStepCalc, &StepCalculators::LeapfrogStepCalc,
			&StepCalculators::MidpointStepCalc, &StepCalculators::RK4_Basic,
			&StepCalculators::RK5_CashKarp, &StepCalculators::DormandPrince5StepCalc,
			&StepCalculators::DormandPrince8StepCalc };
		SimpleHarmonicOscillator system;
		const Real h = static_cast<Real>(0.05);

		// One workspace for all calculators, starting with the wrong size and stale contents
		std::vector<Vector<Real>> workspace(1, Vector<Real>(5, static_cast<Real>(7)));

		for (int c = 0; c < 9; ++c) {
			INFO("calculator " << c);
			Vector<Real> x(2), dxdt(2), expected(2), expectedError(2), actual(2), actualError(2);
			x[0] = static_cast<Real>(1);
			x[1] = static_cast<Real>(0.5);
			for (int step = 0; step < 10; ++step) {
				const Real t = step * h;
				system.derivs(t, x, dxdt);
				calculators[c]->calcStep(system, t, x, dxdt, h, expected, expectedError);
				calculators[c]->calcStepWithWorkspace(system, t, x, dxdt, h, actual, actualError, workspace);
				for (int i = 0; i < 2; ++i) {
					REQUIRE(actual[i] == expected[i]);
					REQUIRE(actualError[i] == expectedError[i]);
				}
				x = expected;
			}
		}
	}

	TEST_CASE("Step calculator without workspace support uses calcStep", "[ODE][stepcalc][workspace]")
	{
		class ShiftByOne final : public IODESystemStepCalculator {
		public:
			void calcStep(const IODESystem&, const Real, const Vector<Real>& x_start, const Vector<Real>&, const Real,
						  Vector<Real>& x_out, Vector<Real>& x_err) const override {
				x_out[0] = x_start[0] + 1;
				x_err[0] = 0;
			}
		};
		ExponentialDecay system;
		Vector<Real> x(1), dxdt(1), out(1), error(1);
		x[0] = 2;
		std::vector<Vector<Real>> workspace;
		ShiftByOne().calcStepWithWorkspace(system, 0, x, dxdt, 1, out, error, workspace);
		REQUIRE(out[0] == static_cast<Real>(3));
		REQUIRE(workspace.empty());
	}

} // namespace MML::Tests::Algorithms::ODEStepCalculatorTests
