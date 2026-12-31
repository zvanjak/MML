///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        ContinuousSystems.h                                                 ///
///  Description: Classic continuous dynamical systems                                ///
///               Lorenz, Rössler, Van der Pol, Duffing, Chua, Hénon-Heiles, etc.     ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see LICENSE.md)                                        ///
///                                                                                   ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_CONTINUOUS_SYSTEMS_H
#define MML_CONTINUOUS_SYSTEMS_H

#include <mml/MMLBase.h>
#include <mml/base/Vector/Vector.h>
#include <mml/base/Matrix/Matrix.h>
#include <mml/systems/DynamicalSystem/DynamicalSystemBase.h>

#include <algorithm>
#include <cmath>

namespace MML::Systems 
{
	//=============================================================================
	// LORENZ SYSTEM
	//=============================================================================

	/// @brief The classic Lorenz attractor
	///
	/// dx/dt = σ(y - x)
	/// dy/dt = x(ρ - z) - y
	/// dz/dt = xy - βz
	///
	/// Classic parameters: σ = 10, ρ = 28, β = 8/3
	class LorenzSystem : public DynamicalSystemBase<3, 3> {
	public:
		/// @brief Construct with default chaotic parameters
		LorenzSystem(Real sigma = static_cast<MML::Real>(10.0), Real rho = static_cast<MML::Real>(28.0), Real beta = static_cast<MML::Real>(8.0) / static_cast<MML::Real>(3.0)) {
			setParams(Vector<Real>{sigma, rho, beta});
			_stateNames = {"x", "y", "z"};
			_paramNames = {"sigma", "rho", "beta"};
			_paramRanges = {{static_cast<MML::Real>(0.0), static_cast<MML::Real>(50.0)}, {static_cast<MML::Real>(0.0), static_cast<MML::Real>(100.0)}, {static_cast<MML::Real>(0.0), static_cast<MML::Real>(10.0)}};
		}

		void derivs(Real /*t*/, const Vector<Real>& y, Vector<Real>& dydt) const override {
			Real sigma = _params[0];
			Real rho = _params[1];
			Real beta = _params[2];

			dydt[0] = sigma * (y[1] - y[0]);
			dydt[1] = y[0] * (rho - y[2]) - y[1];
			dydt[2] = y[0] * y[1] - beta * y[2];
		}

		void jacobian(Real /*t*/, const Vector<Real>& y, Matrix<Real>& J) const override {
			Real sigma = _params[0];
			Real rho = _params[1];
			Real beta = _params[2];

			J.resize(3, 3);
			J(0, 0) = -sigma;
			J(0, 1) = sigma;
			J(0, 2) = 0;
			J(1, 0) = rho - y[2];
			J(1, 1) = -1;
			J(1, 2) = -y[0];
			J(2, 0) = y[1];
			J(2, 1) = y[0];
			J(2, 2) = -beta;
		}

		bool hasAnalyticalJacobian() const override { return true; }
		bool isDissipative() const override { return true; }
		Vector<Real> getDefaultInitialCondition() const override { return Vector<Real>({1.0, 1.0, 1.0}); }
		
		/// @brief Divergence of flow (always negative for dissipative)
		Real getDivergence() const { return -(_params[0] + 1 + _params[2]); }
	};

	//=============================================================================
	// RÖSSLER SYSTEM
	//=============================================================================

	/// @brief Rössler attractor
	///
	/// dx/dt = -y - z
	/// dy/dt = x + ay
	/// dz/dt = b + z(x - c)
	class RosslerSystem : public DynamicalSystemBase<3, 3> {
	public:
		/// @brief Construct with default parameters
		RosslerSystem(Real a = static_cast<MML::Real>(0.2), Real b = static_cast<MML::Real>(0.2), Real c = static_cast<MML::Real>(5.7)) {
			setParams(Vector<Real>{a, b, c});
			_stateNames = {"x", "y", "z"};
			_paramNames = {"a", "b", "c"};
			_paramRanges = {{static_cast<MML::Real>(0.0), static_cast<MML::Real>(1.0)}, {static_cast<MML::Real>(0.0), static_cast<MML::Real>(1.0)}, {static_cast<MML::Real>(0.0), static_cast<MML::Real>(20.0)}};
		}

		void derivs(Real /*t*/, const Vector<Real>& y, Vector<Real>& dydt) const override {
			Real a = _params[0];
			Real b = _params[1];
			Real c = _params[2];

			dydt[0] = -y[1] - y[2];
			dydt[1] = y[0] + a * y[1];
			dydt[2] = b + y[2] * (y[0] - c);
		}

		void jacobian(Real /*t*/, const Vector<Real>& y, Matrix<Real>& J) const override {
			Real a = _params[0];
			Real c = _params[2];

			J.resize(3, 3);
			J(0, 0) = 0;
			J(0, 1) = -1;
			J(0, 2) = -1;
			J(1, 0) = 1;
			J(1, 1) = a;
			J(1, 2) = 0;
			J(2, 0) = y[2];
			J(2, 1) = 0;
			J(2, 2) = y[0] - c;
		}

		bool hasAnalyticalJacobian() const override { return true; }
		/// @brief Whether volumes shrink on average: the divergence is a + x - c, and x averages about 0
		bool isDissipative() const override { return _params[2] > _params[0]; }
	};

	//=============================================================================
	// VAN DER POL OSCILLATOR
	//=============================================================================

	/// @brief Van der Pol oscillator (2D)
	///
	/// x'' - μ(1 - x²)x' + x = 0
	/// Written as:
	/// dx/dt = y
	/// dy/dt = μ(1 - x²)y - x
	class VanDerPolSystem : public DynamicalSystemBase<2, 1> {
	public:
		/// @brief Construct with nonlinearity parameter
		VanDerPolSystem(Real mu = static_cast<MML::Real>(1.0)) {
			setParams(Vector<Real>{mu});
			_stateNames = {"x", "v"};
			_paramNames = {"mu"};
			_paramRanges = {{static_cast<MML::Real>(0.0), static_cast<MML::Real>(10.0)}};
		}

		void derivs(Real /*t*/, const Vector<Real>& y, Vector<Real>& dydt) const override {
			Real mu = _params[0];
			dydt[0] = y[1];
			dydt[1] = mu * (1 - y[0] * y[0]) * y[1] - y[0];
		}

		void jacobian(Real /*t*/, const Vector<Real>& y, Matrix<Real>& J) const override {
			Real mu = _params[0];
			J.resize(2, 2);
			J(0, 0) = 0;
			J(0, 1) = 1;
			J(1, 0) = -2 * mu * y[0] * y[1] - 1;
			J(1, 1) = mu * (1 - y[0] * y[0]);
		}

		bool hasAnalyticalJacobian() const override { return true; }
		/// @brief Volumes shrink on the limit cycle for μ > 0, though not everywhere
		bool isDissipative() const override { return _params[0] > 0; }
		/// @brief A state close to the limit cycle; the origin is a fixed point
		Vector<Real> getDefaultInitialCondition() const override { return Vector<Real>{Real(2), Real(0)}; }
	};

	//=============================================================================
	// DUFFING OSCILLATOR
	//=============================================================================

	/// @brief Duffing oscillator with forcing
	///
	/// x'' + δx' + αx + βx³ = γcos(ωt)
	/// State: [x, v, θ] where θ = ωt mod 2π
	class DuffingSystem : public DynamicalSystemBase<3, 5> {
	public:
		/// @brief Construct with parameters
		DuffingSystem(Real delta = static_cast<MML::Real>(0.3), Real alpha = static_cast<MML::Real>(-1.0), Real beta = static_cast<MML::Real>(1.0), Real gamma = static_cast<MML::Real>(0.5), Real omega = static_cast<MML::Real>(1.2)) {
			setParams(Vector<Real>{delta, alpha, beta, gamma, omega});
			_stateNames = {"x", "v", "theta"};
			_paramNames = {"delta", "alpha", "beta", "gamma", "omega"};
			_paramRanges = {{static_cast<MML::Real>(0.0), static_cast<MML::Real>(1.0)}, {static_cast<MML::Real>(-2.0), static_cast<MML::Real>(2.0)}, {static_cast<MML::Real>(0.0), static_cast<MML::Real>(2.0)}, {static_cast<MML::Real>(0.0), static_cast<MML::Real>(1.0)}, {static_cast<MML::Real>(0.0), static_cast<MML::Real>(3.0)}};
		}

		void derivs(Real /*t*/, const Vector<Real>& y, Vector<Real>& dydt) const override {
			Real delta = _params[0];
			Real alpha = _params[1];
			Real beta = _params[2];
			Real gamma = _params[3];
			Real omega = _params[4];

			dydt[0] = y[1];
			dydt[1] = -delta * y[1] - alpha * y[0] - beta * y[0] * y[0] * y[0] + gamma * std::cos(y[2]);
			dydt[2] = omega;
		}

		void jacobian(Real /*t*/, const Vector<Real>& y, Matrix<Real>& J) const override {
			Real delta = _params[0];
			Real alpha = _params[1];
			Real beta = _params[2];
			Real gamma = _params[3];

			J.resize(3, 3);
			J(0, 0) = 0;
			J(0, 1) = 1;
			J(0, 2) = 0;
			J(1, 0) = -alpha - 3 * beta * y[0] * y[0];
			J(1, 1) = -delta;
			J(1, 2) = -gamma * std::sin(y[2]);
			J(2, 0) = 0;
			J(2, 1) = 0;
			J(2, 2) = 0;
		}

		bool hasAnalyticalJacobian() const override { return true; }
		/// @brief The forcing phase θ is part of the state, so this 3D system is autonomous
		bool isAutonomous() const override { return true; }
		bool isDissipative() const override { return _params[0] > 0; }
	};

	//=============================================================================
	// CHUA'S CIRCUIT
	//=============================================================================

	/// @brief Chua's circuit - electronic chaos
	///
	/// dx/dt = α(y - x - f(x))
	/// dy/dt = x - y + z
	/// dz/dt = -βy
	///
	/// f(x) = bx + 0.5(a-b)(|x+1| - |x-1|)  (piecewise-linear)
	class ChuaCircuit : public DynamicalSystemBase<3, 4> {
	public:
		ChuaCircuit(Real alpha = static_cast<MML::Real>(15.6), Real beta = static_cast<MML::Real>(28.0), Real a = static_cast<MML::Real>(-1.143), Real b = static_cast<MML::Real>(-0.714)) {
			setParams(Vector<Real>{alpha, beta, a, b});
			_stateNames = {"x", "y", "z"};
			_paramNames = {"alpha", "beta", "a", "b"};
			_paramRanges = {{static_cast<MML::Real>(0.0), static_cast<MML::Real>(30.0)}, {static_cast<MML::Real>(0.0), static_cast<MML::Real>(50.0)}, {static_cast<MML::Real>(-2.0), static_cast<MML::Real>(0.0)}, {static_cast<MML::Real>(-1.0), static_cast<MML::Real>(0.0)}};
		}

		void derivs(Real /*t*/, const Vector<Real>& y, Vector<Real>& dydt) const override {
			Real alpha = _params[0];
			Real beta = _params[1];
			Real a = _params[2];
			Real b = _params[3];

			// Chua's nonlinearity
			Real x = y[0];
			Real fx = b * x + MML::Real(0.5) * (a - b) * (std::abs(x + 1) - std::abs(x - 1));

			dydt[0] = alpha * (y[1] - x - fx);
			dydt[1] = y[0] - y[1] + y[2];
			dydt[2] = -beta * y[1];
		}

		void jacobian(Real /*t*/, const Vector<Real>& y, Matrix<Real>& J) const override {
			Real alpha = _params[0];
			Real beta = _params[1];
			Real a = _params[2];
			Real b = _params[3];

			// Derivative of Chua nonlinearity
			Real x = y[0];
			Real dfx;
			if (x < -1)
				dfx = b;
			else if (x > 1)
				dfx = b;
			else
				dfx = a;

			J.resize(3, 3);
			J(0, 0) = alpha * (-1 - dfx);
			J(0, 1) = alpha;
			J(0, 2) = 0;
			J(1, 0) = 1;
			J(1, 1) = -1;
			J(1, 2) = 1;
			J(2, 0) = 0;
			J(2, 1) = -beta;
			J(2, 2) = 0;
		}

		bool hasAnalyticalJacobian() const override { return true; }
		/// @brief Whether volumes shrink for |x| > 1; near the origin they may grow
		bool isDissipative() const override { return _params[0] * (1 + _params[3]) + 1 > 0; }
		/// @brief A state that leads to the attractor; the origin is a fixed point
		Vector<Real> getDefaultInitialCondition() const override { return Vector<Real>{Real(0.7), Real(0), Real(0)}; }
	};

	//=============================================================================
	// HÉNON-HEILES SYSTEM
	//=============================================================================

	/// @brief Hénon-Heiles Hamiltonian system
	///
	/// H = 0.5(px² + py² + x² + y²) + x²y - y³/3
	/// 4D phase space: [x, y, px, py]
	class HenonHeilesSystem : public DynamicalSystemBase<4, 1> {
	public:
		/// @brief Construct with energy level
		HenonHeilesSystem(Real energy = static_cast<MML::Real>(0.1)) {
			setParams(Vector<Real>{energy});
			_stateNames = {"x", "y", "px", "py"};
			_paramNames = {"E"};
			_paramRanges = {{static_cast<MML::Real>(0.0), static_cast<MML::Real>(0.166)}};
		}

		void derivs(Real /*t*/, const Vector<Real>& y, Vector<Real>& dydt) const override {
			// Hamilton's equations
			dydt[0] = y[2];                          // dx/dt = ∂H/∂px = px
			dydt[1] = y[3];                          // dy/dt = ∂H/∂py = py
			dydt[2] = -y[0] - 2 * y[0] * y[1];       // dpx/dt = -∂H/∂x
			dydt[3] = -y[1] - y[0] * y[0] + y[1] * y[1]; // dpy/dt = -∂H/∂y
		}

		void jacobian(Real /*t*/, const Vector<Real>& y, Matrix<Real>& J) const override {
			J.resize(4, 4);
			// Zero out
			for (int i = 0; i < 4; ++i)
				for (int j = 0; j < 4; ++j)
					J(i, j) = 0;

			J(0, 2) = 1; // dx/dpx
			J(1, 3) = 1; // dy/dpy
			J(2, 0) = -1 - 2 * y[1]; // dpx/dx
			J(2, 1) = -2 * y[0];     // dpx/dy
			J(3, 0) = -2 * y[0];     // dpy/dx
			J(3, 1) = -1 + 2 * y[1]; // dpy/dy
		}

		bool hasAnalyticalJacobian() const override { return true; }
		bool isHamiltonian() const override { return true; }
		bool isDissipative() const override { return false; }
		
		/// @brief A state (3s, 0, 2s, 0) with the energy E; the state at rest for E <= 0
		Vector<Real> getDefaultInitialCondition() const override {
			const Real s = std::sqrt(2 * std::max(_params[0], Real(0)) / 13);
			return Vector<Real>{3 * s, Real(0), 2 * s, Real(0)};
		}

		int getNumInvariants() const override { return 1; }
		std::string getInvariantName(int i) const override {
			if (i != 0) throw IndexError("HenonHeilesSystem::getInvariantName - invariant index out of range");
			return "Energy";
		}
		Real computeInvariant(int i, const Vector<Real>& x) const override {
			if (i != 0) throw IndexError("HenonHeilesSystem::computeInvariant - invariant index out of range");
			return getEnergy(x);
		}

		/// @brief Get Hamiltonian value
		Real getEnergy(const Vector<Real>& y) const {
			Real x = y[0], yc = y[1], px = y[2], py = y[3];
			return MML::Real(0.5) * (px * px + py * py + x * x + yc * yc) + x * x * yc - yc * yc * yc / MML::Real(3.0);
		}
	};

	//=============================================================================
	// DOUBLE PENDULUM
	//=============================================================================

	/// @brief Double pendulum - classic example of chaos
	///
	/// State: [θ1, θ2, ω1, ω2] (angles and angular velocities)
	/// Parameters: [m1, m2, L1, L2, g]
	/// Masses and lengths must be finite and positive; gravity may be any finite value.
	class DoublePendulumSystem : public DynamicalSystemBase<4, 5> {
	protected:
		void ValidateParameter(int index, Real value) const override {
			if (index < 4)
				DynSysDetail::RequirePositive(value, "DoublePendulumSystem mass or length");
			else
				DynamicalSystemBase<4, 5>::ValidateParameter(index, value);
		}

	public:
		DoublePendulumSystem(Real m1 = 1.0, Real m2 = 1.0, Real L1 = 1.0, Real L2 = 1.0, Real gravity = 9.80665) {
			setParams(Vector<Real>{m1, m2, L1, L2, gravity});
			_stateNames = {"theta1", "theta2", "omega1", "omega2"};
			_paramNames = {"m1", "m2", "L1", "L2", "g"};
			_paramRanges = {{static_cast<MML::Real>(0.1), static_cast<MML::Real>(10.0)}, {static_cast<MML::Real>(0.1), static_cast<MML::Real>(10.0)}, {static_cast<MML::Real>(0.1), static_cast<MML::Real>(5.0)}, {static_cast<MML::Real>(0.1), static_cast<MML::Real>(5.0)}, {static_cast<MML::Real>(0.0), static_cast<MML::Real>(20.0)}};
		}

		void derivs(Real /*t*/, const Vector<Real>& y, Vector<Real>& dydt) const override {
			Real m1 = _params[0], m2 = _params[1];
			Real L1 = _params[2], L2 = _params[3];
			Real g = _params[4];

			Real th1 = y[0], th2 = y[1];
			Real w1 = y[2], w2 = y[3];
			Real dth = th1 - th2;

			Real c = std::cos(dth);
			Real s = std::sin(dth);

			// Denominators
			Real M = m1 + m2;
			// Avoid cancellation of m1 when the rods align and m2 is much larger.
			Real denominatorMass = m1 + m2 * s * s;
			Real d1 = L1 * denominatorMass;
			Real d2 = L2 * denominatorMass;

			// Numerators
			Real n1 = -m2 * L1 * w1 * w1 * s * c + m2 * g * std::sin(th2) * c - m2 * L2 * w2 * w2 * s - M * g * std::sin(th1);

			Real n2 = m2 * L2 * w2 * w2 * s * c + M * (g * std::sin(th1) * c + L1 * w1 * w1 * s - g * std::sin(th2));

			dydt[0] = w1;
			dydt[1] = w2;
			dydt[2] = n1 / d1;
			dydt[3] = n2 / d2;
		}

		void jacobian(Real t, const Vector<Real>& y, Matrix<Real>& J) const override {
			const Real m1 = _params[0], m2 = _params[1];
			const Real L1 = _params[2], L2 = _params[3];
			const Real g = _params[4];
			const Real M = m1 + m2;
			const Real w1 = y[2], w2 = y[3];
			const Real c = std::cos(y[0] - y[1]), s = std::sin(y[0] - y[1]);
			const Real sin1 = std::sin(y[0]), cos1 = std::cos(y[0]);
			const Real sin2 = std::sin(y[1]), cos2 = std::cos(y[1]);
			const Real d1 = L1 * (m1 + m2 * s * s);
			const Real d2 = L2 * (m1 + m2 * s * s);
			Vector<Real> f(4);
			derivs(t, y, f);

			// Derivatives of the numerators n1, n2 in derivs by θ1 - θ2, less those of the denominators
			const Real slope1 = -m2 * L1 * w1 * w1 * (c * c - s * s) - m2 * g * sin2 * s - m2 * L2 * w2 * w2 * c
				- f[2] * L1 * 2 * m2 * s * c;
			const Real slope2 = m2 * L2 * w2 * w2 * (c * c - s * s) + M * (L1 * w1 * w1 * c - g * sin1 * s)
				- f[3] * L2 * 2 * m2 * s * c;

			J.resize(4, 4);
			for (int i = 0; i < 2; ++i)
				for (int j = 0; j < 4; ++j)
					J(i, j) = (j == i + 2) ? Real(1) : Real(0);
			J(2, 0) = (slope1 - M * g * cos1) / d1;
			J(2, 1) = (m2 * g * cos2 * c - slope1) / d1;
			J(2, 2) = -2 * m2 * L1 * w1 * s * c / d1;
			J(2, 3) = -2 * m2 * L2 * w2 * s / d1;
			J(3, 0) = (slope2 + M * g * cos1 * c) / d2;
			J(3, 1) = (-M * g * cos2 - slope2) / d2;
			J(3, 2) = 2 * M * L1 * w1 * s / d2;
			J(3, 3) = 2 * m2 * L2 * w2 * s * c / d2;
		}

		bool hasAnalyticalJacobian() const override { return true; }
		bool isDissipative() const override { return false; }  // Conservative
		
		Vector<Real> getDefaultInitialCondition() const override { 
			return Vector<Real>({0.5, 0.5, 0.0, 0.0}); // Small angles, at rest
		}

		int getNumInvariants() const override { return 1; }
		std::string getInvariantName(int i) const override {
			if (i != 0) throw IndexError("DoublePendulumSystem::getInvariantName - invariant index out of range");
			return "Energy";
		}
		Real computeInvariant(int i, const Vector<Real>& x) const override {
			if (i != 0) throw IndexError("DoublePendulumSystem::computeInvariant - invariant index out of range");
			return getEnergy(x);
		}

		/// @brief Total energy (should be conserved)
		Real getEnergy(const Vector<Real>& y) const {
			Real m1 = _params[0], m2 = _params[1];
			Real L1 = _params[2], L2 = _params[3];
			Real g = _params[4];

			Real th1 = y[0], th2 = y[1];
			Real w1 = y[2], w2 = y[3];

			// Kinetic energy
			Real T =
				MML::Real(0.5) * (m1 + m2) * L1 * L1 * w1 * w1 + MML::Real(0.5) * m2 * L2 * L2 * w2 * w2 + m2 * L1 * L2 * w1 * w2 * std::cos(th1 - th2);

			// Potential energy (reference at y = 0)
			Real V = -(m1 + m2) * g * L1 * std::cos(th1) - m2 * g * L2 * std::cos(th2);

			return T + V;
		}
	};

} // namespace MML::Systems
#endif // MML_CONTINUOUS_SYSTEMS_H
