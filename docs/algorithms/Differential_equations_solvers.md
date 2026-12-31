# Differential Equations Solvers

Comprehensive toolkit for solving **Ordinary Differential Equations (ODEs)** - from simple Euler to sophisticated adaptive Runge-Kutta methods.

## Overview

**Solves**: First-order ODE systems of form **dy/dt = f(t, y)** where y ∈ ℝⁿ

**Architecture**:
- **Step Calculators**: Compute single step y(t+h) from y(t) - the numerical "engine"
- **Steppers**: Manage adaptive timestep control for accuracy/efficiency
- **Solvers**: Orchestrate integration from t₁ to t₂, collect results

**Design Philosophy**: Separation of concerns - swap calculators/steppers independently for different problems.

## Quick Reference

### Fixed-Step Methods (ODESystemFixedStepSolver)

Simple, predictable, fixed timestep h = (t₂-t₁)/numSteps

| Calculator | Order | Best For | Pros | Cons |
|-----------|-------|----------|------|------|
| **EulerStep** | 1 | Teaching, quick tests | Simple, fast | Very inaccurate, unstable |
| **Midpoint** | 2 | Low accuracy OK | Better than Euler | Still poor |
| **RungeKutta4 (RK4)** | 4 | Standard workhorse | Good balance | Fixed step only |
| **Velocity Verlet / Leapfrog** | 2 | Separable Hamiltonian systems | Symplectic, bounded energy error | Even-dimensional `[q, v]` state and position-only acceleration required |

**Use when**: Simple problems, predictable behavior, benchmarking, teaching

### Adaptive-Step Methods (ODESystemSolver<Stepper>)

Automatic timestep adjustment for accuracy vs efficiency

| Stepper | Order | Error Control | Best For | Performance |
|---------|-------|---------------|----------|-------------|
| **RK5_CashKarp** | 5 | Embedded 4th-order | General non-stiff | ⭐⭐⭐⭐ |
| **DormandPrince5** | 5 | Embedded 4th-order | Production code (non-stiff) | ⭐⭐⭐⭐⭐ |
| **DormandPrince8** | 8 | Embedded 7th-order | High precision needed | ⭐⭐⭐⭐ (slower) |

**Use when**: Accuracy critical, unknown behavior, production code, efficiency matters

### Special-Purpose

| Class | Purpose | Use Case |
|-------|---------|----------|
| **VelocityVerlet_StepCalculator** with **ODESystemFixedStepSolver** | Separable Hamiltonian dynamics | N-body simulations, molecular dynamics |

---

## Problem Classification

### Trajectory storage and resource limits

ODE and DAE trajectories share the existing Matrix budget of **100 million
elements per state matrix**, with no arbitrary per-axis cap. A one-component
state can therefore store more than 100,000 points; an n-component state is
bounded by the budget divided by n. DAE storage honors both differential and
algebraic matrices. The time vector is also bounded by the element budget, and
all counts must fit the supported integer index type. The initial condition is
a stored point, not an accepted integration step: 100,000 accepted steps require
100,001 points, which are permitted when they fit those budgets. High-dimensional
states can reach the element limit earlier. These storage limits are independent
of the attempted-step budget.

Containers expose `max_size()` and `reserveForPoint(index)`; the latter reserves
a prospective point without changing the saved size or step counters. Geometric
growth is capped at the element/index-derived limit. All trajectory arrays and capacity
metadata change transactionally, so failed growth preserves existing points.
Direct container operations and throwing solver APIs report `ResourceLimitError`
rather than silently dropping points or raising global allocation limits.

BE/BDF2 and ROS2 result APIs, adaptive dense-output config/Detailed APIs, ODE
event integration and all DAE drivers report `AlgorithmStatus::ResourceLimitExceeded`
with an explanatory message and the retained partial trajectory. DAE results also
set `DAEFailureReason::ResourceLimitExceeded`. This status is not numerical
instability and is not a successful completion. ROS2 counts accepted and rejected
attempts against `config.max_steps`; an exhausted attempt budget is reported
separately as `MaxIterationsExceeded`.

Adaptive Detailed integration under `ConvertToStatus` also retains valid saved
points on numerical and standard callback exceptions. When storage permits, a
partial result includes the last accepted integration endpoint even if it lies
between scheduled output times. Failed or rejected trial states are never
stored. A failure during initial RHS evaluation or automatic step estimation
retains the valid initial point; invalid inputs do not produce a trajectory.
Accepted/rejected decisions and function-evaluation counts are preserved, not
reset by conversion. Interrupted built-in trials retain every RHS callback,
including a throwing callback, and every rejection completed before the failure.
The unfinished trial is included in the separate attempted-step count, not
misclassified as an accepted or error-control-rejected step. Custom steppers
without partial-work instrumentation retain their completed-result contract.
`Propagate` still throws original numerical/callback exceptions. Resource limits
retain the existing config/Detailed status-and-partial behavior under either
exception policy; the scalar legacy overload still throws `ResourceLimitError`.
Always check status before using a result: the last saved timestamp, not
`getT2()` (the requested endpoint), identifies the reached trajectory bound.

Run `MML_DocsApp --trajectory-resources` for the checked, no-GUI counterpart in
[docs_demo_trajectory_resources.cpp](../../src/docs_demos/algorithms/docs_demo_trajectory_resources.cpp).

### Stiffness

**Non-Stiff**: Solution components vary on similar time scales
- **Example**: Simple harmonic oscillator, projectile motion
- **Use**: RK4, Dormand-Prince 5/8
- **Characteristic**: All eigenvalues of Jacobian have similar magnitude

**Stiff**: Solution components vary on vastly different time scales
- **Example**: Chemical reactions, electrical circuits with fast/slow dynamics
- **Use**: Backward Euler, BDF2, or ROS2 for stiff integration; see the
  [reference-backed stiff benchmark suite](Stiff_solver_benchmarks.md) for accuracy and work measurements
- **Characteristic**: Jacobian eigenvalues span many orders of magnitude
- **Problem**: Explicit methods need tiny h to maintain stability

#### Backward Euler and BDF2 Newton retries

ODE and DAE Backward Euler/BDF2 halve the requested step on Newton iteration-limit
failure, retrying from the last accepted state. Rejected trials never update the
trajectory or BDF2 history. The smaller step is retained; these methods do not
provide adaptive local-error control or regrow the step after recovery.
BDF2 uses the actual current and previous accepted step lengths, including a
clipped final step, with Backward Euler for bootstrap.

The Newton budget limits corrections, not residual checks. The residual after
the final permitted correction is checked before a retry is considered; a
linear problem that needs one correction can therefore succeed with
`max_newton_iter=1`. `newton_iterations` counts attempted corrections, while
`function_evaluations` also includes the final convergence check.

The configuration's `min_step_size` bounds retries. A final endpoint step may be
shorter, but cannot be halved below that floor after a failure. `max_steps` counts
both accepted and rejected attempts, including bootstrap. Exhaustion returns
`MaxIterationsExceeded`; Newton failure at the floor returns
`NumericalInstability`; an unrepresentable time increment returns `Stalled`.
Singular iteration matrices, non-finite states, and DAE constraint violations are
terminal failures, not triggers for repeated step halving.

Use the ODE configuration/detailed overloads or DAE result APIs to retain the last
accepted partial trajectory and inspect status, message, and work counters. The
legacy scalar-step ODE overloads still throw `ODESolverError` on terminal solver
failure because their return type has no status field. User callback exceptions
are not solver non-convergence: they propagate through non-detailed APIs, while
detailed ODE APIs honor `exception_policy` (convert to status or propagate).
The detailed exception policy now reaches callbacks rather than being intercepted
by an unconditional catch in the lower configuration overload.

#### Reusing implicit iteration matrices

ODE BE/BDF2 and the shared DAE Newton solver use a step-local simplified-Newton
LU factorization. DAE BE/BDF2/BDF4, adaptive BE, and Radau IIA all use this shared
policy. Back-substitutions reuse the factorization while residual contraction is
good. A fresh Jacobian and LU are computed when the residual reduction factor is
at least `Precision::NewtonRefreshRatio`, or the observed rate predicts that the
remaining Newton iterations cannot reach `newton_tol`. The tolerance is relative to the
terms of the implicit equation, so solutions of size 1e-9 or 1e9 are treated alike.

No LU is carried into another step, rejected retry, adaptive substep, or changed
BDF coefficient. Radau retains the full coupled stage matrix; freezing it during
Newton iteration does not discard stage coupling or replace the nonlinear
residual. Set `reuse_jacobian=false` in the solver configuration to request a
fresh matrix for every Newton correction instead.

The frozen-matrix DAE linearly-implicit trapezoid factors once for its predictor
and corrector. ROS2 likewise factors once for both stages; these stage methods
ignore the Newton-only `reuse_jacobian` switch. Result fields `lu_factorizations`
and `linear_solves` count successful factorizations and completed
back-substitutions, including rejected attempts and Newton refreshes. DAE
`jacobian_evaluations` counts assembled iteration-matrix evaluations (one Radau
evaluation assembles all three stages).

#### Shooting boundary conditions

Scalar shooting applies its positive `maxIter` limit to Brent refinement and
to each of the two bracketing searches (which retain their respective caps of
50 and 100 expansions). Its `iterations` field reports Brent refinement
iterations. The reported boundary residual is checked on the returned
trajectory: satisfying a shooting-parameter tolerance alone is not sufficient.
Convergence on the last permitted refinement is accepted, while an exhausted
budget with an unsatisfied boundary reports `MaxIterationsExceeded`.

ND shooting limits Newton corrections and checks the initial and final
parameter vectors, including when the correction budget is zero. Its
`iterations` counts attempted corrections, not an extra convergence-only pass.
Both shooting results keep `status`, `converged`, and `failureReason` aligned;
an unbracketable scalar boundary or a singular ND Jacobian is never `Success`.
Residuals not evaluated are `NoEstimate`, not an invented zero or maximum value.

#### Genuine RODAS4 for index-1 DAEs

`SolveDAERODAS4` implements the original Hairer-Wanner six-stage, L-stable
Rosenbrock **4(3)** pair for `x' = f(t,x,y), 0 = g(t,x,y)`. Include
`mml/algorithms/DAESolvers.h` or the focused `DAESolvers/DAERODAS4.h` header.
The coefficients are the `ROCOE`, `METH=1` tableau in
[Hairer's reference RODAS implementation](https://www.unige.ch/~hairer/prog/stiff/rodas.f),
also described in Hairer and Wanner, *Solving Ordinary Differential Equations II*,
Section IV.7. This is the original RODAS4, not the distinct RODAS4P variant.

For the constant singular mass matrix `M = diag(I,0)`, each stage uses
`M/(h*gamma) - J`, with `gamma = 1/4`. The history coupling is multiplied by
**M**, so algebraic rows do not receive differential history terms. All six
stages share one Jacobian and one LU per attempt; six back-substitutions are
performed per completed attempt (terminal stage failures can stop earlier),
with no Newton iteration or post-step nonlinear projection.
As with ROS2, `reuse_jacobian` and the Newton controls do not alter this tableau.
Explicit time dependence in both `f` and `g` is included through fixed-state
partial time derivatives. Second-order one-sided finite differences stay inside
the integration interval; an endpoint secant is used if fewer than three
representable times are available. Derivatives therefore have a finite-difference
accuracy floor at extremely tight tolerances.

The sixth stage is the difference between the fourth-order solution and its
third-order embedded companion. The driver controls the maximum componentwise
ratio `|k6_i| / (abs_tolerance + rel_tolerance * max(|old_i|, |new_i|))` over
**both differential and algebraic variables**. `step_size` is the initial
magnitude, while `min_step_size`, `max_step_size` and `step_safety` bound the
adaptive controller. Set equal minimum/maximum magnitudes to measure fixed-step
order, using tolerances loose enough to accept those steps.

A trial is saved only if its embedded error ratio is at most one **and** its
constraint norm is at most `constraint_tol`. Constraint rejection shrinks the
step without changing the last accepted state. At the minimum step, failed
error control returns `NumericalInstability` / `StepSizeUnderflow`, and failed
constraints return `NumericalInstability` / `ConstraintViolation`; neither is
forced through as a successful step. Singular/non-finite stages fail explicitly.
`max_steps` bounds accepted plus rejected attempts, with
`MaxIterationsExceeded` and the accepted partial trajectory on exhaustion.
The result's `last_error_norm` and `max_error_norm` expose completed trial error
ratios, including rejected trials; constraint diagnostics describe saved states.
Positive configuration magnitudes, decreasing-time trajectories, and clipped
endpoint steps follow the reverse-time contract below. Event integration is
currently provided by the separate Backward Euler event driver, not this API.

`SolveDAELinearlyImplicit` is a fixed-step, second-order frozen-matrix
trapezoid with a residual corrector. Its linear amplification
$(1+z/2)/(1-z/2)$ is A-stable but **not L-stable**; unresolved stiff decay can
oscillate rather than vanish. Its deprecated `SolveDAERODAS` alias still
selects this trapezoid, **not** the adaptive RODAS4 algorithm. See the
[DAE method contract](DAE_SOLVERS.md#bdf4-linearly-implicit-trapezoid-and-radau-iia) and
[Cookbook recipe 25.3](../COOKBOOK.md#253-compare-backward-euler-bdf2bdf4-radau-iia-and-rodas4)
for a runnable comparison.

#### Reverse-time integration

All ODE and DAE drivers accept either ordering of distinct finite endpoints.
Set the final time below the initial time to integrate backward. Step sizes,
minimum/maximum step bounds, and output intervals remain **positive magnitudes**;
the driver derives the sign from the endpoints. This applies to fixed-step RK,
adaptive RK/DP5/DOP853/Bulirsch-Stoer, ROS2, BE/BDF2, and all DAE methods.
The initial-step estimator probes in the requested direction.

Saved trajectory points stay in traversal order: backward runs have strictly
decreasing times. Adaptive `integrateAt` accepts strictly increasing or strictly
decreasing finite output times, but rejects duplicates and mixed order. Dense
output and scalar solution interpolation support descending times and exclude
unused storage. Parametric solution curves expose ascending parameter bounds
while preserving the physical-time orientation of the coordinates.

Event `Increasing`/`Decreasing` describes the sign change encountered **along the
integration path**, not the crossing as time increases. Thus a time-based event
that is Increasing forward is Decreasing backward. Events in a step are selected
in traversal order; stop, continue, and restart work in either direction, with
DAE algebraic consistency restored after restart. A root at the accepted endpoint
also triggers; a processed root is not immediately retriggered after restart.

Event functions are also checked inside each step, so a function that crosses zero
twice in a step gives both events. Two crossings much closer together than the step
can still be missed. The event tolerance is an accuracy of the *time*, whatever the
size of the event function. Events closer together than that are simultaneous: all
their handlers run before the integration restarts, and a `Stop` ends it. When
restarts pile up at one moment, as for a ball that comes to rest after infinitely
many bounces, the integration ends there with `AlgorithmStatus::Stalled`.

Newton retries halve the magnitude without changing direction. BDF2 uses signed
current and previous steps; their positive ratio determines its variable-step
coefficients. BDF4 uses fifth-order Radau IIA for its first three history
intervals and for a materially clipped final interval, since its constant-step
coefficients cannot be used on unequal steps. Both history and endpoint
accuracy therefore preserve fourth-order global convergence instead of
introducing a second-order Backward Euler starting/restart error.
Very short BDF4 intervals store only the bootstrap points actually reached.
Work budgets, failure statuses, partial trajectories, and positive step-size
statistics retain the same meaning in both directions.

A numerical forward/backward round trip is only approximate. In particular,
integrating a dissipative stiff problem backward may amplify perturbations
exponentially; reverse-time support is not a stability guarantee for that problem.

### System Structure

**General**: dy/dt = f(t, y)
- Use any method

**Separable Hamiltonian**: H(p,q) = T(p) + V(q), with q' = v and v' = a(t,q)
- **Use**: Velocity Verlet or its `Leapfrog_StepCalculator` compatibility name
- **Example**: Planetary orbits, molecular dynamics
- **Structure**: y = [q, v], with an even dimension and acceleration independent of velocity

**Second-Order**: d²y/dt² = f(t, y, dy/dt)
- **Convert to first-order**: y₁ = y, y₂ = dy/dt → dy₁/dt = y₂, dy₂/dt = f(t,y₁,y₂)
- Then use any first-order solver

---

## Mathematical Background

### Euler Method

**Simplest**: First-order Taylor expansion

**Formula**:
```
y_{n+1} = y_n + h·f(t_n, y_n)
```

**Error**: Local error ~ O(h²), global error ~ O(h)

**Stability**: Unstable for many problems (especially stiff), needs very small h

### Runge-Kutta Methods

**Idea**: Use **multiple evaluations** within interval to achieve higher order

**RK4** (Classic 4th-order):
```
k₁ = f(t_n, y_n)
k₂ = f(t_n + h/2, y_n + h·k₁/2)
k₃ = f(t_n + h/2, y_n + h·k₂/2)
k₄ = f(t_n + h, y_n + h·k₃)

y_{n+1} = y_n + (h/6)(k₁ + 2k₂ + 2k₃ + k₄)
```

**Error**: Local ~ O(h⁵), global ~ O(h⁴)

**Evaluations**: 4 per step

### Embedded RK Methods (Adaptive)

**Idea**: Compute **two estimates** (orders p and p-1) from same k evaluations
- **Higher-order** estimate used for solution
- **Lower-order** estimate used to estimate error
- **Adjust h** based on error estimate

**Cash-Karp RK5**:
- 5th-order solution
- 4th-order error estimate
- 6 function evaluations per step

**Dormand-Prince RK5(4)**:
- 5th-order solution
- 4th-order embedded error
- 7 function evaluations
- **FSAL property** (First Same As Last): k₁ of next step = k₇ of current step
- Most popular general-purpose ODE solver

**DOP853 RK8(5,3)**:
- 8th-order solution
- Blended 5th- and 3rd-order embedded error estimates
- 12 propagation evaluations after the initial derivative is known
- Not an FSAL method
- For high-precision requirements

### Step Size Control

**Goal**: Maintain error per step ~ ε (tolerance)

Adaptive steppers use a shared configurable PI controller. Accepted steps combine the current normalized error with the previous accepted error; rejected steps use the current error only. Safety and growth/shrink bounds prevent abrupt changes, while order-varying methods such as Bulirsch-Stoer supply the exponent for the accepted extrapolation level.

**Algorithm**:
```
1. Estimate local error: err = ||y_{high} - y_{low}||
2. Compute error ratio: r = ε / err
3. If r ≥ 1: Accept step
4. If r < 1: Reject step, reduce h
5. Compute next h:
    h_new = SAFETY × h × err^(-α) × previous_err^β
   
where α is selected for the method order and β supplies PI damping
```

**Safety factor**: Typically 0.9 to prevent oscillation

**Growth/shrink limits**: Prevent h from changing too rapidly

### Dense Output

`DormandPrince5_Stepper` uses Shampine's stage-based quartic continuous extension. This provides fourth-order dense output with $O(h^5)$ local interpolation error. Its four coefficient vectors are constructed from the seven Dormand-Prince stage derivatives when a step is accepted, so interpolation requires no additional derivative evaluations. Repeated queries only evaluate the cached polynomial.

`DormandPrince8_Stepper` implements DOP853's seventh-order continuous extension. It evaluates the endpoint derivative and three interpolation-only stages after an accepted step, then caches seven coefficient vectors. Repeated queries require no derivative evaluations.

`CashKarp_Stepper` and the Bulirsch-Stoer steppers compute an interior state with a shorter step from the start of the accepted step, because cubic interpolation cannot follow their long steps. Each output time inside a step therefore costs additional derivative evaluations, which `takeInterpolationEvaluations()` reports and the integrators add to their statistics. All interpolation paths preserve accepted-step endpoints exactly, support positive and negative steps, clamp out-of-range queries to the nearest endpoint, and are invalidated by a stepper reset.

### Symplectic Integrators

**For separable Hamiltonian systems with constant step size**: Preserve phase-space structure and keep energy error bounded.

**Velocity Verlet / synchronized kick-drift-kick Leapfrog**:
```
Split: y = [q, p]  (position, momentum)

v_{n+1/2} = v_n + (h/2)·a(q_n)     # Half kick
q_{n+1} = q_n + h·v_{n+1/2}         # Full drift
v_{n+1} = v_{n+1/2} + (h/2)·a(q_{n+1})  # Half kick
```

**Properties**:
- Time-reversible
- Symplectic (preserves phase space structure)
- Energy error bounded (doesn't grow)
- 2nd-order accuracy

Equivalently:
```
q_{n+1} = q_n + h·v_n + (h²/2)·a(q_n)
v_{n+1} = v_n + (h/2)·(a(q_n) + a(q_{n+1}))
```

---

## Classes and Functions

### IODESystem - Interface for ODE Systems

**Purpose**: Define dy/dt = f(t,y)

```cpp
class IODESystem {
public:
    virtual int getDim() const = 0;  // System dimension
    
    // Compute derivatives: dydt = f(t, y)
    virtual void derivs(Real t, const Vector<Real>& y, Vector<Real>& dydt) const = 0;
};
```

**Implementation Example**:
```cpp
class LorenzSystem : public IODESystem {
    Real sigma, rho, beta;
public:
    LorenzSystem(Real s, Real r, Real b) : sigma(s), rho(r), beta(b) {}
    
    int getDim() const override { return 3; }
    
    void derivs(Real t, const Vector<Real>& y, Vector<Real>& dydt) const override {
        dydt[0] = sigma * (y[1] - y[0]);
        dydt[1] = y[0] * (rho - y[2]) - y[1];
        dydt[2] = y[0] * y[1] - beta * y[2];
    }
};
```

---

### IODESystemStepCalculator - Interface for Step Calculators

**Purpose**: Single step computation

```cpp
class IODESystemStepCalculator {
public:
    virtual void calcStep(
        const IODESystem& sys,
        const Real t,                    // Current time
        const Vector<Real>& x_start,     // Current state
        const Vector<Real>& dxdt,        // Current derivatives
        const Real h,                    // Step size
        Vector<Real>& x_out,             // OUTPUT: New state
        Vector<Real>& x_err_out          // OUTPUT: Error estimate (if available)
    ) const = 0;

    // Same step, using work vectors owned by the caller. Optional to override;
    // the default calls calcStep().
    virtual void calcStepWithWorkspace(
        /* same parameters, then */
        std::vector<Vector<Real>>& workspace
    ) const;
};
```

`ODESystemFixedStepSolver` keeps one workspace per solution, so the built-in calculators do not
allocate memory on every step. A custom calculator only has to implement `calcStep()`.

---

### Step Calculators (Fixed-Step Methods)

#### EulerStep_Calculator

**Order**: 1  
**Evaluations**: 1 per step

```cpp
class EulerStep_Calculator : public IODESystemStepCalculator {
    void calcStep(...) const override {
        for (int i = 0; i < n; i++)
            x_out[i] = x_start[i] + h * dxdt[i];
    }
};
```

**Formula**: y_{n+1} = y_n + h·f(t_n, y_n)

**When to use**: Teaching, debugging, very simple problems  
**Accuracy**: Poor (O(h))  
**Stability**: Bad

#### Midpoint_StepCalculator

**Order**: 2  
**Evaluations**: 2 per step

```cpp
class Midpoint_StepCalculator : public IODESystemStepCalculator {
    void calcStep(...) const override {
        Vector<Real> x_mid(n);
        
        // Step to midpoint
        for (int i = 0; i < n; i++)
            x_mid[i] = x_start[i] + 0.5 * h * dxdt[i];
        
        // Evaluate at midpoint, use for full step
        sys.derivs(t + 0.5*h, x_mid, x_out);
    }
};
```

**Formula**: 
```
y_mid = y_n + (h/2)·f(t_n, y_n)
y_{n+1} = y_n + h·f(t_n + h/2, y_mid)
```

**When to use**: Simple problems, better than Euler  
**Accuracy**: O(h²)

#### RungeKutta4_StepCalculator (RK4)

**Order**: 4 (classic workhorse!)  
**Evaluations**: 4 per step

```cpp
class RungeKutta4_StepCalculator : public IODESystemStepCalculator {
    void calcStep(...) const override {
        Vector<Real> k1, k2, k3, k4, x_temp;
        
        k1 = dxdt;
        
        // k2 at t + h/2
        x_temp = x_start + (h/2)*k1;
        sys.derivs(t + h/2, x_temp, k2);
        
        // k3 at t + h/2
        x_temp = x_start + (h/2)*k2;
        sys.derivs(t + h/2, x_temp, k3);
        
        // k4 at t + h
        x_temp = x_start + h*k3;
        sys.derivs(t + h, x_temp, k4);
        
        // Weighted combination
        x_out = x_start + (h/6)*(k1 + 2*k2 + 2*k3 + k4);
    }
};
```

**Formula**:
```
k₁ = f(t, y)
k₂ = f(t + h/2, y + h·k₁/2)
k₃ = f(t + h/2, y + h·k₂/2)
k₄ = f(t + h, y + h·k₃)
y_{n+1} = y_n + (h/6)(k₁ + 2k₂ + 2k₃ + k₄)
```

**When to use**: General-purpose fixed-step, standard method  
**Accuracy**: O(h⁴) - excellent for fixed step  
**Stability**: Good for non-stiff

#### VelocityVerlet_StepCalculator

**Order**: 2  
**Evaluations**: 2 per step  
**For**: Systems `q' = v`, `v' = a(t,q)` with an even-dimensional `[q, v]` state

**Formula**:
```
q_{n+1} = q_n + h·v_n + (h²/2)·a_n
v_{n+1} = v_n + (h/2)·(a_n + a_{n+1})
```

**Properties**:
- Symplectic
- Bounded energy error for autonomous separable Hamiltonian systems
- Time-reversible
- Throws `ODESolverError` for an odd system dimension

**When to use**: Molecular dynamics, planetary motion, Hamiltonian mechanics

**Unsupported**: Velocity-dependent acceleration `a(t,q,v)`. The generic `IODESystem`
interface cannot detect this dependency, so callers must honor the method contract.

#### Leapfrog_StepCalculator

Compatibility name for `VelocityVerlet_StepCalculator`. It invokes the same implementation
and returns synchronized full-step positions and velocities; it is not a distinct
staggered-state Leapfrog method.

```cpp
VelocityVerlet_StepCalculator verlet; // Canonical name
Leapfrog_StepCalculator leapfrog;     // Compatibility name, same algorithm
```

**When to use**: Same contract and behavior as Velocity Verlet

---

### Adaptive Step Calculators (Embedded Methods)

#### RK5_CashKarp_Calculator

**Order**: 5(4) embedded pair  
**Evaluations**: 6 per step

**Butcher Tableau**: Cash-Karp coefficients

```cpp
class RK5_CashKarp_Calculator : public IODESystemStepCalculator {
    void calcStep(...) const override {
        // Compute 6 intermediate k values
        // 5th-order solution: weighted combination
        // 4th-order solution: different weights
        // Error = ||5th - 4th||
    }
};
```

**When to use**: Good general-purpose adaptive method  
**Properties**:
- Robust error control
- Efficient
- Not FSAL (need 6 evals even if step rejected)

#### DormandPrince5_StepCalculator

**Order**: 5(4) embedded pair  
**Evaluations**: 7 per step (but FSAL → effectively 6)

```cpp
class DormandPrince5_StepCalculator : public IODESystemStepCalculator {
    void calcStep(...) const override {
        // Compute 7 intermediate k values
        // FSAL property: k₇ becomes k₁ of next step
        // 5th-order solution for y_{n+1}
        // 4th-order for error estimate
    }
};
```

**FSAL** (First Same As Last):
- Last evaluation k₇ of current step = k₁ of next step
- Saves 1 function evaluation per step
- **Most efficient general-purpose method**

**When to use**: **DEFAULT CHOICE** for non-stiff problems  
**Industry standard**: MATLAB ode45, SciPy solve_ivp default

#### DormandPrince8_StepCalculator

**Order**: 8(7) embedded pair  
**Evaluations**: 13 per step

```cpp
class DormandPrince8_StepCalculator : public IODESystemStepCalculator {
    void calcStep(...) const override {
        // 13 intermediate k values
        // 8th-order solution
        // 7th-order error estimate
    }
};
```

**When to use**: High-precision requirements (ε < 10⁻⁸)  
**Trade-off**: More evaluations per step, but can use larger h

---

### Steppers (Adaptive Control Wrappers)

Adaptive DP5, Cash-Karp, DOP853 and both Bulirsch-Stoer step-sequence variants
perform mandatory finite-safety checks on initial state/derivative data, RHS
evaluation states and results, candidates, positive error scales, normalized
error estimates, controller proposals and computed dense-output data. Nonfinite
arithmetic fails immediately with `ODESolverError`; it is not treated as zero
error, accepted, or retried with a smaller step. Detailed integration converts
this to `NumericalInstability` under `ConvertToStatus` and propagates it under
`Propagate`. These acceptance-safety checks remain active when
`check_finite=false` and also apply to direct stepper and legacy integration
entry points. The shared RK stage engine applies the same finite evaluation
checks when used by fixed-step RK calculators.

Embedded RK error scaling retains the initial-state magnitude, Euler-predicted
increment and safety floor, and enlarges that denominator when the trial
endpoint has greater magnitude. This matters when both the initial value and
initial derivative are zero but higher-order forcing produces a nonzero
solution: the trial value supplies the missing scale instead of dividing
roundoff by the tiny floor and falsely exhausting the step size. DP5, Cash-Karp
and DOP853 share this rule. Both Bulirsch-Stoer variants already include their
trial endpoint in their error scale. Candidate and scale finiteness remain
mandatory; this does not suppress real error estimates or loosen the requested
tolerance.

Adaptive work counters count executed RHS callbacks, including callbacks that
throw or return invalid data. `StepResult::funcEvals` excludes the initial
derivative supplied by the caller and includes retries, endpoint derivatives
and dense-output setup. `getLastFunctionEvaluations()` preserves that work when
a built-in stepper throws before returning a `StepResult`. Interpolation of an
already prepared built-in dense-output step executes no additional callbacks.

`StepResult::attemptedSteps` counts actual trials, including internal retries;
`rejectedSteps()` reports all rejected trials in that returned result. A
Bulirsch-Stoer extrapolation tableau is one trial, not one trial per column.
`getLastAttemptedSteps()` and `getLastRejectedSteps()` retain started trials
and completed error-control rejections even if a built-in stepper throws.
`SolutionStatistics::attemptedSteps` and `ODEAdaptiveResult::attempted_steps`
also include an unfinished trial on failure. Accepted/rejected counters describe
completed decisions, so their sum can be smaller on an interrupted solve.
`max_steps` limits actual trials inside built-in RK retry loops, not just calls
that eventually return an accepted step. Exhaustion returns
`MaxIterationsExceeded` and the retained trajectory. Dense-output, prescribed-time
and event integrations include internal rejections in their trajectory counters.
Event restarts retain earlier work and count the restart derivative and estimator
probes without resetting the solve's statistics.

```cpp
int calls = 0;
ODESystemFromStdFunc growth(1, [&](Real, const Vector<Real>& state, Vector<Real>& rhs) {
    ++calls;
    rhs[0] = 10 * state[0];
});
ODEAdaptiveConfig config;
config.integrator.initial_step_size = Real(0.1);
auto result = ODEAdaptiveIntegrateDetailed(growth, Vector<Real>{1}, 0, 1, config);
std::cout << result.attempted_steps << " attempts, " << result.rejected_steps
          << " rejected, " << result.total_func_evals << " RHS calls\n";
```

Run `MML_DocsApp --ode-attempts` for the checked counterpart in
[docs_demo_ode_solvers.cpp](../../src/docs_demos/algorithms/docs_demo_ode_solvers.cpp),
including the one-trial budget case. DP5 still performs six new RHS calls per trial; the
driver's supplied initial derivative is counted only when actually evaluated.

Integrator statistics and both Detailed evaluation fields include the initial
RHS call, both automatic-startup probes when requested, all accepted/rejected
trial work, and incomplete built-in trials on failure. Counts reset for each
integration or standalone `estimateInitialStep` operation. Custom steppers
retain their returned `funcEvals` contract; implementations deriving from
`IAdaptiveStepper` can use protected `TrackEvaluations`, `BeginAttempt`,
`RejectAttempt`, and `FinishStep` to retain partial work on exceptions as well.
Legacy custom results default to one attempted trial; custom steppers with
internal retries must return their actual `attemptedSteps`. The original system object is still supplied to custom
stepper constructors.

Counter exhaustion stops before an uncountable built-in callback with
`ResourceLimitError` / `ResourceLimitExceeded`. Negative custom work counts
are invalid, and declared work that would overflow the cumulative counter
fails as a resource limit rather than wrapping the diagnostic fields.

With `ODEIntegratorConfig`, `max_step_size` is a positive magnitude (positive
infinity means unbounded). It caps the initial trial, the automatic estimator's
Euler probe, and every subsequent attempt after controller growth or rejection,
in either integration direction. A bound below `min_step_size` is invalid.
The recorded maximum accepted step reflects the actual capped steps. The scalar
legacy and `integrateAt` overloads have no configured maximum and remain unbounded
apart from their existing endpoint/target clipping. Mandatory checks do not
change the stepper formulas or certify integration error.

For all adaptive integrators, `output_interval=0` stores the initial condition
and each accepted integration endpoint, excluding rejected trials. This honors
the documented default; it no longer silently substitutes a 100-interval grid.
A positive interval requests an origin-anchored fixed grid, with the exact
requested final endpoint included once even when the interval does not divide
the duration. Negative or nonfinite output intervals fail explicitly.
Output timestamps must advance strictly in the integration direction. If a
fixed-grid sample cannot advance the representable clock, integration fails
with `ODESolverError` / converted `NumericalInstability`; it does not duplicate
timestamps, skip samples, or silently coalesce the grid. `integrateAt` likewise
uses exact requested timestamps rather than absolute-epsilon clock comparisons,
including at very small absolute times. Attempted and accepted steps must both
advance representable time without passing the endpoint or current target.

#### Bulirsch-Stoer extrapolation and order

`BulirschStoer_Stepper` uses modified-midpoint counts
`{2,4,6,8,10,12,14,16,18}`. `BulirschStoerRational_Stepper` retains its historical
name but also uses **polynomial** extrapolation, with counts
`{2,4,6,8,12,16,24,32,48}`.

Each new extrapolation column starts from its own midpoint estimate and
accumulates every Neville correction, extrapolating in the **squared substep
size** to zero (Numerical Recipes, modified midpoint and polynomial
extrapolation). With `m` midpoint estimates the formal method order is `2*m`.
Both variants allow nine estimates, so `order()` reports the **maximum 18**,
not the order selected on every accepted step. The first possible acceptance
uses two estimates and has formal order four. The controller continues to
use the last-correction exponent for the selected column.

```cpp
ODESystem growth(1, [](Real, const Vector<Real>& y, Vector<Real>& rhs) { rhs[0] = y[0]; });
BulirschStoer_Stepper stepper(growth);
Vector<Real> state{1}, derivative{1};
const auto result = stepper.doStep(0, state, derivative, Real(0.5), 1);
std::cout << std::setprecision(std::numeric_limits<Real>::max_digits10);
std::cout << state[0] << ' ' << stepper.order() << '\n';
```

This prints approximately `1.648600260416667 18`. The deliberately loose
tolerance selects the first two midpoint estimates,
`Y2 = 1.640625` and `Y4 = 1.6466064453125`; the accepted value is
`Y4 + (Y4-Y2)/3`, not `Y2 + (Y4-Y2)/3`. This checks the discrete arithmetic,
not a guarantee that a loose tolerance achieves high absolute accuracy.
Formal order requires sufficient smoothness; error estimates are not
rigorous global-error bounds, and roundoff can limit refinement.
The float regressions use larger growth steps to resolve all nine columns
and bounded polynomial forcing for the order checks, rather than measuring
slopes from growth errors below single-precision roundoff. The order bounds
are unchanged. Rejected trials preserve the supplied state and derivative,
the cached final derivative, and the interpolant from the last accepted step.

Runnable counterpart:
[`Docs_Demo_BulirschStoerExtrapolation`](../../src/docs_demos/algorithms/docs_demo_ode_solvers.cpp),
available through `MML_DocsApp --bulirsch-extrapolation`. It checks both variants.

#### StepperBase

**Abstract base** for adaptive steppers

```cpp
class StepperBase {
protected:
    const IODESystem& _sys;
    Real& _t;              // Reference to solver's time
    Vector<Real>& _x;      // Reference to solver's state
    Vector<Real>& _dxdt;   // Reference to solver's derivatives
    
    Real _hDone;           // Actual step taken
    Real _hNext;           // Recommended next step
    
public:
    virtual void doStep(Real htry, Real eps) = 0;
};
```

**Responsibilities**:
- Call step calculator
- Check error
- Accept/reject step
- Adjust timestep

#### RK5_CashKarp_Stepper

```cpp
class RK5_CashKarp_Stepper : public StepperBase {
    RK5_CashKarp_Calculator _stepCalc;
    
public:
    void doStep(Real htry, Real eps) override {
        while (true) {
            _stepCalc.calcStep(_sys, _t, _x, _dxdt, htry, _xout, _xerr);
            
            Real errmax = max_i(|xerr[i]| / scale[i]) / eps;
            
            if (errmax <= 1.0) {
                // ACCEPT
                _hDone = htry;
                _hNext = SAFETY * htry * pow(errmax, PGROW);
                _x = _xout;
                _t += htry;
                return;
            }
            
            // REJECT - retry with smaller step
            htry = SAFETY * htry * pow(errmax, PSHRNK);
        }
    }
};
```

**Constants**:
- SAFETY = 0.9 (prevent oscillation)
- PGROW = -0.2 (exponent for growth)
- PSHRNK = -0.25 (exponent for shrinkage)

---

### Solvers

#### ODESystemFixedStepSolver

**For**: Fixed timestep integration

```cpp
class ODESystemFixedStepSolver {
    const IODESystem& _sys;
    const IODESystemStepCalculator& _stepCalc;
    
public:
    ODESystemSolution integrate(
        const Vector<Real>& initCond,
        Real t1, Real t2,
        int numSteps);
};
```

**Algorithm**:
```
h = (t2 - t1) / numSteps
for k = 1 to numSteps:
    stepCalc.calcStep(sys, t, x, dxdt, h, x_out, x_err)
    t += h
    x = x_out
    store (t, x) in solution
```

**Returns**: `ODESystemSolution` with exactly numSteps+1 points

#### ODESystemSolver<Stepper>

**For**: Adaptive timestep integration

```cpp
template<class Stepper>
class ODESystemSolver {
    const IODESystem& _sys;
    Stepper _stepper;
    
    Real _curr_t;
    Vector<Real> _curr_x;
    Vector<Real> _curr_dxdt;
    
public:
    ODESystemSolution integrate(
        const Vector<Real>& initCond,
        Real t1, Real t2,
        Real minSaveInterval,  // Minimum spacing between saved points
        Real eps,              // Error tolerance
        Real h1,               // Initial step size
        Real hmin = 0);        // Minimum allowed step
};
```

**Algorithm**:
```
t = t1, x = initCond
while (t < t2):
    stepper.doStep(htry, eps)
    if (t - lastSave >= minSaveInterval):
        store (t, x) in solution
    htry = stepper.hNext()
```

**Features**:
- Automatic error control
- Dense output (interpolated points at regular intervals)
- Step rejection for accuracy
- Efficient (large steps when possible)

**Typical usage**:
```cpp
LorenzSystem sys(10.0, 28.0, 8.0/3.0);
ODESystemSolver<RK5_CashKarp_Stepper> solver(sys);

Vector<Real> y0 = {1.0, 1.0, 1.0};
Real t1 = 0.0, t2 = 50.0;
Real minSave = 0.01;  // Save every 0.01 units
Real eps = 1e-6;      // 10^-6 accuracy
Real h1 = 0.01;       // Initial step

auto sol = solver.integrate(y0, t1, t2, minSave, eps, h1);
```

#### Velocity Verlet with ODESystemFixedStepSolver

Compose the canonical calculator with the general fixed-step solver:

```cpp
VelocityVerlet_StepCalculator verlet;
ODESystemFixedStepSolver solver(system, verlet);
ODESystemSolution solution = solver.integrate(initialState, t1, t2, numSteps);
```

`Leapfrog_StepCalculator` remains available as a compatibility name for the same calculator.

---

## Solution Output

### ODESystemSolution

```cpp
class ODESystemSolution {
public:
    Vector<Real> _xval;     // Time points (length: nSave)
    MatrixNM<Real> _yval;   // Solution (nSave × dim)
    
    Real t1() const;        // Start time
    Real t2() const;        // End time
    int dim() const;        // System dimension
    int numSavedSteps() const;  // Number of saved points
    
    void fillValues(int step, Real t, const Vector<Real>& y);
};
```

**Access**:
```cpp
Real t_i = sol._xval[i];
Real y_j_at_i = sol._yval[i][j];  // Component j at time i
```

---

## Examples

### Example 1: Simple Harmonic Oscillator (Fixed RK4)

```cpp
#include <mml/algorithms/ODESystemSolver.h>
#include <mml/algorithms/ODEStepCalculators.h>

// d²x/dt² = -ω²x  →  dy/dt = [v, -ω²y]
class SHO : public IODESystem {
    Real omega;
public:
    SHO(Real w) : omega(w) {}
    int getDim() const override { return 2; }
    
    void derivs(Real t, const Vector<Real>& y, Vector<Real>& dydt) const override {
        dydt[0] = y[1];              // dx/dt = v
        dydt[1] = -omega*omega*y[0]; // dv/dt = -ω²x
    }
};

void Example1() {
    SHO sys(1.0);  // ω = 1
    RungeKutta4_StepCalculator rk4;
    ODESystemFixedStepSolver solver(sys, rk4);
    
    Vector<Real> y0 = {1.0, 0.0};  // x=1, v=0
    auto sol = solver.integrate(y0, 0.0, 10.0, 1000);
    
    // Exact: x(t) = cos(t), v(t) = -sin(t)
    for (int i = 0; i < sol.numSavedSteps(); ++i) {
        Real t = sol._xval[i];
        Real x = sol._yval[i][0];
        Real x_exact = std::cos(t);
        Real error = std::abs(x - x_exact);
        
        if (i % 100 == 0)
            std::cout << "t=" << t << ", x=" << x << ", error=" << error << "\n";
    }
}
```

### Example 2: Lorenz System (Adaptive Dormand-Prince)

Chaotic system - needs adaptive stepping!

```cpp
class LorenzSystem : public IODESystem {
    Real sigma, rho, beta;
public:
    LorenzSystem(Real s, Real r, Real b) : sigma(s), rho(r), beta(b) {}
    int getDim() const override { return 3; }
    
    void derivs(Real t, const Vector<Real>& y, Vector<Real>& dydt) const override {
        dydt[0] = sigma * (y[1] - y[0]);
        dydt[1] = y[0] * (rho - y[2]) - y[1];
        dydt[2] = y[0] * y[1] - beta * y[2];
    }
};

void Example2() {
    LorenzSystem sys(10.0, 28.0, 8.0/3.0);  // Classic parameters
    ODESystemSolver<RK5_CashKarp_Stepper> solver(sys);
    
    Vector<Real> y0 = {1.0, 1.0, 1.0};
    Real t1 = 0.0, t2 = 50.0;
    Real minSave = 0.01;  // Dense output every 0.01
    Real eps = 1e-6;      // High accuracy
    Real h1 = 0.01;
    
    auto sol = solver.integrate(y0, t1, t2, minSave, eps, h1);
    
    std::cout << "Solved in " << sol.numSavedSteps() << " saved steps\n";
    
    // Visualize (write to file for plotting)
    std::ofstream out("lorenz.mml");
    for (int i = 0; i < sol.numSavedSteps(); ++i) {
        out << sol._xval[i] << " "
            << sol._yval[i][0] << " "
            << sol._yval[i][1] << " "
            << sol._yval[i][2] << "\n";
    }
}
```

### Example 3: Comparison of Methods

Same problem, different solvers:

```cpp
void Example3() {
    SHO sys(2.0);  // ω = 2
    Vector<Real> y0 = {1.0, 0.0};
    Real t1 = 0.0, t2 = 5.0;
    
    // Method 1: Euler (terrible)
    {
        EulerStep_Calculator euler;
        ODESystemFixedStepSolver solver(sys, euler);
        auto sol = solver.integrate(y0, t1, t2, 1000);
        std::cout << "Euler final x: " << sol._yval[1000][0] << " (exact: " << std::cos(2*5) << ")\n";
    }
    
    // Method 2: RK4 (good)
    {
        RungeKutta4_StepCalculator rk4;
        ODESystemFixedStepSolver solver(sys, rk4);
        auto sol = solver.integrate(y0, t1, t2, 100);  // 10× fewer steps!
        std::cout << "RK4 final x: " << sol._yval[100][0] << " (exact: " << std::cos(2*5) << ")\n";
    }
    
    // Method 3: Adaptive (best)
    {
        ODESystemSolver<RK5_CashKarp_Stepper> solver(sys);
        auto sol = solver.integrate(y0, t1, t2, 0.05, 1e-8, 0.1);
        int last = sol.numSavedSteps() - 1;
        std::cout << "Adaptive final x: " << sol._yval[last][0] << " (exact: " << std::cos(2*5) << ")\n";
        std::cout << "Used " << sol.numSavedSteps() << " saved points\n";
    }
}
```

### Example 4: Planetary Motion (Velocity Verlet)

Two-body problem - energy conservation critical!

```cpp
class TwoBodyProblem : public IODESystem {
    Real G, M;  // Gravitational constant, central mass
public:
    TwoBodyProblem(Real g, Real m) : G(g), M(m) {}
    int getDim() const override { return 4; }  // [x, y, vx, vy]
    
    void derivs(Real t, const Vector<Real>& y, Vector<Real>& dydt) const override {
        Real x = y[0], y_pos = y[1];
        Real vx = y[2], vy = y[3];
        
        Real r = std::sqrt(x*x + y_pos*y_pos);
        Real r3 = r*r*r;
        
        dydt[0] = vx;
        dydt[1] = vy;
        dydt[2] = -G*M*x / r3;  // ax
        dydt[3] = -G*M*y_pos / r3;  // ay
    }
};

void Example4() {
    TwoBodyProblem sys(1.0, 1.0);  // G=1, M=1
    
    // Circular orbit: v = sqrt(GM/r)
    Real r0 = 1.0;
    Real v0 = std::sqrt(1.0 / r0);
    Vector<Real> y0 = {r0, 0.0, 0.0, v0};
    
    // Use Velocity Verlet for bounded long-time energy error
    VelocityVerlet_StepCalculator verlet;
    ODESystemFixedStepSolver solver(sys, verlet);
    
    Real T = 2 * Constants::PI;  // One orbital period
    auto sol = solver.integrate(y0, 0.0, 10*T, 10000);
    
    // Check energy conservation
    for (int i = 0; i < sol.numSavedSteps(); i += 1000) {
        Real x = sol._yval[i][0], y = sol._yval[i][1];
        Real vx = sol._yval[i][2], vy = sol._yval[i][3];
        
        Real KE = 0.5 * (vx*vx + vy*vy);
        Real PE = -1.0 / std::sqrt(x*x + y*y);
        Real E = KE + PE;
        
        std::cout << "t=" << sol._xval[i] << ", E=" << E << "\n";
    }
    // Energy should be constant (E = -0.5 for circular orbit at r=1)
}
```

### Example 5: Stiff Problem (Chemical Kinetics)

Robertson's problem - classic stiff ODE

```cpp
class RobertsonProblem : public IODESystem {
public:
    int getDim() const override { return 3; }
    
    void derivs(Real t, const Vector<Real>& y, Vector<Real>& dydt) const override {
        // dy1/dt = -0.04*y1 + 1e4*y2*y3
        // dy2/dt = 0.04*y1 - 1e4*y2*y3 - 3e7*y2^2
        // dy3/dt = 3e7*y2^2
        
        dydt[0] = -0.04*y[0] + 1e4*y[1]*y[2];
        dydt[1] = 0.04*y[0] - 1e4*y[1]*y[2] - 3e7*y[1]*y[1];
        dydt[2] = 3e7*y[1]*y[1];
    }
};

void Example5() {
    RobertsonProblem sys;
    Vector<Real> y0 = {1.0, 0.0, 0.0};
    
    // Stiff! Need small steps even with adaptive method
    ODESystemSolver<RK5_CashKarp_Stepper> solver(sys);
    
    Real eps = 1e-4;  // Looser tolerance for stiff problem
    Real h1 = 1e-6;   // Very small initial step
    Real hmin = 1e-10; // Allow tiny steps
    
    auto sol = solver.integrate(y0, 0.0, 1e5, 1.0, eps, h1, hmin);
    
    std::cout << "Solved stiff problem in " << sol.numSavedSteps() << " steps\n";
    
    // Check conservation: y1 + y2 + y3 = 1
    int last = sol.numSavedSteps() - 1;
    Real sum = sol._yval[last][0] + sol._yval[last][1] + sol._yval[last][2];
    std::cout << "Conservation check: sum = " << sum << " (should be 1.0)\n";
}
```

### Example 6: High Precision (Dormand-Prince 8)

When you need 10+ digits:

```cpp
void Example6() {
    SHO sys(1.0);
    Vector<Real> y0 = {1.0, 0.0};
    
    ODESystemSolver<DormandPrince8_Stepper> solver(sys);
    
    Real eps = 1e-12;  // Very tight tolerance
    auto sol = solver.integrate(y0, 0.0, 10.0, 0.1, eps, 0.01);
    
    // Check final accuracy
    int last = sol.numSavedSteps() - 1;
    Real t_final = sol._xval[last];
    Real x_computed = sol._yval[last][0];
    Real x_exact = std::cos(t_final);
    
    std::cout << std::setprecision(15);
    std::cout << "Computed: " << x_computed << "\n";
    std::cout << "Exact:    " << x_exact << "\n";
    std::cout << "Error:    " << std::abs(x_computed - x_exact) << "\n";
    // Typical: error ~ 1e-12
}
```

---

## Integration with Other Modules

### With TestBeds

**Predefined systems** for testing:

```cpp
namespace TestBeds {
    class LorenzSystemODE : public IODESystem { /* ... */ };
    class DoublePendulum : public IODESystem { /* ... */ };
    class VanDerPolOscillator : public IODESystem { /* ... */ };
}

// Usage:
TestBeds::LorenzSystemODE sys(10.0, 28.0, 8.0/3.0);
ODESystemSolver<RK5_CashKarp_Stepper> solver(sys);
// ...
```

### With Visualizers

**Export solutions** for plotting:

```cpp
// Visualizer namespace provides helpers
Visualizer::VisualizeODESysSolAsMultiFunc(
    sol, 
    "Lorenz System Components vs Time", 
    "lorenz_components.mml");

Visualizer::VisualizeODESysSolAsParamCurve3(
    sol,
    "Lorenz Attractor 3D",
    "lorenz_attractor_3d.mml");
```

**Output format**: Space-separated text files for gnuplot, Python, etc.

---

## Best Practices

### Choosing a Method

**Decision Tree**:

```
Is your problem separable Hamiltonian with a position-only force?
├─ YES → Use Velocity Verlet (Leapfrog compatibility name is equivalent)
└─ NO → Continue

Do you know the problem is non-stiff?
├─ YES → Use Dormand-Prince 5 (adaptive)
└─ UNSURE → Try DP5, monitor step sizes

Do you need very high precision (< 10⁻⁸)?
├─ YES → Use Dormand-Prince 8
└─ NO → Dormand-Prince 5 is fine

Is computational cost critical?
├─ YES → Use RK4 fixed-step (if accuracy acceptable)
└─ NO → Use adaptive (safer)

Is problem known to be stiff?
└─ Use small timesteps, looser tolerance
   (Better: use implicit methods when available)
```

### Error Tolerance Selection

**Rule of Thumb**:
```
For relative tolerance ε:
  Expect accuracy ~ ε × ||y||

ε = 1e-3:  3 significant digits
ε = 1e-6:  6 significant digits
ε = 1e-9:  9 significant digits
```

**Trade-offs**:
- Smaller ε → More steps, higher cost
- Larger ε → Faster, less accurate

### Initial Step Size

**Good heuristics**:
```cpp
Real h1 = 0.01 * (t2 - t1);  // 1% of integration interval

// Or estimate from derivative:
Vector<Real> dydt(n);
sys.derivs(t1, y0, dydt);
Real scale = maxnorm(y0);  // or 1.0 if y0 small
Real deriv_scale = maxnorm(dydt);
Real h1 = eps * scale / deriv_scale;
```

**Note**: Adaptive methods adjust automatically, so initial h1 not critical

### Monitoring Warnings

**Watch for**:
```cpp
// If many step rejections:
if (num_steps_taken >> expected_steps)
    std::cerr << "Warning: Many step rejections - problem may be stiff!\n";

// If hitting minimum step size:
if (h < hmin)
    std::cerr << "Warning: Hit minimum step size - may lose accuracy!\n";

// Non-finite values:
if (std::isnan(y) || std::isinf(y))
    throw ODESolverError("Non-finite value detected");
```

### Common Pitfalls

❌ **Pitfall 1**: Using Euler for production
```cpp
// DON'T:
EulerStep_Calculator euler;
solver(sys, euler).integrate(...);  // Terrible accuracy!

// DO:
RungeKutta4_StepCalculator rk4;  // At minimum
// Or better: adaptive DP5
```

❌ **Pitfall 2**: Wrong method for problem type
```cpp
// DON'T (Hamiltonian system):
ODESystemSolver<RK5_CashKarp_Stepper> solver(planetary_system);
// Energy will drift!

// DO:
VelocityVerlet_StepCalculator verlet;
ODESystemFixedStepSolver solver(planetary_system, verlet);
// Symplectic method with bounded long-time energy error
```

❌ **Pitfall 3**: Too tight tolerance
```cpp
// DON'T:
Real eps = 1e-15;  // Beyond machine precision!
solver.integrate(..., eps, ...);

// DO:
Real eps = 1e-10;  // Reasonable for double precision
```

❌ **Pitfall 4**: Not converting second-order equations
```cpp
// DON'T: Try to solve d²y/dt² = f(y) directly

// DO: Convert to first-order system:
// y₁ = y, y₂ = dy/dt
// dy₁/dt = y₂
// dy₂/dt = f(y₁)
```

✅ **Best Practice Pattern**:
```cpp
// 1. Define system clearly
class MySystem : public IODESystem {
    // ...
};

// 2. Choose appropriate method
MySystem sys(...);
ODESystemSolver<DormandPrince5_Stepper> solver(sys);  // Default choice

// 3. Set reasonable parameters
Real eps = 1e-6;      // 6-digit accuracy
Real h1 = 0.01;       // Initial step
Real minSave = 0.01;  // Dense output

// 4. Integrate
auto sol = solver.integrate(y0, t1, t2, minSave, eps, h1);

// 5. Validate
if (sol.numSavedSteps() == 0)
    throw std::runtime_error("Integration failed!");

// 6. Check conservation laws if applicable
// (energy, momentum, etc.)
```

---

## Performance Considerations

### Computational Cost

| Method | Evals/Step | Order | Cost for ε accuracy |
|--------|-----------|-------|---------------------|
| Euler | 1 | 1 | O((t₂-t₁)/ε) |
| RK4 | 4 | 4 | O((t₂-t₁)/ε^(1/4)) |
| DP5 | 6* | 5 | O((t₂-t₁)/ε^(1/5)) |
| DP8 | 13 | 8 | O((t₂-t₁)/ε^(1/8)) |

*FSAL: effectively 6 after first step

**Example**: For ε = 10⁻⁶, interval [0,10]
- Euler: ~10⁷ function evaluations
- RK4: ~40,000 evaluations
- DP5 adaptive: ~6,000 evaluations
- DP8 adaptive: ~2,000 evaluations (but 13 evals/step)

**Conclusion**: DP5 often optimal balance

### When to Use Fixed vs Adaptive

**Fixed-step (RK4)**:
- Simple, predictable problems
- Separable Hamiltonian systems (with Velocity Verlet)
- Real-time applications (predictable timing)
- Benchmarking
- Teaching

**Adaptive (DP5/DP8)**:
- Unknown behavior
- Accuracy critical
- Efficiency matters
- Stiff regions possible
- Production code

### Function Evaluation Optimization

**Most cost** is in `sys.derivs()` calls - optimize there!

```cpp
// Slow:
void derivs(Real t, const Vector<Real>& y, Vector<Real>& dydt) const {
    Real expensive = compute_expensive_thing(y);  // Called for EACH component!
    dydt[0] = expensive * y[1];
    dydt[1] = expensive * y[0];
}

// Fast:
void derivs(Real t, const Vector<Real>& y, Vector<Real>& dydt) const {
    Real expensive = compute_expensive_thing(y);  // Called ONCE
    dydt[0] = expensive * y[1];
    dydt[1] = expensive * y[0];
}
```

---

## Advanced Topics

### Dense Output

**Problem**: Adaptive methods produce **irregular** time points

**Solution**: Interpolation for dense output at regular intervals

**Implementation**: `minSaveInterval` parameter
```cpp
solver.integrate(y0, 0, 10, 
                 0.01,  // Save every 0.01 (dense output)
                 1e-6, 0.01);
```

**How it works**: 
- Solver takes adaptive steps (irregular)
- Whenever t - t_lastSave > minSaveInterval, interpolate and save
- Result: Regular output grid for visualization/post-processing

### Discontinuous Right-Hand Side

**Problem**: Discontinuities in f(t,y) (collisions, switches)

**Example**: Bouncing ball (velocity reverses at ground)

**Solution**: 
1. Detect event (y = 0)
2. Stop integration at event
3. Modify state (velocity reversal)
4. Restart integration

```cpp
// Detect ground collision
if (y[0] <= 0 && v[1] < 0) {
    y[1] = -0.9 * y[1];  // Coefficient of restitution 0.9
}
```

### Jacobian for Stiff Problems

**Stiff solvers** (Backward Euler, BDF2, and ROS2) need a Jacobian:

**J_ij = ∂f_i/∂y_j**

**Can provide** as additional interface:
```cpp
class StiffSystem : public IODESystem {
    void jacobian(Real t, const Vector<Real>& y, MatrixNM<Real>& J) const {
        // Compute ∂f/∂y
    }
};
```

Use `IODESystemWithJacobian` for these methods; see the Newton-retry contract
above and the [stiff benchmark measurements](Stiff_solver_benchmarks.md).

---

## Summary

### Method Quick Reference

**For Separable Hamiltonian Systems**:
- Velocity Verlet, also exposed under the Leapfrog compatibility name

**For General Non-Stiff**:
- **First choice**: Dormand-Prince 5 (adaptive)
- High precision: Dormand-Prince 8
- Simple/teaching: RK4 fixed-step

**For Stiff Systems**:
- Small steps with DP5
- Prefer Backward Euler, BDF2, or ROS2; compare accuracy and work for the problem

### Key Takeaways

1. ✅ **Separate concerns**: Calculator (math) vs Stepper (control) vs Solver (orchestration)
2. ✅ **Adaptive >> Fixed** for most production code
3. ✅ **DP5 is industry standard** for non-stiff ODEs
4. ✅ **Symplectic methods preserve structure** (Hamiltonian systems)
5. ✅ **Error tolerance**: ε ~ 10⁻⁶ good default
6. ✅ **Watch for stiffness**: Many rejected steps = problem is stiff
7. ✅ **Validate**: Check conservation laws, compare with known solutions

### References

- **Numerical Recipes** (Press et al.): Chapter 16 - Integration of ODEs
- **Hairer, Nørsett, Wanner**: *Solving Ordinary Differential Equations I* (Non-Stiff)
- **Hairer, Wanner**: *Solving Ordinary Differential Equations II* (Stiff)
- **Dormand & Prince (1980)**: Original DP5(4) paper
- **Cash & Karp (1990)**: RK5(4) embedded method

---

## Runnable Examples

Working code examples are available in `src/docs_demos/docs_demo_ode_solvers.cpp`:

### IODESystem Interface
- `Docs_Demo_IODESystem_Interface()` - Creating custom ODE systems

### ODESystem Creation Patterns
- `Docs_Demo_ODESystem_Creation()` - Different ways to define ODE systems

### Step Calculators
- `Docs_Demo_Step_Calculators()` - Euler, RK4, and Velocity Verlet comparison

### Adaptive Integration
- `Docs_Demo_Adaptive_Integrators()` - Cash-Karp, Dormand-Prince 5/8

### Compact Solver Interface
- `Docs_Demo_Compact_Solver_Interface()` - Compact Cash-Karp solver API

### Solution Post-Processing
- `Docs_Demo_ODESystemSolution_Basics()` - Accessing solution data
- `Docs_Demo_ODESystemSolution_Interpolation()` - Interpolating between saved points
- `Docs_Demo_ODESystemSolution_ParametricCurve()` - Converting to parametric curves

### Physics Examples
- `Docs_Demo_Physics_SHO()` - Simple harmonic oscillator
- `Docs_Demo_Physics_Damped_Oscillator()` - Damped harmonic oscillator
- `Docs_Demo_Physics_Lorenz()` - Lorenz attractor (chaotic system)
- `Docs_Demo_Physics_Predator_Prey()` - Lotka-Volterra equations

### Classic Demo
- `Docs_Demo_ODE_solvers_RungeKutta_4th_order()` - RK4 and adaptive solver comparison

---

**Part of MinimalMathLibrary** - `mml/algorithms/ODESystem*.h`
