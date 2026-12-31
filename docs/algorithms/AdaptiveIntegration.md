# Adaptive 2D/3D Integration

This document describes the adaptive integration algorithms for 2D and 3D integrals
that refine the domain where the error is.

## Overview

Adaptive integration methods subdivide the integration domain intelligently, concentrating
computational effort where the integrand is difficult (peaks, rapid changes) and using
fewer evaluations in smooth regions.

**Key Features:**
- 2D and 3D integration with an error estimate for each cell and each axis
- Tensor-product Gauss-Kronrod (GK15) error estimation
- Cells are halved only along the axes that cause the error
- Configurable tolerances, depth limits, and evaluation budgets

## API Reference

### Global accuracy, budgets and partial results

Refinement prioritizes the largest refinable cell error. Success requires the
sum of retained leaf errors to satisfy
`error <= max(tol_abs, tol_rel * abs(value))`; locally acceptable children alone
cannot establish success. The retained frontier is re-summed before approval.
Exhausted depth or evaluations, and cells that floating-point arithmetic cannot
improve, are explicit nonconvergence outcomes, not successful partial integrations.

Evaluation budgets are checked before work. A 2D cell costs 225 calls and a 3D
cell 3,375. Dividing a cell gives 2 parts for each axis that is halved, so 2 or 4
new cells in 2D and 2, 4 or 8 in 3D. Counts include discarded parent estimates.
If the next full replacement cannot fit, the previous complete-domain estimate
and error are retained with `ResourceLimitExceeded`. If even the root cannot fit,
there are no calls and no computed payload/estimate.

Both dimensions currently support only the GK15 tensor rule. Unsupported rule
selections raise `NotImplementedError`, rather than silently selecting GK15.
Finite nonnegative tolerances (at least one positive), nonnegative depth and a
positive evaluation budget are required. Reversed bounds change the sign of the
integral, as in 1D, and an empty extent gives zero.

For adaptive 1D Gauss-Kronrod, accumulated error includes an arithmetic floor.
Cells whose error is at that floor, or whose nodes would coincide with their ends
after another division, are kept as they are. If those cells alone exceed the
tolerance, the status is `ToleranceUnachievable`, and the value is the best that
the arithmetic allows: $1/\sqrt{x-1}$ on $[1,2]$ is accurate to about $10^{-7}$ in
double, while $1/\sqrt{x}$ on $[0,1]$ converges, since numbers are finer near zero.
A cancelling integral does not receive success merely because its individual cells
met local relative targets. These estimates still depend on sampled behavior and do not
certify arbitrary unsampled features.

### 2D Integration

```cpp
#include <MML.h>
using namespace MML::Integration;

// Simple API
auto result = IntegrateAdaptive2DDetailed(
    [](Real x, Real y) { return x * y; },  // Function to integrate
    0.0, 1.0,                               // x bounds [x1, x2]
    0.0, 1.0,                               // y bounds [y1, y2]
    1e-8                                    // Tolerance (optional, default 1e-8)
);

// Config-based API for full control
AdaptiveConfig2D config;
config.absoluteTolerance(1e-10)
      .relativeTolerance(1e-8)
      .maxDepth(20)
      .maxEvaluations(1000000);

auto result = IntegrateAdaptive2DDetailed(f, x1, x2, y1, y2, config);
```

### 3D Integration

```cpp
auto result = IntegrateAdaptive3DDetailed(
    [](Real x, Real y, Real z) { return x * y * z; },
    0.0, 1.0,     // x bounds
    0.0, 1.0,     // y bounds
    0.0, 1.0,     // z bounds
    1e-8          // Tolerance
);
```

### Result Structure

Both `AdaptiveResult2D` and `AdaptiveResult3D` contain:

| Field | Type | Description |
|-------|------|-------------|
| `value` | Real | Integral estimate (sum over all cells) |
| `error_estimate` | Real | Accumulated error bound from all cells |
| `function_evaluations` | int | Total number of function evaluations |
| `cells_subdivided` | int | Number of cells divided |
| `max_depth_reached` | int | Maximum subdivision depth reached |
| `converged` | bool | True if total error < requested tolerance |

## Algorithm Details

### Refinement

The algorithm proceeds as follows:

1. **Initial cell**: Apply the tensor-product GK15 rule to the entire domain
2. **Global check**: Stop if the errors of all cells together meet the tolerance
3. **Divide**: Otherwise halve the cell with the largest error along every axis whose
   part of the error is at least a tenth of the largest one, and apply the rule to
   the new cells
4. **Repeat** from step 2

An integrand that is difficult along one axis only, such as $\cos(y)/\sqrt{x}$, is
therefore refined along that axis only. This picture shows a difficult corner:

```
    ┌─────────────────────────────┐
    │                             │
    │    Largest error:           │
    │    divide first             │
    │                             │
    ├──────────────┬──────────────┤
    │    ┌────┬───┐│              │
    │    │ ✓  │ ✓ ││              │
    │    ├────┼───┤│      ✓       │
    │    │ ✓  │ ✓ ││              │
    │    └────┴───┘│              │
    ├──────────────┼──────────────┤
    │              │              │
    │      ✓       │      ✓       │
    │              │              │
    └──────────────┴──────────────┘
```

### Tensor-Product GK15 Error Estimation

For 2D cells, we use full tensor-product Gauss-Kronrod quadrature:

- **15×15 = 225** evaluations per cell (GK15 on each axis)
- **Kronrod estimate**: Uses all 225 points with GK15 weights
- **Gauss estimate**: Uses embedded G7 nodes (7×7 = 49 points)
- **Error of an axis**: the change when only that axis uses the Gauss weights
- **Error of the cell**: the sum over the axes, or |Kronrod - Gauss| if that is larger

For 3D cells:
- **15×15×15 = 3375** evaluations per cell
- **Error**: the same, with three axes

### Tolerance

Only the whole integral has a tolerance, `max(tol_abs, tol_rel * |value|)`. It is
compared with the sum of the errors of all cells.

## Examples

### Example 1: Basic Polynomial

```cpp
#include <MML.h>
using namespace MML::Integration;

int main() {
    // ∬ x*y dx dy over [0,1]² = 0.25
    auto f = [](Real x, Real y) { return x * y; };
    
    auto result = IntegrateAdaptive2DDetailed(f, 0.0, 1.0, 0.0, 1.0, 1e-10);
    
    std::cout << "Integral: " << result.value << "\n";           // 0.25
    std::cout << "Error: " << result.error_estimate << "\n";     // ~1e-15
    std::cout << "Evals: " << result.function_evaluations << "\n";
    std::cout << "Converged: " << result.converged << "\n";      // true
    
    return 0;
}
```

### Example 2: Peak Function (Adaptive Advantage)

```cpp
// Sharp Gaussian peak at (0.5, 0.5)
auto peak = [](Real x, Real y) {
    Real dx = x - 0.5;
    Real dy = y - 0.5;
    return std::exp(-100.0 * (dx*dx + dy*dy));
};

auto result = IntegrateAdaptive2DDetailed(peak, 0.0, 1.0, 0.0, 1.0, 1e-6);

// Adaptive concentrates evaluations near the peak
std::cout << "Cells subdivided: " << result.cells_subdivided << "\n";
std::cout << "Max depth: " << result.max_depth_reached << "\n";
```

For localized functions, adaptive integration typically uses **10-100x fewer** 
evaluations than uniform grids while achieving the same accuracy.

### Example 3: Divergence Theorem Verification

```cpp
// Verify ∭ ∇·F dV = ∬ F·n dS for F = (x, y, z)
// ∇·F = 3, so ∭ 3 dV over unit cube = 3

auto divergence = [](Real x, Real y, Real z) { return 3.0; };

auto result = IntegrateAdaptive3DDetailed(divergence, 
                                  0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 1e-8);

std::cout << "Volume integral of divergence: " << result.value << "\n";  // 3.0
// This equals the surface flux (verified analytically)
```

### Example 4: Sphere Volume

```cpp
// Volume of unit sphere = 4π/3 ≈ 4.189
auto sphere_indicator = [](Real x, Real y, Real z) {
    return (x*x + y*y + z*z <= 1.0) ? 1.0 : 0.0;
};

auto result = IntegrateAdaptive3DDetailed(sphere_indicator,
                                  -1.0, 1.0, -1.0, 1.0, -1.0, 1.0, 1e-3);

std::cout << "Sphere volume: " << result.value << "\n";  // ~4.189
```

Note: Discontinuous indicator functions are challenging and may require looser 
tolerances due to the discontinuity at the sphere boundary.

## When to Use Adaptive Integration

**Use adaptive integration when:**
- The integrand has localized features (peaks, near-singularities)
- Function evaluations are expensive and should be minimized
- You need reliable error estimates
- The domain is rectangular

**Consider alternatives when:**
- The integrand is very smooth (fixed-grid integration may suffice)
- Extreme precision is needed (may require custom subdivision strategies)
- The domain is non-rectangular (see variable-limit integration, future work)
- Very high dimensions (Monte Carlo methods scale better)

## Performance Characteristics

| Dimension | Evals/Cell | Smooth Function | Peaked Function |
|-----------|------------|-----------------|-----------------|
| 2D | 225 | 1-10 cells | 10-100+ cells |
| 3D | 3375 | 1-10 cells | 10-1000+ cells |

**Memory**: O(cells); there is no recursion

**Complexity**: O(n × cells) where n is evaluations per cell

## Known Limitations

1. **Rectangular domains only**: Current implementation requires rectangular 
   (2D) or box (3D) domains. Variable-limit integration is planned.

2. **Discontinuities**: Functions with sharp discontinuities may require 
   special handling or domain decomposition, unless the jump is parallel to an axis.

3. **3D evaluation cost**: Each 3D cell requires 3375 evaluations, which 
   can be expensive for deeply subdivided regions.

4. **Error underestimation**: While rare, the GK error estimate can 
   occasionally underestimate true error for pathological functions.

## References

1. Piessens, R., et al. (1983). *QUADPACK: A Subroutine Package for Automatic 
   Integration*. Springer-Verlag.

2. Press, W. H., et al. (2007). *Numerical Recipes: The Art of Scientific 
   Computing* (3rd ed.), Chapter 4.

3. Genz, A., & Malik, A. (1980). "Remarks on algorithm 006: An adaptive 
   algorithm for numerical integration over an N-dimensional rectangular 
   region". *Journal of Computational and Applied Mathematics*, 6(4), 295-302.

## See Also

- [GaussKronrod.h](../../../mml/core/Integration/GaussKronrod.h) - 1D Gauss-Kronrod implementation
- [Integration2DAdaptive.h](../../../mml/core/Integration/Integration2DAdaptive.h) - 2D implementation
- [Integration3DAdaptive.h](../../../mml/core/Integration/Integration3DAdaptive.h) - 3D implementation
