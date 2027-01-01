<div align="center">

# 🔢 MML 2.1 — Minimal Math Library

### **The Complete C++ Numerical Computing Toolkit**

*100,000+ lines of numerical computing • one `#include` • cross-platform visualization included*

[![Ubuntu](https://github.com/zvanjak/MML/workflows/Ubuntu/badge.svg)](https://github.com/zvanjak/MML/actions?query=workflow%3AUbuntu)
[![Windows](https://github.com/zvanjak/MML/workflows/Windows/badge.svg)](https://github.com/zvanjak/MML/actions?query=workflow%3AWindows)
[![macOS](https://github.com/zvanjak/MML/workflows/macOS/badge.svg)](https://github.com/zvanjak/MML/actions?query=workflow%3AmacOS)
[![C++20](https://img.shields.io/badge/C%2B%2B-20-blue.svg)](https://isocpp.org/std/the-standard)
[![Single Header](https://img.shields.io/badge/single--header-100K%20LOC-orange.svg)](mml/single_header/MML.h)
[![Tests](https://img.shields.io/badge/assertions-647152%20passing-brightgreen.svg)](tests/)
[![License](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE.md)
[![Website](https://img.shields.io/badge/website-minimal--math--library.org-blueviolet.svg)](https://minimal-math-library.org)

**🚀 Just `#include <MML.h>` and compute** — vectors, matrices & tensors; dense & sparse linear algebra; ODE & DAE solvers; derivation and integration; optimization and Fourier algorithms; computational geometry and more.

[Official Website](https://minimal-math-library.org) • [Quick Start](#-quick-start) • [Installation](#installation-options) • [What's Inside](#-whats-inside) • [New in 2.1](#-new-in-21) • [Serialization](#-serialization--persistence) • [Visualization](#-visualization-suite) • [Docs](#-documentation)

</div>

---

<div align="center">

### 📊 MML 2.1 by the Numbers

| | | |
|:--:|:--:|:--:|
| **100,000+** | **321** | **647,152** |
| lines of numerical code | modular headers | assertions (5,749 cases in 298 files) |
| **5** | **3** | **0** |
| implementation layers | platforms (Win/Linux/Mac) | external dependencies |

*One `MML.h` single header (100K lines) — or include only what you need.*

</div>

---

## 🎯 What is MML?

MML is a **comprehensive, single-header C++ numerical computing toolkit**. With one `#include <MML.h>` you get an entire computational stack — from vectors and matrices to **tensor and field calculus**, from **dense and sparse** linear algebra to **stiff DAE solvers**, from adaptive integration to **Fourier and spectral analysis**, from **computational geometry** to **cross-platform visualization**. Optional manifold geometry, function-space collocation, and other specialized facilities live in the `mml_ext` subpackage of **MML-Packages**, not in the core single header.

<table>
<tr>
<td width="50%">

### The Problem

Most C++ math libraries require complex build systems, multiple linked libraries, platform-specific configuration, and steep learning curves — often wasting hours on setup (or precious AI tokens today) before writing actual code . 
And when you need to *see* your results, you reach for a second toolchain entirely.

</td>
<td width="50%">

### The MML Solution

```cpp
#include <MML.h>
// That's it. Start computing.
```

- ✅ **100K lines** in a single header, pure C++20
- ✅ Zero dependencies; Windows, Linux, Mac
- ✅ **647,152 assertions** across 5,749 test cases validate every algorithm
- ✅ Visualization & persistence **built in**

</td>
</tr>
</table>

You can also use MML piece-wise by including only selected headers from the `mml/` directory.

---

## 🏛️ Design Philosophy

<table>
<tr>
<td align="center" width="25%">

### 🎯 Completeness

An **entire numerical stack** — 100K lines spanning five layers — behind one intuitive, header-only API.

</td>
<td align="center" width="25%">

### 🔬 Correctness

**647,152 assertions** across 5,749 test cases validate against analytical solutions.

</td>
<td align="center" width="25%">

### 📊 Visualization

**Cross-platform viewers** (WPF/Qt/FLTK) for functions, surfaces, fields, curves, and particle systems — launched from code.

</td>
<td align="center" width="25%">

### 💾 Persistence

A **persistence framework** — durable `.mmlj`/`.mmlb` object round-trips plus rich data loading and export.

</td>
</tr>
</table>

### Flagship Example: Verify Gauss's Divergence Theorem

Gauss's divergence theorem connects a field's behavior inside a volume with the flux through its boundary:

$$
\iiint_V (\nabla \cdot F)\,dV = \iint_{\partial V} F \cdot \hat{n}\,dS
$$

For the unit cube and $F(x,y,z)=(x^2,y^2,z^2)$, the divergence is $2x+2y+2z$, so the exact volume integral is $3$. MML computes the divergence numerically, integrates it over the cube, independently computes the surface flux, and compares the two results.

📄 *[View full source](src/code_examples/readme00_fundamental_theorems.cpp)*

```cpp
// Verify ∫∫∫(∇·F)dV = ∮∮(F·n̂)dS over a unit cube, F(x,y,z) = (x², y², z²)
VectorFunction<3> F([](const VectorN<Real, 3>& p) {
    return VectorN<Real, 3>{ p[0]*p[0], p[1]*p[1], p[2]*p[2] };
});

// Divergence computed NUMERICALLY — MML calculates ∇·F automatically
ScalarFunctionFromStdFunc<3> divF([&F](const VectorN<Real, 3>& p) {
    return VectorFieldOperations::DivCart<3>(F, p);
});

auto y_lo = [](Real){ return 0.0; };  auto y_hi = [](Real){ return 1.0; };
auto z_lo = [](Real,Real){ return 0.0; };  auto z_hi = [](Real,Real){ return 1.0; };
Real volIntegral = Integrate3D(divF, GAUSS10, 0, 1, y_lo, y_hi, z_lo, z_hi);

Cube3D unitCube(1.0, Point3Cartesian(0.5, 0.5, 0.5));
Real surfIntegral = SurfaceIntegration::SurfaceIntegral(F, unitCube, 1e-8);

std::cout << "Volume:  " << volIntegral  << "\n";   // 3
std::cout << "Surface: " << surfIntegral << "\n";   // 3
std::cout << "Error:   " << std::abs(volIntegral - surfIntegral) << "\n"; // ~1e-14 ✓
```

---

## 🚀 Quick Start

### Installation options

**Option 1 — Single header**
```bash
curl -O https://raw.githubusercontent.com/zvanjak/MML/master/mml/single_header/MML.h
# then:  #include <MML.h>
```

**Option 2 — CMake FetchContent**
```cmake
include(FetchContent)
FetchContent_Declare(
    minimalmathlib
    GIT_REPOSITORY https://github.com/zvanjak/MML.git
    GIT_TAG        master  # or pin a release tag
)
set(MML_BUILD_DEVELOPMENT_TARGETS OFF CACHE BOOL "" FORCE)  # library only: no tests, demos or examples
FetchContent_MakeAvailable(minimalmathlib)

target_link_libraries(my_app PRIVATE minimalmathlib::minimalmathlib)
```

**Option 3 — Full repository build**
```bash
git clone https://github.com/zvanjak/MML.git
cd MML
cmake -B build -DCMAKE_BUILD_TYPE=Release -DMML_REAL_TYPE=double
cmake --build build --config Release
```

> **Precision:** CMake builds default to `MML_REAL_TYPE=float`; pass `double` (as above) or `long_double` to change it.
> When you only include the headers, `Real` is `double` unless you define `MML_USE_FLOAT` or `MML_USE_LONG_DOUBLE`
> (single-header users pick `MML.h`, `MML_float.h` or `MML_long_double.h`).

Full repository clones include prebuilt visualizers under `tools/visualizers` for Windows,
Linux, and macOS, so the visualization examples can run without a separate visualizer install.
This clone-mode bundle is in addition to the standalone visualizer release archives. The bundled
visualizer binaries are licensed separately from MML core; see
[`tools/visualizers/LICENSE.md`](tools/visualizers/LICENSE.md). The macOS visualizer apps are large
and add roughly 1 GB to the checkout.


**Option 4 — vcpkg overlay port**
```powershell
git clone https://github.com/zvanjak/MML.git
vcpkg install minimalmathlib --overlay-ports=MML\ports
```

Then use the exported CMake target:
```cmake
find_package(minimalmathlib CONFIG REQUIRED)
target_link_libraries(my_app PRIVATE minimalmathlib::minimalmathlib)
```

The current overlay port is repository-local and uses the checked-out source tree. The port is not yet in the official vcpkg registry.

**Option 5 — VS Code:** `Git: Clone` the repo, install recommended extensions (C/C++, CMake Tools), then `CMake: Configure` and build.

### First Program

```cpp
#include <MML.h>
using namespace MML;

int main() {
    Matrix<Real> A{3, 3, { 4,  1,  2,
                           1, -5, -3,
                          -1,  1,  6}};
    Vector<Real> b{1, 4, -3};

    LUSolver<Real> solver(A);
    Vector<Real> x = solver.Solve(b);

    std::cout << "Solution: " << x << std::endl;
    std::cout << "Residual: " << (A * x - b).NormL2() << std::endl;
    std::cout << "Determinant: " << solver.det() << std::endl;

    auto eigenResult = EigenSolver::Solve(A);
    std::cout << "Eigenvalues:" << std::endl;
    for (const auto& eigenvalue : eigenResult.eigenvalues)
        std::cout << "  " << eigenvalue << std::endl;

    return 0;
}
/* Expected OUTPUT:
Solution: [   0.5378151261,   -0.4957983193,   -0.3277310924]
Residual: 1.11022e-16
Determinant: -119
Eigenvalues:
  4.89372 + 0.953022i
  4.89372 - 0.953022i
  -4.78744 + 0i
*/
```

```bash
g++ -std=c++20 -O3 myprogram.cpp -o myprogram
```

**Where next?** Two documents take you from here:
[**Fundamentals**](docs/Fundamentals.md) — the five ideas behind every MML API (precision builds, concepts, the function-interface hierarchy, Config + Result, library-wide contracts)
[**Cookbook**](docs/COOKBOOK.md) — task-oriented recipes (solve a linear system, find all roots, ...), every one backed by compiled, runnable code in `src/docs_demos/`

---

## 🧩 What's Inside

```
┌──────────────────────────────────────────────────────────────────────────────┐
│                          MML.h  (single header, 100K LOC)                     │
├──────────────────────────────────────────────────────────────────────────────┤
│  mml/                                                                         │
│  ├── base/        Vectors, Matrices, Sparse Matrices, Tensors, Functions,     │
│  │                Interpolation, Polynomials, Quaternions, Geometry, Random   │
│  ├── core/        Derivation, Integration, Dense & Sparse Solvers, Fields,    │
│  │                Coord Transforms, Metric Tensors, Curves, Surfaces, Bases   │
│  ├── algorithms/  ODE & DAE Solvers, Root Finding, Optimization, Eigen,       │
│  │                Fourier, Curve Fitting, Computational Geometry, Statistics  │
│  ├── systems/     Dynamical Systems, Attractors, Lyapunov, Bifurcation        │
│  ├── interfaces/  Abstract interfaces for functions, systems, tensors         │
│  └── tools/       Visualization, Serialization framework, Data loading        │
└──────────────────────────────────────────────────────────────────────────────┘
```

The public API follows five implementation layers. Abstract contracts in `mml/interfaces/` support all five rather than forming a separate feature layer.

The main tables below describe **MML core**. Facilities extracted into the
**`mml_ext` subpackage of [MML-Packages](https://github.com/zvanjak/MML-Packages)**
are listed separately at the end of their former layer. They are **not included
in `MML.h` or the core `mml/` tree**. To keep using them, link `MML::Ext` and change the include
prefix from `mml/` to `mml_ext/`; namespaces and APIs are unchanged, and core has no forwarding headers.

### 🧱 Base Layer — Mathematical Foundations

| Facility | What it provides |
|----------|------------------|
| [**Vectors**](docs/base/Vectors.md) | Dynamic and fixed-size vectors plus coordinate-vector types |
| [**Matrices**](docs/base/Matrices.md) | Dynamic and fixed-size matrices plus specialized symmetric, tridiagonal, and band storage |
| [**Sparse matrices**](docs/base/SparseMatrices.md) | COO, CSR, and CSC storage for large sparse problems |
| [**Tensors**](docs/base/Tensors.md) | Rank 2-5 tensors, covariant/contravariant indices, contractions, and tensor arithmetic |
| [**Functions**](docs/base/Functions.md) | Real, scalar, vector, and parametric function objects |
| [**Interpolation**](docs/base/Interpolated_functions.md) | Linear, polynomial, spline, Akima, Hermite, barycentric, and rational interpolation |
| [**Polynomials & scalar structures**](docs/base/Polynoms.md) · [**Intervals**](docs/base/Intervals.md) | Generic polynomials, Chebyshev approximation, intervals, special functions, and Richardson extrapolation |
| [**Geometry 2D & 3D**](docs/base/Geometry.md) | 2D/3D primitives and bodies, bounding volumes, and spherical geometry |
| [**Quaternions**](docs/base/Quaternions.md) | Quaternion types and rotations |
| [**Random & quasi-random sequences**](docs/base/Random.md) | Pseudorandom generators, distributions, and low-discrepancy sampling |

**Moved from Base to MML-Packages → `mml_ext` (optional, not MML core):**

| Facility | What moved |
|----------|------------|
| **Discrete algebra** | Finite groups and actions, permutations, modular arithmetic, finite fields, exact polynomials, and representations |
| **Lie groups & rigid motions** | SO(2), SO(3), SE(2), SE(3), and their typed point/tangent bridges; the umbrella header is now `mml_ext/base/LieGroups_base.h` |
| **Typed geometry & exterior algebra** | Coordinate-frame tags, typed points, rank-1 tensors, tangent vectors, covectors, differential forms, and Hodge operations |
| **Exact/discrete arithmetic** | Combinatorics, number theory, and rational numbers |
| **Graph data structures** | Adjacency-list graphs, vertex payloads, edge weights, graph factories, and matrix conversions |

Numerical polynomials, rational **interpolation**, quaternions, higher-rank tensors,
checked-integer helpers (`ExactInteger.h`), integer factorials, and generic field-matrix
algorithms remain in MML core.

### ⚙️ Core Layer — Operations on Mathematical Objects

| Facility | What it provides |
|----------|------------------|
| [**Numerical derivation**](docs/core/Derivation.md) | First through third derivatives, gradients, Jacobians, Hessians, automatic differentiation, and O(h) to O(h⁸) stencils |
| [**AD geometry & fields**](docs/core/Automatic_differentiation.md) | Opt-in scalar-generic curves, surfaces, metrics, and fields; automatic derivatives used by existing geometry and vector-calculus operations |
| [**Numerical integration**](docs/core/Integration.md) · [**Multidimensional**](docs/core/Multidim_integration.md) | Newton-Cotes, Romberg, Gaussian and adaptive quadrature, improper integrals, 2D/3D integration, Monte Carlo, and parallel variants |
| [**Dense linear solvers**](docs/core/Linear_equations_solvers.md) | LU, QR, SVD, Cholesky, and dense linear-system diagnostics |
| [**Sparse solvers**](docs/algorithms/SparseSolvers.md) | CG, BiCGSTAB, GMRES, and preconditioners for sparse systems |
| [**Fields**](docs/core/Fields.md) · [**Field operations**](docs/core/Field_operations.md) | Scalar/vector/tensor fields; gradient, divergence, curl, Laplacian, and common physical field models |
| [**Coordinates**](docs/core/Coordinate_transformations.md) · [**Metrics**](docs/core/Metric_tensor.md) | Coordinate transformations, metric tensor fields, Christoffel symbols (analytic for built-in metrics), curvature tensors, and covariant derivatives |
| [**Curves & surfaces**](docs/core/Curves_and_surfaces.md) | Parametric geometry, predefined shapes, tangent frames, curvature, and surface operations |
| [**Orthogonal bases**](docs/core/OrthogonalBases.md) | Legendre, Chebyshev, Hermite, and Laguerre bases with quadrature and spectral support |
| [**Complex analysis**](docs/core/ComplexAnalysis.md) | Complex functions, derivatives, contour integration, winding numbers, residues, and argument-principle tools |

**Moved from Core to MML-Packages → `mml_ext` (optional, not MML core):**

| Facility | What moved |
|----------|------------|
| **Discrete algebra algorithms** | Finite-group and group-action algorithms, exact polynomial arithmetic, representations, and algebra law checks |
| **Vector spaces** | Bases, subspaces, dual and inner-product spaces, affine spaces, and linear maps |
| **Function spaces** | Finite function spaces, trial spaces, linear operators, projection/interpolation, collocation, and dense 1D BVP machinery |
| **Coordinate-aware differential geometry** | Typed coordinate maps, charts/atlases, generalized frames, induced metrics, metric adapters, typed field operations, and differential-form integration |

Classical curve/surface geometry, AD curve/surface/metric/field adapters, orthogonal
bases, legacy coordinate transformations, `MetricTensorField`, and scalar/vector
calculus remain in MML core.

### 🧠 Algorithms Layer — Problem Solvers & Analysis

| Facility | What it provides |
|----------|------------------|
| [**Matrix analysis**](docs/algorithms/MatrixAnalysisContracts.md) · [**Eigensolvers**](docs/algorithms/Eigen_solvers.md) | Matrix properties and decompositions, symmetric/general eigensystems, and linear-system diagnostics |
| [**Root finding**](docs/algorithms/Root_finding.md) | Bracketing, Bisection, Brent, Newton, Ridders, polynomial/complex roots, all-real-roots isolation, and nonlinear systems |
| [**ODE solvers**](docs/algorithms/Differential_equations_solvers.md) | Fixed/adaptive explicit methods, stiff solvers (Backward Euler, BDF2, ROS2), boundary-value shooting, event detection, and reverse-time integration |
| [**DAE solvers**](docs/algorithms/DAE_SOLVERS.md) | Backward Euler, BDF2/BDF4, Radau IIA, adaptive RODAS4, linearly-implicit trapezoid, and event detection for index-1 systems |
| [**Optimization**](docs/algorithms/Optimization.md) | One-dimensional and multidimensional optimization, Nelder-Mead, Powell, quasi-Newton, and constrained nonlinear methods |
| [**Fourier & spectral algorithms**](docs/algorithms/Fourier.md) | FFT/real FFT, DCT, spectra, convolution, filtering, and windowing |
| [**Approximation & curve fitting**](docs/algorithms/Approximation_and_curve_fitting.md) | Adaptive Chebyshev approximation, linear/nonlinear least squares, weighted and full-covariance generalized fitting, and regularization |
| [**Computational geometry**](docs/algorithms/CompGeometry.md) | Convex hulls, Delaunay triangulation, Voronoi diagrams, KD-trees, polygon operations, and robust predicates |
| [**Statistics**](docs/algorithms/Statistics.md) | Continuous/discrete distributions, descriptive and robust statistics, histograms, correlation, and sampling |
| [**Function analysis**](docs/algorithms/Function_analyzer.md) | Roots, extrema, inflection points, continuity, monotonicity, and scalar/vector field analysis |
| [**Path integration**](docs/algorithms/Path_integration.md)  · [**Surface integration**](docs/algorithms/SurfaceIntegration.md) | Line/surface/volume integrals and flux calculations |
| [**Classical differential geometry**](docs/algorithms/Differential_geometry.md) | Curve curvature and torsion, Frenet-Serret frames, and Cartesian surface geometry |

**Moved from Algorithms to MML-Packages → `mml_ext` (optional, not MML core):**

| Facility | What moved |
|----------|------------|
| **Graph algorithms & analytics** | Traversals, shortest paths, connectivity, DAG analysis, spanning trees, flow/cuts, bipartite matching, and spectral graph analytics |
| **Linear programming** | Continuous LP models, tableau simplex, duality, and sensitivity analysis |
| **Geodesics** | Geodesic solvers built on the optional coordinate-aware differential-geometry layer |
| **Field-line tracing** | Field-line tracing for visualization |

Computational geometry (hulls, triangulation, Voronoi diagrams, KD-trees, and polygon
operations) remains in MML core. The native MML-Packages optimization package's
revised simplex engine is separate from the LP implementation moved to `mml_ext`.

### 🌐 Systems Layer — Mathematical Systems

| Facility | What it provides |
|----------|------------------|
| [**Linear systems**](docs/systems/LinearSystem.md) | First-class `Ax=b` models, solver orchestration, residuals, conditioning, and diagnostics |
| [**Continuous dynamical systems**](docs/systems/DynamicalSystem.md) | Lorenz, Rössler, Van der Pol, pendulum, Hamiltonian, and user-defined continuous systems |
| [**Discrete maps**](docs/systems/DynamicalSystem.md) | Logistic, Hénon, standard, tent, and user-defined iterated maps |
| [**Dynamical-system analysis**](docs/systems/DynamicalSystem.md) | Fixed points and stability, Lyapunov spectra, attractors, phase portraits, Poincaré sections, and bifurcations |

### 🛠️ Tools Layer — Persistence, Presentation & Runtime Support

| Facility | What it provides |
|----------|------------------|
| [**Persistence & serialization**](docs/tools/SerializationPersistence.md) | Versioned JSON/binary round-trips for mathematical objects plus simulation and visualizer export |
| [**Visualization**](docs/tools/Visualizers.md) | Cross-platform plotting of functions, fields, curves, surfaces, particles, and rigid-body simulations |
| [**Console & export**](docs/tools/ConsolePrinter.md) | Styled tables and TXT, CSV, JSON, HTML, LaTeX, and Markdown export |
| [**Data loading**](docs/tools/SerializationPersistence.md) | CSV, TSV, JSON, and text loading with type inference, date/time handling, and structured I/O results |
| [**Runtime utilities**](docs/tools/Timer_ThreadPool.md) | Timers, thread pools, asynchronous task execution, and exception propagation |

---

## ✨ New in 2.1

MML 2.1 is about a **leaner core, one consistent API, and numerical reliability**. Part of this work already reached users in the 2.0.x updates.

**Leaner core.** Specialized facilities moved to the optional `mml_ext` subpackage of MML-Packages:

| Moved to `mml_ext` | Former home in core |
|--------------------|---------------------|
| Finite/discrete algebra, Lie groups | `mml/base/Algebra/` |
| Typed differential geometry, forms, frames, charts | `mml/base/DifferentialGeometry/`, `mml/core/DifferentialGeometry/`, `Tensor/Rank1Tensor.h` |
| Vector spaces, function spaces & collocation BVPs | `mml/core/VectorSpaces/`, `mml/core/FunctionSpaces/` |
| Graphs and graph algorithms | `mml/base/Graph.h`, `mml/algorithms/Graphs/` |
| Linear programming | `mml/algorithms/Optimization/LP/` |
| Geodesics | `mml/algorithms/Geodesic.h` |
| Combinatorics, number theory, rational numbers | `mml/base/` |

**New and improved in core**

- **🌐 ODE & DAE** — adaptive 4th-order `SolveDAERODAS4`, reverse-time integration, step-halving retries when an implicit step fails, and reuse of matrix factorizations.
- **🧮 Automatic differentiation for geometry** — opt-in AD curves, surfaces, metrics, and fields that plug into the existing geometry and vector-calculus operations.
- **📐 Metrics** — analytic Christoffel symbols for built-in metrics and explicit handling of coordinate singularities.
- **📈 Curve fitting** — generalized least squares with a full covariance matrix.
- **⚡ Parallel integration** — parallel quadrature and Monte Carlo built on MML's own thread pool.
- **🔬 Reliability** — a broad correctness sweep over eigensolvers, integration, root finding, special functions, statistics, and geometry, with library-wide [tolerance](docs/TOLERANCE_POLICY.md) and [result-reporting](docs/RESULT_POLICY.md) policies.

**Upgrading from 2.0 — what can break your build**

- **Names** follow [one convention](docs/CONTRACT_POLICY.md#11-naming-convention): `transpose()` is now `Transposed()`, `isIdentity()` is `IsIdentity()`. Most old spellings still work as `[[deprecated]]` aliases.
- **Matrix inversion** is `MatrixAlg::Inverse(A)`; the container methods are gone.
- **Integration** functions such as `Integrate3D` return the value directly; use the `...Detailed` variants for error estimates and status.
- **`Real` and `Complex`** live in namespace `MML`, and the `REAL()` macro is removed ([details](docs/ScalarNamespaceMigration.md)).
- **Saving vectors** goes through `Persistence::Save` / `Persistence::Load` instead of methods on `Vector`.

The [migration guide](docs/MIGRATION_GUIDE_1_2_to_2_0.md) has the full old-to-new tables.

<details>
<summary><b>What 2.0 brought</b> (compared with 1.2.1)</summary>

- Sparse matrices (COO/CSR/CSC) with CG, BiCGSTAB, GMRES, and preconditioners
- Stiff DAE solvers with event detection
- Computational geometry: convex hulls, Delaunay, Voronoi, KD-trees, polygon clipping, robust predicates
- Orthogonal bases, complex analysis, statistics, and the Fourier suite
- Minkowski/Lorentzian metrics with interval classification
- The persistence and serialization framework

</details>

---

## 💾 Serialization & Persistence

MML separates two jobs: **object persistence** (`mml/tools/persistence/`) saves vectors and matrices and loads them back, while **serializers** (`mml/tools/serializer/`) export functions, curves, fields, and simulations for the visualizers.

| Format | Extension | Purpose | Human-readable |
|--------|-----------|---------|:--:|
| **MML JSON object** | `.mmlj` | Structured object persistence (schema + metadata) | ✅ |
| **MML binary object** | `.mmlb` | Compact, exact binary payloads | — |
| **Visualizer export** | `.mml` | Presentation files for functions, curves, fields, ODE, particles | ✅ |
| **Data helpers** | `.csv`, `.json`, `.txt` | Load/inspect tabular data | ✅ |

```cpp
#include <mml/tools/Persistence.h>
using namespace MML;

Vector<Real> v{1.25, -2.5, 3.75};

// Durable round-trip — format inferred from extension (.mmlj JSON, .mmlb binary)
IOResult saved = Persistence::Save(v, "vector.mmlj");
Vector<Real> loaded;
IOResult read = Persistence::Load("vector.mmlj", loaded);
```

Dedicated serializers cover functions, curves, surfaces, vector fields, field lines, ODE solutions, and particle simulations; the `data_loader` module reads CSV, TSV, and JSON datasets (with DATE/TIME support). See **[Serialization & Persistence](docs/tools/SerializationPersistence.md)**.

---

## 📊 Visualization Suite

Cross-platform visualizers for functions, fields, curves, surfaces, and particle systems — Windows (WPF), Linux (Qt), macOS (Qt), with FLTK for lightweight 2D. Launched directly from code, no manual export needed. Full gallery, per-platform screenshots, and code: **[docs/README_Visualization_suite.md](docs/README_Visualization_suite.md)**.

Prebuilt visualizers for all three platforms are bundled in the repository under [`tools/visualizers/`](tools/visualizers/) and carry [their own license](tools/visualizers/LICENSE.md).

| Windows (WPF) | Linux (Qt) | macOS (Qt) |
|:-------------:|:----------:|:----------:|
| ![WPF](docs/images/readme/visualization_suite/win/wpf_param_curve_3d.png) | ![Linux](docs/images/readme/visualization_suite/linux/linux_qt_scalar_func_3d.png) | ![Mac](docs/images/readme/visualization_suite/mac/mac_qt_vector_field_3d_gravity.png) |

Ready-to-run demos: [`src/visualization_examples/`](src/visualization_examples/).

---

## 📝 Code Examples

Concise, copy-pasteable snippets for the core API live in **[docs/README_Code_examples.md](docs/README_Code_examples.md)**:

- [Vectors & Matrices](docs/README_Code_examples.md#vectors--matrices) · [Linear Systems & Eigenvalues](docs/README_Code_examples.md#linear-systems--eigenvalues) · [Polynomials & Algebra](docs/README_Code_examples.md#polynomials--algebra)
- [Defining Functions](docs/README_Code_examples.md#defining-functions) · [Interpolation](docs/README_Code_examples.md#interpolation) · [Numerical Derivatives](docs/README_Code_examples.md#numerical-derivatives) · [Numerical Integration](docs/README_Code_examples.md#numerical-integration)
- [Root Finding](docs/README_Code_examples.md#root-finding) · [Field Operations](docs/README_Code_examples.md#field-operations) · [Coordinate Transformations](docs/README_Code_examples.md#coordinate-transformations) · [Parametric Curves](docs/README_Code_examples.md#parametric-curves)
- [Path & Line Integrals](docs/README_Code_examples.md#path--line-integrals) · [Function Analysis](docs/README_Code_examples.md#function-analysis) · [Differential Equations](docs/README_Code_examples.md#differential-equations) · [Dynamical Systems](docs/README_Code_examples.md#dynamical-systems-analysis)

Full compilable sources are in [`src/code_examples/`](src/code_examples/).

---

## 🧪 Usage Examples — Physics Simulations

Self-contained, runnable physics simulations demonstrating MML in practice. Full gallery and code: **[docs/README_Usage_examples.md](docs/README_Usage_examples.md)**.

### 🌌 [Example 00: N-Body Gravity](docs/examples/Example_00_N_body_gravity.md)

Star-cluster collision simulation with Newtonian gravity and multiple integrators.

<table>
<tr>
<td align="center" width="33%">

![Cluster Overview](docs/images/readme/examples/00_N_body_gravity/_Example00_star_clusters_particle_overview.png)

*Cluster overview*

</td>
<td align="center" width="33%">

![Cluster Step 1](docs/images/readme/examples/00_N_body_gravity/_Example00_star_clusters_particle_step%201.png)

*Cluster approach*

</td>
<td align="center" width="33%">

![Cluster Step 2](docs/images/readme/examples/00_N_body_gravity/_Example00_star_clusters_particle_step%202.png)

*Early interaction*

</td>
</tr>
<tr>
<td align="center" width="33%">

![Cluster Step 3](docs/images/readme/examples/00_N_body_gravity/_Example00_star_clusters_particle_step%203.png)

*Gravitational mixing*

</td>
<td align="center" width="33%">

![Cluster Step 4](docs/images/readme/examples/00_N_body_gravity/_Example00_star_clusters_particle_step%204.png)

*Post-encounter structure*

</td>
<td align="center" width="33%">

![Cluster Trajectories](docs/images/readme/examples/00_N_body_gravity/_Example00_star_clusters_trajectories_visualization.png)

*Trajectory visualization*

</td>
</tr>
</table>

### 🏎️ [Example 03: Formula 1 G-Force Analysis](docs/examples/Example_03_F1_GForce_analysis.md)

Real telemetry data analyzed with parametric curves, curvature, speed, and lateral/longitudinal G-force calculations.

<table>
<tr>
<td align="center" width="33%">

![Track Path](docs/images/readme/examples/03_formula_1_sim/01_track_path.png)

*Track layout from telemetry*

</td>
<td align="center" width="33%">

![G-Forces](docs/images/readme/examples/03_formula_1_sim/02_g_forces.png)

*G-force profile around lap*

</td>
<td align="center" width="33%">

![Speed Profile](docs/images/readme/examples/03_formula_1_sim/03_speed_profile.png)

*Speed profile analysis*

</td>
</tr>
</table>

### 💥 [Example 04: 2D Collision Simulator](docs/examples/Example_04_collision_simulator_2d.md)

Large-scale elastic collision simulation with spatial partitioning, parallel execution, and shock-wave propagation.

<table>
<tr>
<td align="center" width="33%">

![Shock Wave 1](docs/images/readme/examples/04_collision_simulator_2d/01_shock_wave.png)

*Initial shock front*

</td>
<td align="center" width="33%">

![Shock Wave 2](docs/images/readme/examples/04_collision_simulator_2d/02_shock_wave.png)

*Wave propagation*

</td>
<td align="center" width="33%">

![Shock Wave 3](docs/images/readme/examples/04_collision_simulator_2d/03_shock_wave.png)

*Shock wave dispersion*

</td>
</tr>
</table>

More runnable simulations:

| # | Example | Topic |
|---|---------|-------|
| 01 | [**Projectile Launch**](docs/examples/Example_01_projectile_launch.md) | Ballistics with air resistance |
| 02 | [**Double Pendulum**](docs/examples/Example_02_double_pendulum.md) | Deterministic chaos, butterfly effect |
| 05 | [**Rigid Body Collisions**](docs/examples/Example_05_rigid_body.md) | 3D dynamics with quaternions |
| 06 | [**Lorentz Transformations**](docs/examples/Example_06_Lorentz_transformations.md) | Special relativity, worldlines & Twin Paradox |
| 12 | [**Tourism Statistics**](src/examples/12_statistics/README.md) | CSV loading and descriptive statistics on real data |

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release -DMML_REAL_TYPE=double
cmake --build build --config Release
./build/src/examples/Release/Example00_NBodyGravity   # Windows
./build/src/examples/Example00_NBodyGravity           # Linux
```

---

## 🔬 Precision & Testing

MML takes numerical accuracy seriously — every algorithm is validated against analytical solutions, with **647,152 assertions** in **5,749 test cases** across **298 test files**.

| Domain | Key Validations |
|--------|-----------------|
| **Linear Algebra** | LU/QR/SVD, eigensolvers, sparse Krylov solvers, condition numbers up to 10¹⁵ |
| **Calculus** | Derivation (orders 1-8), 1D/2D/3D integration, Gauss-Kronrod |
| **ODE & DAE** | All steppers, event detection, stiff systems (λ = -10⁶) |
| **Geometry** | 2D/3D primitives, convex hull, Voronoi, KD-tree, triangulation |
| **Fields & Diff. Geometry** | Gradient/divergence/curl, metric tensors |
| **Root Finding** | Scalar methods, all-roots isolation, polynomial/complex, nonlinear Newton |

**Predefined test beds** (`TestBeds::`) provide battle-tested inputs: ill-conditioned matrices (Hilbert, Vandermonde, Kahan; κ = 10³–10¹⁵), stiff ODEs (Lorenz, Van der Pol, Robertson), singular/oscillatory integrands, and curves with analytical curvature.

**Precision benchmarks** — derivative of sin(x) at x=1.0: `NDer1` ~10⁻⁸ → `NDer8` ~10⁻¹⁴. Energy error of Hamiltonian systems after 1000 periods: RK4 ~10⁻⁸ (slow drift), Leapfrog and Verlet <10⁻¹⁴ (bounded).

```powershell
# Build, then run the complete Catch2 suite directly in one process
cmake -B build -DMML_REAL_TYPE=double
cmake --build build --config Release --target MML_Tests --parallel
& .\build\tests\Release\MML_Tests.exe

# Run related categories in one focused process
& .\build\tests\Release\MML_Tests.exe '[integration],[interpolation]'
```

📚 **Precision Analysis Reports:** [Overview](docs/testing_precision/README.md) • [Derivation](docs/testing_precision/DERIVATION_ANALYSIS.md) • [Integration](docs/testing_precision/INTEGRATION_ANALYSIS.md) • [ODE Solvers](docs/testing_precision/ODE_SOLVER_ANALYSIS.md)

📁 **Test Bed Documentation:** [Functions](docs/testbeds/Functions_testbed.md) • [ODE Systems](docs/testbeds/ODESystems_testbed.md) • [Linear Systems](docs/testbeds/LinAlgSystems_testbed.md) • [Curves & Surfaces](docs/testbeds/ParametricCurvesSurfaces_testbed.md)

---

## ⚖️ How MML Compares to Other C++ Math Libraries

MML is benchmarked and compared in the companion repository
[ComparingCppMathLibs](https://github.com/zvanjak/ComparingCppMathLibs), alongside Boost, Eigen,
GSL, Armadillo, Blaze, MFEM, and Intel MKL. The results are intentionally practical: specialist
libraries often win their specialist benchmarks, while MML's advantage is breadth, cohesion, zero
runtime dependencies, and a single C++ API spanning many domains that usually require several
separate libraries.

| Library | Best at | Trade-off |
|---------|---------|-----------|
| **GSL** | Mature C scientific routines: interpolation, integration, roots, special functions, statistics | GPL license, C-style API, limited geometry/tensor/coordinate-system coverage |
| **Boost** | Powerful specialist modules: Boost.Math, Boost.Odeint, Boost.Geometry, Boost.QVM | Broad ecosystem rather than one cohesive numerical toolkit; Boost.uBLAS lags modern linear algebra libraries in benchmarks |
| **MML** | One dependency-free stack: vectors, matrices, sparse solvers, calculus, ODE/DAE, fields, tensors, geometry, visualization, and persistence | Native implementations prioritize clarity, portability, and integration over BLAS/LAPACK-tuned peak dense linear algebra performance |

In the comparison suite, Armadillo/MKL/Eigen/Blaze lead many dense linear algebra benchmarks,
Boost.Math and Boost.Odeint lead several numerical-analysis categories, and GSL is especially strong
for interpolation. MML is most compelling when you want a broad, inspectable toolkit that works from
one include and carries mathematical objects across domains: for example from a vector field to a
divergence calculation, to a volume/surface integral, to a visualizer export.

Choose the specialist library when one narrow workload must be maximally tuned. Choose MML when setup
simplicity, API consistency, source readability, and cross-domain mathematical coverage matter more.

---

## 💎 Pro Extensions

> **Unlock advanced capabilities** with our commercial add-on packages. The `mml_ext` extension is free: it is MIT licensed, like MML core.

### 📦 MML Packages

**Domain-specific numerical libraries** extending core MML functionality.

| Package | Capabilities |
|---------|-------------|
| **Optimization** | Genetic algorithms, NSGA-II, MOEA/D, simulated annealing, revised simplex LP, constrained optimization |
| **PDE** | Finite differences, grids, Poisson/Heat/Wave equation solvers |
| **Fourier** | FFT, DFT, DCT, spectral analysis, windowing functions |
| **Statistics** | Hypothesis testing, confidence intervals, rank correlation, time series, data descriptors |
| **Symbolic** | Automatic differentiation, expression trees, symbolic manipulation |
| **mml_ext** | Extracted MML facilities: discrete algebra, Lie groups, exact/discrete arithmetic, typed geometry and differential forms, vector/function spaces, coordinate-aware differential geometry and geodesics, linear programming, graphs and spectral graph analytics, and field-line tracing |

[Learn more about MML Packages →](https://github.com/zvanjak/MML-Packages)

---

### Σ Sigma Engine

```
███████╗██╗ ██████╗ ███╗   ███╗ █████╗ 
██╔════╝██║██╔════╝ ████╗ ████║██╔══██╗
███████╗██║██║  ███╗██╔████╔██║███████║
╚════██║██║██║   ██║██║╚██╔╝██║██╔══██║
███████║██║╚██████╔╝██║ ╚═╝ ██║██║  ██║
╚══════╝╚═╝ ╚═════╝ ╚═╝     ╚═╝╚═╝  ╚═╝
```

**Interactive Mathematical Expression Engine** for runtime computation with **C++ code generation**.

| Feature | Description |
|---------|-------------|
| **Expression Parsing** | Parse & evaluate mathematical expressions in real-time |
| **Session State** | Variables, constants, persistent state across evaluations |
| **User Functions** | Define custom functions: `func f(x,y) = x^2 + y^2` |
| **Typed Functions** | `scalarfunc f(v:3) = norm(v)`, `vectorfunc F(v:3) = v/norm(v)` |
| **Built-in Library** | 40+ functions: trig, exp, log, special functions |
| **Data Types** | Scalars, vectors, matrices, polynomials |
| **Save/Load** | Save sessions to `.sigma` files and reload them |
| **C++ Code Gen** | Live preview of your session as generated C++ code |

SigmaEngine in action:

<p align="center">
    <img src="docs/images/readme/sigma_screenshot.png" alt="Sigma Engine interactive expression environment" width="860">
</p>

[Learn more about Sigma Engine →](https://github.com/zvanjak/SigmaEngine)

---

## 📚 Documentation

| Resource | Description |
|----------|-------------|
| [🌐 Official Website](https://minimal-math-library.org) | Public home for MML: overview, docs entry points, examples, and project news |
| [🎯 Fundamentals](docs/Fundamentals.md) | **Start here** — the five ideas behind every MML API: `Real`/precision builds, concepts (`MMLScalar`, `Field`), function interfaces, Config + Result, library-wide contracts |
| [🍳 Cookbook](docs/COOKBOOK.md) | Task-oriented recipes (linear systems, root finding, ...) — every snippet backed by runnable code in `src/docs_demos/` |
| [Base Types](docs/base/README_Base.md) | Vectors, Matrices, Sparse Matrices, Tensors, Functions |
| [Core Operations](docs/core/README_Core.md) | Derivation, Integration, Solvers, Fields, Coordinates |
| [Algorithms](docs/algorithms/README_Algorithms.md) | ODE/DAE Solvers, Root Finding, Optimization, Geometry |
| [Systems](docs/systems/) | Dynamical Systems, Phase Space, Stability |
| [Tools](docs/tools/) | Visualization, Serialization, Data Loading |
| [Code Examples](docs/README_Code_examples.md) · [Usage Examples](docs/README_Usage_examples.md) · [Visualization](docs/README_Visualization_suite.md) | Snippets, physics sims, viz gallery |
| [📖 Book References](docs/references/book_references.md) · [📄 Paper References](docs/references/paperes_references.md) | Textbooks and papers behind the algorithms |



---

## 🛠️ Building & Testing

```powershell
cmake -B build -DMML_REAL_TYPE=double
cmake --build build --config Release

# Run all tests directly in one process
& .\build\tests\Release\MML_Tests.exe

# Build examples
cmake --build build --config Release --target examples
```

---

## 📄 License

MML core is released under the **[MIT License](LICENSE.md)** — free for personal, academic, and commercial use.

Prebuilt MML Visualizers bundled under [`tools/visualizers`](tools/visualizers) are provided for
clone-mode convenience and are licensed separately under the
**[MML Visualizers License](tools/visualizers/LICENSE.md)**: free for personal and educational use;
commercial use requires a paid license. See [NOTICE.md](NOTICE.md) for the repo-level license
boundary.

---

## ☕ Support MML

If MML has been useful to you, consider [sponsoring its continued development](https://github.com/sponsors/zvanjak). Your support helps maintain and improve MML! 🚀

<div align="center">

**Made with ❤️ for the C++ scientific computing community**

**🔢 MML 2.1 — Minimal Math Library** · *100,000+ lines. One `#include`. Just compute.*

[⬆ Back to Top](#-mml-21--minimal-math-library)

</div>

