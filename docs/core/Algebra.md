# Algebra Boundaries

SO2/SO3, SE2/SE3, typed point/tangent bridges and vector spaces moved to the
`mml_ext` extension in [MML-Packages](https://github.com/zvanjak/MML-Packages). Use `mml_ext/base/LieGroups_base.h`
for Lie groups; `mml_ext/base/Algebra_base.h` remains the distinct finite/discrete umbrella.
Both preserve their original guards and can coexist. There are no core forwarding headers.

Generic exact field-matrix determinant and inverse remain core in
`mml/algorithms/MatrixAlg/FieldMatrixAlgorithms.h`. Numerical `Polynom`, higher-rank
tensors, legacy vector types, coordinate transforms, Curves, Surfaces and MetricTensor
also remain core. Optional `Basis` imports the same retained exact matrix algorithms.
