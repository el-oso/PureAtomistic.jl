# Geometry

`QuantumEngine.Geometry` minimizes the energy of a molecule on an evaluator, a callable
`evaluator(mol) -> (E, G)` that returns the energy `E` and the gradient `G` of the molecule `mol`.

## Conventions

- Geometries are `3 × natom` matrices in bohr; gradients are `3 × natom` matrices in Ha/bohr. The
  columns follow the order of `mol.atoms`.
- A Cartesian vector is the column-major `vec` of such a matrix: atom `a`, axis `k` is entry
  `3 (a − 1) + k`. Matrices over Cartesian coordinates (the B-matrix, the Hessians) use the same
  order.
- The step counter of an [`OptimizationState`](@ref QuantumEngine.Geometry.OptimizationState)
  starts at 1 at the first evaluation, as the `Step` of the `[OPT]` log line does.
- Every error of the module starts with `geometry:`.

## Convergence

[`converged`](@ref QuantumEngine.Geometry.converged) applies one of two rules. By default
(`require_all = true`) the largest and the root-mean-square gradient components, the energy change
and the largest coordinate change must all be within their tolerances. With `require_all = false`
it applies the oracle's rule, in which either the gradient test or the energy-change test is
enough.

## Log line and trajectory

[`write_opt_line`](@ref QuantumEngine.Geometry.write_opt_line) writes the oracle's
`[OPT] Step %3d: E = %17.10f |grad| = %.3e` line with the oracle's exponent spelling (`1.411e-1`).
[`write_trajectory_frame`](@ref QuantumEngine.Geometry.write_trajectory_frame) writes one xyz frame
per step with the comment `E = <energy>`.
