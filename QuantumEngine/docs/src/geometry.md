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

## Redundant internal coordinates

[`internals`](@ref QuantumEngine.Geometry.internals) builds the stretches, bends and torsions of a
molecule. A pair of atoms is bonded below 1.30 times the sum of the covalent radii (H, C, N, O, F, S
and Cl have their own; every other element 1.0 Å); a bend is a bond angle between 20° and 175°; a
torsion is a chain of three bonds whose two bends are inside the 20° to 175° window. The B-matrix rows are the first
derivatives of each formula, taken by forward-mode automatic differentiation (PureTaylor), and
`B⁺ = Bᵀ G⁺` with `G = B Bᵀ` and the pseudo-inverse cutoff 1e-7. A torsion difference is wrapped into
(−π, π]. The primitives must span the `3N − 6` internal degrees of freedom (`3N − 5` for a linear
molecule); a linear molecule, a bend above 175° and fragments with no bond between them do not, and
`internals` throws, naming `CartesianBFGS()`.

## Model Hessian

[`model_hessian!`](@ref QuantumEngine.Geometry.model_hessian!) with `Val(:lindh_simplified)` writes
the simplified Lindh model Hessian: for every pair of atoms a spring of force constant
`0.45 exp(−0.529177 (r − R_i − R_j))` (bohr, `R` the covalent radii) along the bond, the diagonal
blocks fixed by translational invariance, and `0.05` added to the diagonal. It is symmetric positive
definite. The Lindh (1995) model with its own parameter tables is not implemented.

## Memory

`internals` holds `12 N nq + 5 nq² + 8 nq + 3 N` entries and `nq` primitives (40 bytes each) for `N`
atoms (benzene, `N = 12`, `nq = 54`: 184 752 bytes in `Float64`; `nq = 300` at `N = 100`: 6.5 MB), and the allocating
`model_hessian` `9 N² + 4 N` (a 100-atom molecule: 723 200 bytes). Both throw an `ArgumentError` beginning
`geometry:` when that exceeds their `memory_limit_bytes` (default `2^31`); there is no blocked form.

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
