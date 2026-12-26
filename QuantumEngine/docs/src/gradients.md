# Nuclear gradients

`QuantumEngine.Gradients` holds the analytic gradients of an energy with respect to the nuclear
positions. Its `ArgumentError` and `DimensionMismatch` messages start with `gradients:`.

## Conventions

Gradients are in Ha/bohr, `∂E/∂R`, so a force is its negative. A
[`GradientResult`](@ref QuantumEngine.Gradients.GradientResult) holds the total and each of its
terms as `3 × natom` matrices: column `A` is atom `A` of the molecule. The kernels that add one
term into a gradient take an `natom × 3` matrix instead, the layout of the derivative kernels of
`Integrals`.

The nuclear-repulsion term covers the nuclei (atoms with `Z > 0`; a ghost has none) and their
interaction with the point charges of the molecule; the point charges stay fixed, so that term adds
to the atoms only. Each pair derivative is taken by forward-mode automatic differentiation
(PureTaylor) and added to one atom and subtracted from the other.

The energy-weighted density of the Pulay term is `W = Σ_i n_i ε_i C_i C_iᵀ` from the orbitals,
energies and occupations of a converged run, checked against the electron count of the run, so a
charged molecule and smeared occupations are weighted as the run occupied them.

The one-electron term contracts a density matrix `P` with the derivatives of `T + V` and the Pulay term
contracts `W` with the derivative of `S`, atom by atom, from the lower triangles of the symmetric
matrices (the off-diagonal terms doubled). The nuclear-attraction derivative includes the operator
term of every nucleus and point charge; the point charges themselves stay fixed.

```@docs
QuantumEngine.Gradients.GradientResult
QuantumEngine.Gradients.GRADIENT_COMPONENTS
QuantumEngine.Gradients.nuclear_repulsion_gradient!
QuantumEngine.Gradients.energy_weighted_density!
QuantumEngine.Gradients.OneElectronGradientWorkspace
QuantumEngine.Gradients.one_electron_gradient!
QuantumEngine.Gradients.pulay_gradient!
```

## Precision

Float32 RI-K gradients are good to about 2e-3 Ha/bohr (measured 1.75e-3 on water) on the
well-conditioned fitting set; the Float32 metric of `def2-universal-jkfit` (condition number 4.6e11) is
rejected with an `ArgumentError`, so no Float32 gradient exists for that set. The Float32 exact
(four-center) gradient agrees with Float64 to about 1e-6.

## The Hartree–Fock gradient

[`gradient!`](@ref QuantumEngine.Gradients.gradient!) fills a `GradientResult` for a converged
`SCFResult` on a [`GradientWorkspace`](@ref QuantumEngine.Gradients.GradientWorkspace) built from the
molecule, the basis set and the Fock builder of the run (an
`HFBuilder` for every J/K path of Hartree–Fock); `gradient` builds and closes the workspace for one call. The terms are

- the nuclear repulsion;
- the one-electron term with the total density `P = Σ_σ P_σ`;
- the Pulay term with `W = Σ_σ Σ_i n_i ε_i C_i C_iᵀ` from the stored orbital energies and occupations
  of each spin channel, so a run with a level shift or smearing is differentiated with the energies it
  stored (the occupied orbitals are the ones with a nonzero occupation, not the first `n/2`);
- the two-electron term of the J/K path of the builder, with the exchange fraction of the builder;
- in a solvent, the solvation term at the density of the run, with the surface term of the SMD model (see [Solvation](solvation.md)).

The `xc` and `xc_weight` components are zero for a Hartree–Fock builder. The occupations of each channel
must sum to its electron count (the total for a restricted result), or an `ArgumentError` is thrown. A
builder of any other type (a field, a Hubbard U, an ECP) throws an `ArgumentError` rather than return the
gradient of a different energy. The workspace holds one `natom × 3` buffer, three `nao × nao` matrices
and an `nao × 2nao` scratch next to those of its one- and two-electron parts; `gradient!` does not
allocate. The terms that take workers are named below.

The central differences of the tests (water on every J/K path, the OH radical, H3O⁺, a smeared run)
move the geometry and re-converge the SCF to `energy_tol = 1e-12`.

## The Kohn–Sham gradient

For the `KSBuilder` of a `KohnSham` run the workspace adds an
[`XCGradientWorkspace`](@ref QuantumEngine.DFT.XCGradientWorkspace) on the builder's own grid and
functional, so the gradient differentiates the energy the SCF minimized, grid included. The terms of the
Hartree–Fock gradient stay, with the two-electron term scaled by the functional's exact-exchange fraction
(`exact_exchange(builder)`, no K for a pure functional), and two terms join:

- `xc`: the basis-function and density term of `E_xc = Σ_p w_p e(ρ_p, σ_p)` at fixed grid weights, with the
  spin densities of the result (`xc_gradient!` with one density for a restricted result, two for an
  unrestricted one);
- `xc_weight`: the derivative of the Becke weights, the grid following the nuclei.

A meta-GGA functional (TPSS) adds its τ term to `xc`. Water TPSS/6-31G* agrees with central differences
of the SCF energy; against the reference program's capture it differs by 4.4e-4 Ha/bohr (PBE: 4.0e-5), see
`test/gradients_mgga_tests.jl`.

`total` is the sum of the eight components (`correlation` is filled by `Correlation.mp2_gradient!` and zero otherwise). A Kohn–Sham builder with no functional (`KohnSham` of the `:rhf`
spec) has no XC term and its gradient equals the Hartree–Fock gradient of the same result (`==`). With
a functional, the `nworkers` threads are shared between the worker pool of the exchange-correlation term (`cld(nworkers + 1, 2)`
workers) and that of one other term (the rest), so that the two pools together hold `nworkers - 1` threads; without one the other
term has them all. That term is the solvation term in a solvent, else the exact four-center contraction when the J/K path has one,
else the three-center derivative of the density fit (at most 24 workers). The terms run one after the other.
Results are equal across runs at a fixed `nworkers`; two worker counts differ by rounding (9.1e-14
Ha/bohr between one and two workers on water PBE).

The finite-difference tests (water/6-31G* with PBE, PBE0, B3LYP and RI-J PBE; the O2 triplet/6-31G with PBE,
B3LYP and RI-J PBE; all at grid level 1) project the gradient on one fixed direction with every component
nonzero and compare it with the 5-point difference of the SCF energy along it, re-converging the SCF and
rebuilding the grid at every displaced geometry; the analytic gradient agrees with the difference to 2.6e-10
Ha/bohr or better, inside the noise of the stencil in each case. A Lebedev grid is not rotationally
invariant, so a Kohn–Sham energy changes under a rigid rotation and its torque `Σ_A R_A × G_A` is not
exactly zero; the test compares the torque with the central difference of the energy under a rotation of
1e-4 rad. On water at grid level 1 both are below the noise of the energy (torque 2e-15, central
differences 4e-10 within their noise).

The gradient agrees with the reference program's captured gradients (grid level 1, 6-31G) to 6.1e-5 Ha/bohr at most
(`parity.md`); the first-step gradient norm of the reference program's PBE/6-31G water optimization, 4.746e-2, agrees
with ours at the same geometry (4.751e-2) to the 1e-4 of the spec. Float32 agrees with Float64 to 1.6e-4
(water PBE0, grid level 1).

## The evaluator and force output

An [`Evaluator`](@ref QuantumEngine.Gradients.Evaluator) of a `HartreeFock` or `KohnSham` method returns
`(E, G)` for a molecule: one SCF and one gradient per call, the SCF started from the converged density of the
previous call while the element symbols, charge and multiplicity are unchanged. The integral engines and
Fock builders hold the shell centers of their basis set, so the workspaces of the SCF and of the gradient are
rebuilt on every call; only the starting density (per spin channel the density and the orbitals, `2 nao²`
numbers, and `nao` occupations: 167 kB at benzene/6-31G* with `nao = 102`, 16 MB at `nao = 1000`) carries over. A density-fitted path states whether its three-center tensor was held
in core or computed in blocks (`ev.path`), within the `memory_limit_bytes` of the evaluator.

A gradient carries the convergence error of its density. For D6h benzene (RHF/STO-3G, C–C 1.5 Å, C–H 1.2 Å)
the in-plane components that the symmetry forbids are 6.1e-9 Ha/bohr at a commutator threshold of 1e-6 and
3.2e-12 with all three thresholds 100 times smaller; those out of the plane are at rounding in both.

[`gradient_from_input`](@ref QuantumEngine.Gradients.gradient_from_input) runs the SCF of an input file
through `scf_from_input` and writes one extended XYZ frame with the energy (eV, comment line) and
the forces `−G` (eV/Å, a `forces` column), positions in Å: the units of `PureAtomistic`'s `read_extxyz` and
of the `PureMLIP` models. The method is Hartree–Fock, MP2, or a restricted or unrestricted Kohn–Sham functional
(LDA, GGA, hybrid, meta-GGA, double hybrid), built as the SCF builds it; MP2 or a double hybrid in a solvent, another correlated method, an electric field,
a Hubbard U, a restricted open-shell reference and a van der Waals kernel other than D3(BJ) throw `NotImplemented` before the
SCF runs. With MP2 or a double hybrid a field, a Hubbard U, a smearing and a restricted open-shell reference are an `ArgumentError`.

```@docs
QuantumEngine.Gradients.Evaluator
QuantumEngine.Gradients.gradient_from_input
```

## Finite-difference checks

The tests compare each analytic two-electron gradient with 7-point central differences (step
`u = 4e-3` bohr) of the energy the SCF's own builder evaluates at fixed orbitals, and of the full SCF
energy. The truncation error of the 7-point difference is estimated by its difference from the 5-point
difference at the same step. The rounding noise of the energy enters the slope as the largest of the
residual of a degree-5 polynomial fitted to the seven energies of each coordinate, the scatter `σ` of the
energy about a line over points 1e-7 bohr apart (4e-12 to 8e-12 Ha for water RIJK and RIK), and the
energy difference of two converged SCF runs from different starting guesses. The orbitals of the
fixed-orbital items are fixed, so no SCF convergence enters their energy differences.

The RI paths differentiate `V⁺` and `V^{-1}` as inverses of the metric, so the gradient has no term
for the projector onto the eigenvectors the cutoffs keep. With `def2-universal-jkfit` (condition
number 4.6e11) and only the absolute cutoffs, nothing is discarded and the RIJK and RIK gradients
differ from the finite differences by up to 1.1e-7 Ha/bohr on water (7-point stencil). The default
`relative_cutoff` (`RI_RELATIVE_CUTOFF = 1e-10`, on `V^{-1/2}` and `V^{-1}` only) discards the two
smallest eigenvalues and brings the difference to at most 4.3e-9 Ha/bohr (water, RIJK and RIK, 7-point
central differences at fixed orbitals; 1.1e-7 at `1e-12`, 5.5e-8 at `1e-11`); the item
"two-electron gradient: default cut" asserts the bound, so a cut for which the omitted term matters
fails it. RIJ does not depend on the
relative cutoff (it never reads `V^{-1/2}`) and agrees to 3e-11 Ha/bohr on water. The energy effect of the cut is in the
[Integrals](integrals.md) page.

