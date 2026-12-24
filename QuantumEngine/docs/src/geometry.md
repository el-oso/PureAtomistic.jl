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
definite.

With `Val(:lindh)` it writes the model Hessian of Lindh, Bernhardsson, Karlström and Malmqvist (Chem. Phys.
Lett. 241, 423, 1995), `H = Σ k_p ρ_p b_p b_pᵀ` over every stretch (`k = 0.45`), bend (`0.15`) and torsion
(`0.005`) of the atoms, with `ρ_ij = exp(α_ij (r_ref,ij² − r_ij²))` and `α`, `r_ref` by the periodic-table
rows of the two atoms (H and He; Li to Ne; heavier): `α` is 1.0 for two atoms of the first row, 0.3949 for a
first-row atom with another, 0.28 otherwise, and `r_ref` is 1.35, 2.10, 2.53 (first row with the first,
second and third), 2.87 (second with second), 3.40 bohr (second with third, third with third). The constants are those of Table 1 of the paper, checked against it entry by entry; two independent open implementations (MLIP Studio,
`optimizers/lindh.py`, and molssi-seamm's `seamm_optimizer`, `model_hessian.py`) tabulate the same values, and
pysisyphus agrees on the force constants, the decays and `r_ref(2, 2)`. The paper uses every bend and torsion; the angle window below is an addition for the singular and negligible terms. `H` is positive semidefinite with the
six zero modes of a non-linear molecule. A bend or torsion through an angle outside 20° to 175° is left out;
a term whose `ρ` product is below `eps(T)` times the largest value it can take is skipped (`screen = false`
sums every term). The simplified model is the oracle's; `:lindh` has no oracle counterpart and is not part of
the speed gate; warm median times of `model_hessian!` with one thread on an Apple M6: water 0.69 µs (simplified 0.08 µs), benzene 0.60 ms (1.6 µs), tetraglycine 4.8 ms (10.8 µs).

## Redundant-internal optimizer

[`optimize`](@ref QuantumEngine.Geometry.optimize) runs an optimizer on an evaluator; it owns the
evaluations, the convergence test, the `[OPT]` log and the trajectory. The default optimizer,
[`RICOptimizer`](@ref QuantumEngine.Geometry.RICOptimizer), is the oracle's: each step maps the
Cartesian gradient to the internals (`g_q = B⁺ᵀ g`), takes `dq = −H⁻¹ g_q` from a BFGS inverse
Hessian started at 2.0 (stretch), 5.0 (bend) and 8.0 (torsion), scales the whole step so that no
stretch moves more than 0.30 and no bend or torsion more than 0.50, transforms it back to Cartesians
(at most 10 Newton iterations to 1e-6) and backtracks along the resulting Cartesian direction
(Armijo, `c₁ = 1e-4`, quadratic interpolation, a trial accepted below `α = 1e-4`).

Where it differs from the oracle's `ric_bfgs.rs` and `optimizer.rs`:

- The log line and the trajectory frame are written once per step, the first evaluation being step 1;
  the oracle writes a line for every evaluation, the trial points of the line search included. The
  two coincide when the line search accepts `α = 1`.
- The convergence test is applied after the last permitted step too, so a run that converges on its
  final step reports `converged = true`; the oracle reports `false` there.
- The primitives include torsions (`torsions = true`), which the oracle never generates; the
  internal step `s` of the BFGS update wraps a torsion difference into (−π, π].
- The inverse Hessian is restarted when the primitives change (a bond forms or breaks, a bend
  enters or leaves its window), whether or not their number changes; the oracle restarts it only
  when their number changes.
- An error raised while taking step `n` stops the run as an
  [`OptimizationStepError`](@ref QuantumEngine.Geometry.OptimizationStepError) holding an
  `OptimizationFailed("failed at step n")` and the error itself.

`step!` allocates nothing of its own: the evaluator and a template molecule are bound into the
optimizer by `optimize`, and the atoms of that molecule are moved in place for each evaluation. So
`step!` allocates nothing over an evaluator that allocates nothing, and what the evaluator allocates
otherwise: a [`Gradients.Evaluator`](@ref QuantumEngine.Gradients.Evaluator) and an
[`ONIOMEvaluator`](@ref QuantumEngine.Embedding.ONIOMEvaluator) over such layers build the basis, the
SCF and the gradient workspaces on every call. The evaluator may reuse the gradient matrix it returns;
`optimize` copies it.

## Cartesian optimizers

[`CartesianBFGS`](@ref QuantumEngine.Geometry.CartesianBFGS) is the optimizer of the oracle's
`optimize` command (`runners/geom_opt.rs`, `optimization/bfgs.rs`): BFGS on the inverse Cartesian
Hessian, started at the inverse of the simplified Lindh model Hessian at the starting geometry. A
step `p = −H⁻¹ g` that is not a descent direction resets the inverse Hessian and takes `p = −g`;
`p` is scaled so that no atom moves more than 0.10 bohr; the line search is `RICOptimizer`'s; the
update is skipped unless `sᵀy > 1e-10`. With constraints it takes the step of the next section in
Cartesians (`C = B_c`) from the same inverse Hessian by the range-space solve, with the same cap and
restore and no reset.
[`CartesianLBFGS`](@ref QuantumEngine.Geometry.CartesianLBFGS) is the oracle's `lbfgs.rs`: the
two-loop recursion over the last `m` (default 10) steps from `H₀ = I`, with no curvature check and no
cap; it takes no constraints. With `require_all = false` both stop, as the oracle's driver does,
when the Euclidean norm of the gradient is below `grad_tol`. At those criteria `CartesianBFGS`
reproduces the oracle's `h2_opt` run: 5 evaluations, final bond length 1.34601077 bohr (oracle
1.34601076).

A bound `CartesianBFGS` holds `2 (3N)² + 8 (3N)` entries without constraints (benzene, `N = 12`:
23 040 bytes in `Float64`; `N = 100`: 1.46 MB) and a bound `CartesianLBFGS` `6 N m + 2 m + 15 N`
(benzene, `m = 10`: 7 360 bytes; `N = 100`: 60 160 bytes); `optimize` checks them against
`memory_limit_bytes`. `step!` of both allocates nothing over an evaluator that
allocates nothing.

## Constraints

`optimize(evaluator, mol; constraints)` holds frozen atoms, bonds, angles and dihedrals, each a
[`Constraint`](@ref QuantumEngine.Geometry.Constraint) converted from the input's (its target is
the starting value when the input gives none). [`constraint_rows!`](@ref QuantumEngine.Geometry.constraint_rows!)
gives the rows `B_c` and residuals `r`: three unit rows per frozen atom, the B-matrix row of the
primitive for the others, a dihedral residual wrapped into (−π, π].

A `Constraint{T}` holds its `kind` (an `Input.ConstraintKind`), `atoms::NTuple{4, Int}` (unused entries
0), the `target` (bohr or radians) and, for a frozen atom, its starting `position`.

Each step solves the QP `min ½ dᵀ H d + gᵀ d` subject to `C d = −r`, whose KKT system is
`[H Cᵀ; C 0] [d; λ] = [−g; −r]`. `CartesianBFGS` holds the inverse Hessian and solves it in the
range space of the constraints ([`range_space_step!`](@ref QuantumEngine.Geometry.range_space_step!)):
`(C H⁻¹ Cᵀ) λ = r − C H⁻¹ g` by a Cholesky factorization of the `m × m` Schur complement, then
`d = −H⁻¹ (g + Cᵀ λ)`, reading only the entries of `C` on the atoms of each constraint.
`RICOptimizer` solves the KKT system itself
([`constrained_step!`](@ref QuantumEngine.Geometry.constrained_step!), LU with partial pivoting):
its `H`, below, is built from a projector that does not commute with `H_q`, so its inverse is not
available from the inverse Hessian it holds. Dependent constraints throw an `ArgumentError` in both.
In the internals `d = (dq, ρ)`, `H = diag(P H_q P + h (I − P), μ I)`
with `H_q` the inverse of the BFGS inverse Hessian, `P = B B⁺` the projector onto the range of `B`,
`h` the smallest diagonal entry of `H_q` and `μ = rigid_weight · h`, and `C = [B_c B⁺ | B_c R]`.
The columns of `R` are the six rigid motions of the geometry; they are present only with a frozen
atom, whose position the internals cannot see. The Cartesian step is the back-transformed `dq`
(to a thousandth of its length) plus `R ρ`; every trial of the line search is moved back onto the
constraints by [`restore_constraints!`](@ref QuantumEngine.Geometry.restore_constraints!), a
Newton iteration `x ← x − B_cᵀ (B_c B_cᵀ)⁻¹ r` to `100 eps` relative to each held value, with a
Cholesky factorization of `B_c B_cᵀ`. The
internal gradient comes from the full gradient; the convergence criteria, the log and
`state.G` use the gradient projected onto the constraints, `g − B_cᵀ (B_c B_cᵀ)⁻¹ B_c g`, which is
zero on a frozen atom.

## Memory

`internals` holds `12 N nq + 5 nq² + 8 nq + 3 N` entries and `nq` primitives (40 bytes each) for `N`
atoms (benzene, `N = 12`, `nq = 54`: 184 752 bytes in `Float64`; `nq = 300` at `N = 100`: 6.5 MB), and the allocating
`model_hessian` `9 N² + 4 N` (a 100-atom molecule: 723 200 bytes). Both throw an `ArgumentError` beginning
`geometry:` when that exceeds their `memory_limit_bytes` (default `2^31`); there is no blocked form.
`optimize` adds `nq² + 7 nq + 15 N` entries and `N² + 2 N` integers (the inverse Hessian, the step
vectors and the neighbor table) to those of `internals`, and checks the sum against its own
`memory_limit_bytes`: 213 888 bytes in all at benzene (`nq = 54`, `N = 12`) and 16.98 MB at
`N = 100`, `nq = 500`. With `m` constraint rows and `r` rigid motions (6 with a frozen atom, else 0)
it adds `2 nq² + (nq + r)² + m (2 nq + 2 r) + 3 N r + 2 (nq + r) + 3 N m + m² + 2 m + 3 N` entries,
the KKT system `(nq + r + m)² + nq + r + m` entries and `nq + r + 2 m` LAPACK integers: one
frozen atom and one bond at benzene (`m = 4`) add 117 440 bytes, and one frozen atom and seven
other rows (`m = 10`) at `N = 100`, `nq = 500` add 8.32 MB.

## Convergence

[`converged`](@ref QuantumEngine.Geometry.converged) applies one of two rules. By default
(`require_all = true`) the largest and the root-mean-square gradient components, the energy change
and the largest coordinate change must all be within their tolerances. With `require_all = false`
it applies the oracle's rule, in which either the gradient test or the energy-change test is
enough.

## The PureQP gate

The constrained step of every optimizer is `min ½ dᵀ H d + gᵀ d` subject to `C d = −r`. The solver that
ships is chosen by the gate in `bench/geometry_qp/`, in an environment of its own (never a
dependency of a package). Its candidates are PureDAQP's `ActiveSet()` and PureIPM's `InteriorPoint()` (the
PureQP arms, the rows `l = u = −r`), the direct KKT solve `[H Cᵀ; C 0] [d; λ] = [−g; −r]` by `lu!`
(`kkt_lu_step`), by LAPACK's `getrf!` in preallocated buffers (`kkt_getrf_step!`) and by
`bunchkaufman!` (`kkt_bk_step`), and Optimization.jl's `IPNewton` (`ipnewton_step`). The arms that
call `update!`, `lu!`, `bunchkaufman!` or `solve` allocate and have no `!`. The kernels are in
`test/scans/constrained_step_scan.jl` and, for the direct solves, `test/scans/constrained_step_kernels.jl`.

The closure of the gate's environment (PureDAQP 0.1.12, PureIPM 0.1.9, PureQPBase 0.1.10,
Optimization 5.9.1, OptimizationOptimJL 0.4.25, Optim 2.3.2, Chairmarks 1.3.1) resolved in a fresh
environment has no `_jll` package outside the standard libraries (CompilerSupportLibraries_jll,
OpenBLAS_jll, OpenLibm_jll, SuiteSparse_jll, libblastrampoline_jll) and no `Artifacts.toml`.

**Problems.** Water, benzene and tetraglycine (C₈H₁₄N₄O₅, 31 atoms, a Z-matrix extended strand with
the glycine bond lengths and angles of Engh and Huber, Acta Cryst. A47, 392 (1991);
`bench/geometry_qp/peptide.jl`), with `n = 3N = 9, 36, 93`. `H` is the `:lindh_simplified` model Hessian
at the geometry, and the Hessian after three damped BFGS updates on a Morse run (`De = 0.2` Ha,
`a = 1.1`, `re = 2.3` bohr over all pairs, steps of at most 0.1 bohr per atom) with the gradient and
the constraint rows at the last geometry of the run. `C` has 1, 3, 6 or 12 rows: the B-matrix rows of
stretches, bends and torsions in turn, and from 6 rows the three unit rows of a frozen atom; `r` is
nonzero. Water has no 12-row problem (three internal coordinates), so the gate has 22 cells.

**Agreement.** Every arm's step is compared with the `kkt_getrf` step and its residual `‖C d + r‖∞`
is computed, in units of `κ(KKT) eps`. The class (b) bound is `c = 10` (measured over the 22 cells:
PureDAQP at most 0.42, PureIPM at most 1.63 at its tolerance 1e-12, Bunch–Kaufman 0.42). IPNewton
stops where its step is zero, up to 1.3e6 `κ eps` from the KKT step (3.6e-9 on water with one
constraint), so it does not meet the bound. Changing `g_tol` (1e-10 to 1e-15), `x_reltol` (0 or
1e-16) or the barrier start `μ0` (1e-3, 1, 1e-8) does not help: the worst deviation over the cells is
1.3e6 `κ eps` at the defaults, 3.7e6 at `μ0 = 1e-3` and 5.3e3 at `μ0 = 1e-8`, all above the bound.

**Proofs.** Each timed kernel must pass StrictModeTest `test_signatures` for `(:typestable, :noboxing)`
(and `:noalloc` for a name ending in `!`) before it is timed. `daqp_step` and the three KKT arms pass.
`ipm_step` does not: `PureIPM.solve!` 0.1.9 has a boxing finding (SM0003, a runtime tuple index at
`tuple.jl:33`) and `ipm_workspace` returns a union of workspace types (SM0108), so PureIPM is
recorded as unproven and not timed. `ipnewton_step` has about 172 runtime dispatches inside
Optimization.jl and Optim.jl and fails agreement, so it is not timed either. The arms that allocate
have no `!` in the name; a `!` name must not allocate.

**Code shape.** The code-shape check applies to `kkt_rhs!`, the only kernel with a vectorized
arithmetic point loop; the other kernels call LAPACK or copy a matrix and have no such loop.

**Timing and verdict.** One warm process per thread count; in each of 7 rounds every arm is timed in
turn (a warm-up call, then `time_calls`), with an A/A pair of each PureQP arm in the same rounds. A
candidate replaces PureQP only if on every cell its median is below the faster PureQP arm's by more
than the A/A band of that arm (the relative difference of the two identical arms' medians) and its
step meets the bound; otherwise the faster PureQP algorithm ships. `gate.jl verdict` prints, per cell,
the time ratio candidate / PureQP and its reciprocal.

**Result.** The direct KKT solve ships. Timed on an AMD Ryzen AI 7 350 at a locked 2000 MHz, Julia
1.13.5, `--check-bounds=auto`, with 1 and with 4 threads (`bench/results/geometry_qp_2026-12-19_t1.json`
and `_t4.json`, raw samples kept), the fastest KKT arm beats PureDAQP (the faster PureQP arm on all 44
rows) by more than the A/A band (at most 0.038) on every cell, with a step within the agreement bound.
Only PureDAQP was timed: PureIPM and IPNewton fail the proofs above. Speed-up is PureDAQP time divided
by KKT time; the fastest KKT arm is `getrf!` on water and Bunch–Kaufman on benzene and tetraglycine.

The gate timed one PureQP solver, PureDAQP, because PureIPM and IPNewton failed the proofs; it ran on one
Linux machine (the Ryzen above), as the QuantumEngine speed gate needs one machine and the Mac, a second
microarchitecture, is not required. [`constrained_step`](@ref QuantumEngine.Geometry.constrained_step) and
[`constrained_step!`](@ref QuantumEngine.Geometry.constrained_step!) have no `solver` argument: the gate
chose the direct KKT solve, so the step is always that solve.

| molecule | n | speed-up, 1 thread | speed-up, 4 threads | fastest KKT arm |
|---|---|---|---|---|
| water | 9 | 3.2 to 3.4 | 3.2 to 3.5 | `kkt_getrf` |
| benzene | 36 | 1.7 to 1.8 | 1.8 | `kkt_bk` |
| tetraglycine | 93 | 1.2 to 1.3 | 1.2 to 1.3 | `kkt_bk` |

## Nudged elastic band

[`neb`](@ref QuantumEngine.Geometry.neb) relaxes a band of `nimages` images (default 7, the
endpoints included) from the straight line between two molecules
([`interpolate_images`](@ref QuantumEngine.Geometry.interpolate_images)). The endpoints must list
the same elements in the same order with one charge and multiplicity, and must differ.

Each step evaluates the interior images and takes, for each, the force of
[`neb_force!`](@ref QuantumEngine.Geometry.neb_force!): the component of `−g` perpendicular to the
improved tangent (Henkelman and Jónsson) plus the spring force `k (d_next − d_prev) τ`, with `k`
defaulting to 0.1 Ha/bohr². With `climbing`, the interior image of highest energy has no spring
force and the component of `−g` along `τ` reversed. Images move by steepest descent: `step`
(default 0.1) times the force, scaled so that no atom moves more than 0.25 bohr, for at most 30
steps, stopping when the largest interior force component is below 1e-3 Ha/bohr
([`NEBOptions`](@ref QuantumEngine.Geometry.NEBOptions)). After the last step the energies of all
images, endpoints included, are evaluated at the final geometry; the result names the image of
highest energy.

The first step also evaluates the endpoints; they do not move. One evaluator visits the images in ascending
order in the first step, in descending order in the next, and so on, so that a self-consistent field
restarted from the previous call starts at a neighboring image. Given a vector of `nimages − 2`
evaluators, one per interior image, the interior images of each step run as tasks and the result is
`==` that of one evaluator, provided an evaluator's result does not depend on its call history.
An evaluator that warm-starts a self-consistent field from its previous call gives results within
that field's convergence threshold instead.

The oracle capture `h3_neb_sto3g` (H + H2 → H2 + H, the collinear endpoints (0, 0, 0), (0, 0, 1.40), (0, 0, 5.40)
and (0, 0, 0), (0, 0, 4.00), (0, 0, 5.40) bohr, UHF/STO-3G at multiplicity 2, 5 images, climbing image, `neb_k` 0.1) does not
converge: its largest interior force component is 0.0895 Ha/bohr after its 25th step, and it ends after its 30 fixed
steps. QuantumEngine runs the same 30 steps from the same band, so the item "neb: oracle" compares the two unconverged
bands as they stand, not a minimum: the final image energies agree within 5e-5 Ha (measured 4.45e-5 Ha at the largest) and
the final geometries within 2.5e-4 Å (measured 2.14e-4 Å). The difference is the noise of 30 steps of the SCF: the oracle
stops each SCF at |ΔE| < 1e-6, where QuantumEngine's criteria also hold the commutator and the density change below 1e-5. The
Roothaan–DIIS iteration of two images of the initial band does not reach the commutator threshold in 50 iterations
(it needs 70), so the band runs with the SCF's Newton–CG switch on (`newton_below = 1e-2`, 10 iterations).

The band holds three `3 × natom` arrays per image: 6 104 bytes at benzene (`N = 12`, 7 images) and
50 456 bytes at `N = 100`, in `Float64`; a band above `memory_limit_bytes` (default `2^31`) throws
an `ArgumentError` beginning `geometry:`.

## Transition-state search

[`saddle_point`](@ref QuantumEngine.Geometry.saddle_point) searches for a first-order saddle point in
Cartesian coordinates by partitioned rational-function optimization ([`prfo_step!`](@ref QuantumEngine.Geometry.prfo_step!)),
from a Hessian that the caller supplies once (`hessian = :exact`, a callable `hessian_evaluator(mol)`) or from
the simplified Lindh model (`hessian = :model`), carried along by Bofill updates
([`bofill_update!`](@ref QuantumEngine.Geometry.bofill_update!)). The Hessian evaluator is a
callable, not a function of the `Vibrations` layer, so `Geometry` does not depend on it.

Each step works in the space orthogonal to the rigid motions and the constraint rows. The columns to remove are
the three translations and three rotations (none when a constraint freezes an atom) and the rows of the
constraints; the reduced space is spanned by the eigenvectors of their Gram matrix `C Cᵀ` whose eigenvalue is at most
`3N eps λ_max`, so the rank counts five rigid motions for a collinear molecule and no spurious zero-curvature
rotation is followed or counted. The Hessian is reduced there (`H_z = Zᵀ H Z`; the reduction also takes
masses, for the mass-weighted Hessian) and diagonalized; the Hessian is never projected. With a frozen atom the rotations about it
stay in the space; their curvature is zero.

The index of the saddle is the number of eigenvalues of the reduced Hessian below `−τ`, with
`τ = 4 eps(T) max|b|`. The residual eigenvalues of the three rotations about a frozen atom, in a model of six
atoms whose curvature on the rigid motions is zero, are at most 3.54 `eps max|b|` over 40 seeded models in both
precisions (`"saddle: index threshold"`). The search converges when the gradient in the reduced space meets
[`converged`](@ref QuantumEngine.Geometry.converged) and the index is one, under every `hessian` and `require_all`.
Where the followed mode does not already have a negative curvature (`b_p ≥ −τ`), a followed component of
the gradient with `|F_p| ≤ τ_F` counts as zero and takes no step, the other modes still stepping; `τ_F` is the
optimizer's own per-component gradient threshold `options.grad_tol`. An SCF gradient carries asymmetry of the order of
its convergence error, not of `eps`: the components that C2v makes zero in the input-path RHF gradient of water are at
most 13 `eps` (STO-3G and 6-31G, O–H 1.2 Å), but D6h benzene (RHF/STO-3G, C–C 1.42 Å, C–H 1.10 Å) carries in-plane
components of 1.7e-7 Ha/bohr, the same at 1 and 4 workers and smaller at tighter tolerances. A component that counts
as converged carries no direction, and `b_p / F_p` would turn it into a full step of the sign of the noise. For
`b_p < −τ` the step is the formula however small `F_p` is. With `hessian = :exact`, a converged gradient (the gradient
test itself, not only a small energy change) at index zero whose component along the followed mode is within `τ_F`
takes the kick: a step of `+trust` along the followed vector, signed so that the largest component of its Cartesian
form is positive. Any other converged gradient without index one ends the search with
`reason = :wrong_index` and `converged = false`; that needs no kick: index two or more, and index zero under
`hessian = :model`, where the index counts the negative eigenvalues of the Bofill-updated Lindh model and no step is
taken along a mode with zero gradient, as in the oracle (row "TS index check" of the parity page).
With a Kohn–Sham evaluator the integration grid can break a symmetry by about 1e-8 to 1e-6 Ha/bohr; that is below `τ_F` at the default threshold, so the grid does not choose the direction of a step, and a run with a tighter `grad_tol` takes that sign from the grid, which is the same on every machine, so the run is reproducible.

The result is a `SaddleResult`: the fields of `OptimizationResult` and the final Cartesian Hessian model
(`hessian`, the exact Hessian of the start carried along by the Bofill updates, so it is not the Hessian of the
final geometry) and its count `negative_eigenvalues` of eigenvalues below `−τ` in the reduced space of the final
geometry. The start of an `irc` and the index check read these two fields. This is a deviation from the
specification, which returns an `OptimizationResult`; `reason` gains the value `:wrong_index`.

[`lst_maximum`](@ref QuantumEngine.Geometry.lst_maximum) evaluates the straight line of `npoints` (default 10)
geometries between two molecules and returns the highest interior point.

Memory: a search holds ten `3N × 3N` matrices at most: six of the reduction (the eigensolver's three, the null-space basis and two
products), the Hessian, the Bofill workspace, the P-RFO workspace of the reduced space and the Hessian copied into the result; about
0.115 MB at benzene (`N = 36`) and 7.3 MB at 100 atoms (`N = 300`) in `Float64`; a search above
`memory_limit_bytes` throws an `ArgumentError` beginning `geometry:`.

## Intrinsic reaction coordinate

[`irc`](@ref QuantumEngine.Geometry.irc) follows the steepest-descent path in mass-weighted Cartesian coordinates
from a transition state, in both directions or one. Masses are `atom.mass` (amu); the caller sets them on the
molecule to match another program's masses. Lengths along the path, `s`, are in amu^½ bohr.

The transition vector `v` is the unit eigenvector of the lowest eigenvalue of the mass-weighted Hessian reduced to the
space orthogonal to the rigid motions (the reduction of the transition-state search, with the atomic masses). With
`hessian = :exact` the reduced Hessian must have an eigenvalue below `−τ` (`τ = 4 eps max|b|`, as the index of
`saddle_point`); a minimum, or a start whose only negative curvature is a rigid motion, throws an `ArgumentError`
beginning `geometry:` before `evaluator` is called. With `hessian = :model` the simplified Lindh model is positive
definite, so no such test applies and the lowest mode of the reduced model is taken.
Eigenvalues below the accuracy of the Hessian (about 1e-6 Ha/bohr² for an SCF Hessian at the default tolerances) do not decide the index
reliably; the `eigenvalues` field of the result carries the reduced Hessian's eigenvalues at the transition state.

The sign of `v` is fixed so that the first of its largest-magnitude components is positive, and the forward branch is
that direction; the coordinate `s` is negative on the backward branch. Components whose magnitudes differ from the
largest by at most a relative `1e-4` tie, and the first one decides: at a symmetric transition state equal components
differ only by the noise of the Hessian (about 1e-6 for an SCF Hessian), the choice only has to be the same on every machine, so
the tolerance lies far above that noise (item "irc: symmetric start").

The first point of a branch is `ts ± step M^(-1/2) v`. With `rule = :quadratic`, the default, each later point is
[`irc_quadratic_step!`](@ref QuantumEngine.Geometry.irc_quadratic_step!): the steepest-descent path of the quadratic model of the
energy at the point before, followed over the arc length `step`. In the eigenbasis of the reduced mass-weighted Hessian, with curvatures
`b_i` and gradient components `g_i`, the path is `x_i(t) = −(g_i / b_i)(1 − exp(−b_i t))`, formed with `expm1`, and `t` solves
`∫₀ᵗ √Σ (g_i exp(−b_i t'))² dt' = step` (5-point Gauss–Legendre panels that double in length, then Newton steps on `t`). The exact Hessian is
computed at the transition state and at every `hessian_every`-th point (default 10), and takes a Bofill update from the gradients at the
points between; the Lindh model is updated only. A point above the one before is rejected, and the step repeated once with the exact Hessian
of the point before, or from the Lindh model with a half, a quarter and an eighth of its length; a further rise, or one after a point whose Hessian is exact already, ends the branch at
the point before. So the energy falls from the first point of a branch on, except by the rounding of a last point that meets the gradient threshold. The rule adds no evaluation of the energy but those of the rejected points: its cost is one
reduction and eigendecomposition per point and the Hessians. A step ends at the minimum of the model when the model's path does, and is
then shorter than `step`; `s` is the sum of the lengths. With `rule = :euler`, the oracle's, each later point is one
Euler step `x ← x − step M^(-1) g / ‖M^(-1/2) g‖`, and the points lie at `s = ±k step`. The stop rules are the oracle's, tested after each point has been
evaluated and kept: the mass-weighted gradient norm below `grad_tol` (default 5e-4), tested from point 1 and not at the
transition state; from point 3, the energy more than `0.1 / HARTREE_TO_KCAL` Ha above that of the previous point; and
`max_points` (default 30) points. The oracle's code compares point `k` with `points[k − 2]` of its zero-based list, which is
point `k − 1`; the captured path stops this way after three points on each side.

Neither rule corrects a point back to the path. On H₃ UHF/STO-3G, from the saddle of `saddle_point` with the
exact Hessian (the forward branch, up to `s` = 6), `‖g‖` the mass-weighted gradient norm
in Ha/(amu^½ bohr):

| rule | `step` (amu^½ bohr) | points | first point above the one before | points above the one before | end of the branch |
|:--|--:|--:|--:|--:|:--|
| `:quadratic` | 0.1 (default) | 27 | none | 0 | `:gradient`, E = −1.583942 Ha |
| `:euler` | 0.1 (default) | 21 | 15 | 4 | `:energy_rise`, E = −1.577119 Ha, `‖g‖` = 5.6e-2 |
| `:euler` | 0.05 | 120 (`max_points = 120`) | 27 | 34 | `:max_points`, E = −1.582822 Ha, `‖g‖` = 2.8e-2 |
| `:euler` | 0.02 | 300 (`max_points = 300`) | 91 | 57 | `:max_points`, E = −1.583704 Ha, `‖g‖` = 1.1e-2 |

The quadratic rule ends at H₂ + H: at the default step the shorter H–H distance is 1.346 bohr, that of the optimized H₂ ("Input files"),
and the other 5.07 bohr. The item
"irc: h3" checks the default path.

HCN → HNC (RHF/STO-3G) follows a bend beside stiff stretches, with unequal masses; its branches end at −91.675209 and −91.644437 Ha. The table
compares the ways to renew the Hessian on both systems: per branch the exact Hessians (that of the transition state included), the rejected points and the
largest energy difference from a reference path at equal `s` (the exact Hessian at every point, a step of 0.0025). Every branch of the table ends by the
gradient rule without an energy rise.

| system, branch | `step` | on a rise only (`hessian_every = 0`) | every 10 points (default) | every 5 points |
|:--|--:|:--|:--|:--|
| H₃, either | 0.1 | 1 Hessian, 0 rejected, 4.1e-4 Ha | 3 Hessians, 4.1e-4 Ha | 6 Hessians, 4.1e-4 Ha |
| H₃, either | 0.2 | 1 Hessian, 0 rejected, 3.2e-3 Ha | 2 Hessians, 3.2e-3 Ha | 3 Hessians, 3.2e-3 Ha |
| to HCN | 0.1 | 2 Hessians, 1 rejected, 4.3e-5 Ha | 4 Hessians, 4.7e-5 Ha | 8 Hessians, 4.5e-5 Ha |
| to HNC | 0.1 | 2 Hessians, 1 rejected, 2.1e-5 Ha | 5 Hessians, 3.6e-5 Ha | 9 Hessians, 3.5e-5 Ha |
| to HCN | 0.2 | 2 Hessians, 1 rejected, 2.1e-4 Ha | 2 Hessians, 2.1e-4 Ha | 4 Hessians, 2.3e-4 Ha |
| to HNC | 0.2 | 1 Hessian, 0 rejected, 1.4e-3 Ha | 3 Hessians, 2.5e-4 Ha | 5 Hessians, 2.5e-4 Ha |

These are two small systems. On them a renewal on a rise alone is as close as the others at the default step, but at a step of 0.2 it leaves the path to HNC by five times more
without a rise that would show it; every 10 points is as close as every 5. An exact Hessian costs many gradients on a large molecule, where
`hessian_every = 0` keeps only the renewals on a rise.

Time of a whole path, both branches, at one thread and a step of 0.1 (2 GHz clock lock, median of 5; the part of the Hessians in brackets):

| system | `:euler` | `hessian_every = 0` | 10 (default) | 5 |
|:--|--:|--:|--:|--:|
| H₃ | 54.5 ms (3) | 64.8 ms (8) | 81.6 ms (23) | 100 ms (48) |
| HCN | 3.15 s (0.09) | 2.83 s (0.26) | 3.14 s (0.68) | 3.81 s (1.34) |

The updates alone are not enough: late on the path to HNC the updated Hessian has a curvature of −0.049 Ha/(amu bohr²) where the exact one has
0.025, and without a renewal or a rejection both branches of HCN at a step of 0.1 run past their minima and stop by the energy-rise rule. The Euler rule takes 37 points to HCN and 60 to HNC at that
step, with 2 and 5 rises, and reaches neither minimum. The item "irc: hcn" checks the default path and that with `hessian_every = 0`.

Where the energy of the Euler path zigzags the shorter H–H distance alternates between successive points, between 1.28 and 1.42 bohr at a step
of 0.1 and between 1.31 and 1.38 bohr at 0.05, and `‖g‖` stays near 5.6e-2 and 2.9e-2. No Euler path of the table reaches
the gradient threshold; at a step of 0.02 the energy falls at each of the first 90 points, of which the item "irc: h3" checks 40.

The path of an [`IRCResult`](@ref QuantumEngine.Geometry.IRCResult) runs from the end of the backward branch through the
transition state to the end of the forward branch, one array per quantity, with `ts_index` the index of the transition state
and `reasons` the cause of each branch's stop (`:none` for a branch not followed). The mass-weighted gradient norm of each
point, `gnorms`, is stored because the profile file holds it. [`write_irc_xyz`](@ref QuantumEngine.Geometry.write_irc_xyz) and
[`write_irc_csv`](@ref QuantumEngine.Geometry.write_irc_csv) write the oracle's files byte for byte: from the values the capture
`h3_irc_sto3g` holds they reproduce its `irc_path.xyz` and `irc_profile.csv` exactly (item "irc: files").

An evaluator that carries state (an SCF started from the previous geometry's density) can land in a higher state after a long walk, so before every branch but the first `irc` evaluates the transition state again with that branch's evaluator and throws a `geometry:` error when its energy differs from the first evaluation's by more than `energy_tol` (default 1e-6 Ha). With `branch_evaluator`, a function of no arguments returning a new evaluator, each branch takes a new evaluator, so no state is shared between branches (item "irc: branch state").

The capture's path is not a reaction path (row "the IRC transition vector" of the parity page), so the comparison with it
(item "irc: oracle") covers the energy and the mass-weighted gradient norm at the saddle.

Memory: a path holds, per point, a `3 × natom` geometry, an energy, a gradient norm and a coordinate, `8 (3 natom + 3)` bytes in
`Float64` (`2 max_points + 1` points at most); the step itself allocates nothing.

## Input files

[`optimize_from_input`](@ref QuantumEngine.Geometry.optimize_from_input) and
[`neb_from_input`](@ref QuantumEngine.Geometry.neb_from_input) run the geometry job an input file describes: the
library path of the command-line subcommands. The method, basis set, SCF tolerances, J/K path (density fitting where the
input asks for it, else the packed exact path while its integral storage fits `memory_limit_bytes`) and the
`freeze_atom`, `freeze_bond`, `freeze_angle` and `freeze_dihedral` constraints come from the input, as the SCF and the
force output read them; the inputs whose gradient is not built (correlated methods other than MP2 and the double hybrids, either of these in a solvent, a field, a Hubbard U, a restricted
open-shell reference) throw `NotImplemented`, or an `ArgumentError` for a field, a Hubbard U, a smearing or that reference with MP2 or a double hybrid, before any SCF. `optimize_from_input` takes MP2 and the double hybrids; `neb_from_input` and the other input jobs do not.
Every job of an input file runs the reference and starts from the `guess` that the energy of the same input takes: the optimization, the band, the transition-state search, the
reaction path, the frequencies and the dynamics. So `uhf` on a singlet runs unrestricted. Only the energy and the gradient restart from a
checkpoint; the other jobs throw an `ArgumentError` for `load_checkpoint`. `optimize_from_input` takes the optimizer as an argument
(`RICOptimizer` by default, the oracle's `CartesianBFGS` with `OptimizationOptions(; require_all = false)` for its
criteria).

The logs of the runs of an input begin with the oracle's summary of the input and its table of the start geometry ([`log_summary`](@ref QuantumEngine.Input.log_summary)).
The oracle names its files from the log: `<name>.log` holds the `[OPT] Step` lines (`optimize_from_input` writes the same lines to
the input's `output` or `<input>.log`) and the band is `<name>.neb.xyz`, one frame per image with the comment
`NEB Image E=<energy>`. The log of `neb_from_input` holds one line per step, `NEB step`, with the highest energy of the band and the largest force
component, then the energies of the images and the barrier. The logs of these runs end, at verbosity 1 and above, with the total energy (of the highest image, of the transition state), the number of worker threads and the names of the other files.
After `opt`, `ts` and `neb` the tables of a single point stand below the energy: the coordinates, the orbital energies, the charges, the spin populations and the dipole moment
([`write_results`](@ref QuantumEngine.SCF.write_results)). They come from the self-consistent field of the last evaluation at that geometry, which the evaluator keeps; no further one runs. When an end point of a band is its highest image, only its coordinates
are printed: its evaluator has gone on to the next image. The oracle's optimization writes no trajectory; `optimize_from_input` writes its frames to
`<name>.xyz` as `write_trajectory_frame` does.

[`ts_from_input`](@ref QuantumEngine.Vibrations.ts_from_input) and
[`irc_from_input`](@ref QuantumEngine.Vibrations.irc_from_input) run the inputs with `run ts` and `run irc`. They belong to
`Vibrations`, whose exact Hessian both start from; it is available to an input with Hartree–Fock or with Kohn–Sham without a second-order term, density-fitted or not and in a solvent or not, and any other
method throws `NotImplemented` before any SCF unless `hessian = :model` is asked for. `ts_from_input` takes the input's
`max_iterations` as the number of steps, as the oracle does, and writes the log and the frames `optimize_from_input` writes.
`irc_from_input` takes `irc_step_size`, `irc_max_points` and `irc_direction` and writes the oracle's `<name>_irc_path.xyz` and
`<name>_irc_profile.csv`, and a log with the settings of the path, one line per point (the branch, the coordinate `s` and the energy) and the table of the profile; it refuses an input with constraints. Both turn the SCF's Newton-CG switch on for an open-shell molecule,
as the band does.

The oracle captures `h2_opt` and `water_pbe_631g_opt_1e10` are optimizations by Cartesian BFGS at the oracle's criteria, and
the items "h2 opt: oracle" and "water pbe opt: oracle path" run `CartesianBFGS` with `require_all = false` on the capture
inputs. H2 reproduces the capture: 5 steps, the energies within 4.8e-11 Ha of the capture's and the printed gradient norms
identical digit for digit, the bond length 1.34601077 bohr. Water PBE/6-31G takes the capture's 4 steps; its energies lie
within 5.2e-6 Ha of the capture's (1.5e-6 at the shared first geometry, from the angular grid), its gradient norms within
4.9e-5 Ha/bohr, and its final geometry within 4.3e-5 Å of the capture's: the rows `dft_closed.energy` (1e-5 Ha) and
`gradient.norm` (5e-5 Ha/bohr) of `tolerances.toml`. `RICOptimizer` at the same criteria takes 4 steps as well and ends at an
energy within the same row. At QuantumEngine's own criteria (`require_all = true`) both optimizers converge to a minimum at or
below the oracle path's energy within the row, with O–H and H–O–H within 7e-4 bohr and 0.07° of the oracle's unconverged
geometry.

## Log line and trajectory

[`write_opt_line`](@ref QuantumEngine.Geometry.write_opt_line) writes the oracle's
`[OPT] Step %3d: E = %17.10f |grad| = %.3e` line with the oracle's exponent spelling (`1.411e-1`).
[`write_trajectory_frame`](@ref QuantumEngine.Geometry.write_trajectory_frame) writes one xyz frame
per step with the comment `E = <energy>`.

## The oracle's geometry code

Read at the oracle commit 8871d5f1; paths are relative to its `src/`. Each fact is cited by file and
line there, with what QuantumEngine does with it; a deviation names its row in
[Parity with the oracle](parity.md).

| oracle fact | where (file:line) | QuantumEngine |
|:--|:--|:--|
| `OptimizationMethod` has `SteepestDescent`, `BFGS`, `LBFGS { m }`, `RedundantInternalBFGS` | `optimization/optimizer.rs:25-31` | ports `RICOptimizer`, `CartesianBFGS`, `CartesianLBFGS`; no steepest-descent type |
| `SteepestDescent` runs as BFGS | `optimization/optimizer.rs:229-235` (`:231`) | not needed (no such name) |
| defaults: redundant-internal method, 100 steps, `grad_tol` 4.5e-4, `energy_tol` 1e-6, `step_tol` 1.8e-3 (never read) | `optimization/optimizer.rs:43-55` | ports the numbers (`OptimizationOptions`); `step_tol` is read when `require_all = true` |
| the `optimize` command runs Cartesian BFGS, 100 steps, `grad_tol` 4.5e-4 | `runners/geom_opt.rs:19-28` | ports `CartesianBFGS`; `RICOptimizer` is the default (row "a constrained optimization") |
| convergence of the redundant-internal arm: `f < 1e11 && ((g_max < grad_tol && g_rms < grad_tol) \|\| (step > 1 && \|ΔE\| < energy_tol))` at the top of each pass | `optimization/optimizer.rs:199-207` (`:204`) | ports with `require_all = false`; deviates by default (row "the convergence test") |
| convergence of the Cartesian arm: `f < 1e11 && norm(g) < grad_tol` before and after each step | `optimization/driver.rs:44`, `:50`, `:60`, `:66` | ports with `require_all = false` |
| a failed SCF returns the penalty (1e12, 1e6 per component); `f < 1e11` guards the test | `optimization/optimizer.rs:101-110`, `:269-276` | deviates (row "an evaluator that fails during `optimize`") |
| the restore inside the energy closure on every evaluation (5 iterations, 1e-6 absolute), 20 at the start and the end | `optimization/optimizer.rs:85-87`, `:186`, `:266` | ports the restore of each line-search trial; deviates in the tolerance (row "the restore of a constraint without a target") |
| the restore after each redundant-internal step reads constraints that were never initialized | `optimization/optimizer.rs:216-222` | not needed (QuantumEngine solves a constrained step) |
| the gradient projected onto the constraints in the closure | `optimization/optimizer.rs:168-171`; `optimization/constraints.rs:103-162` | ports for the convergence test and the log (rows "a constrained optimization", "… with `CartesianBFGS`") |
| frozen atoms in the Cartesian path: their rows and columns of `H0⁻¹` zeroed | `optimization/optimizer.rs:237-248` (`:238`) | deviates: three unit constraint rows per frozen atom (row "a constrained optimization with `CartesianBFGS`") |
| the net translation removed from the gradient when no atom is frozen | `optimization/optimizer.rs:152-166` | deviates (row "the net force of an evaluator's gradient in `optimize`") |
| D3 added inside the optimizer with the `pbe` parameters | `optimization/optimizer.rs:138-148`; `runners/geom_opt.rs:25` | deviates: the evaluator adds it with the parameters of the functional in use |
| the PT2 gradient of MP2 and double-hybrid runs added inside the optimizer | `optimization/optimizer.rs:112-136` | deviates: `MP2Evaluator` gives the gradient of the energy it returns ([Correlation](correlation.md), "The oracle's double-hybrid gradient") |
| primitives: stretch, bend (vertex `j`), torsion; values by `eval` | `optimization/redundant_internals.rs:10-76` | ports (`Primitive`, `primitive_values!`) |
| stretch and bend rows in closed form, bend clamp and skip; torsion rows by central differences (step 1e-5) | `optimization/redundant_internals.rs:78-141` (`:124`) | deviates (row "the B-matrix rows of the primitives") |
| radii (Å) H 0.31, C 0.76, N 0.71, O 0.66, F 0.57, S 1.05, Cl 1.02, otherwise 1.0 | `optimization/redundant_internals.rs:151-163` | ports (`_bond_radius`) |
| a pair is bonded below `1.30 (R_i + R_j)` | `optimization/redundant_internals.rs:172-173` | ports |
| a bend is kept for 20° < θ < 175° | `optimization/redundant_internals.rs:195` | ports |
| torsions are never generated | `optimization/redundant_internals.rs:147-212` | deviates (row "the primitives of the redundant internals") |
| all pairs as stretches when nothing else was generated | `optimization/redundant_internals.rs:202-209` | ports |
| `G = B Bᵀ`, SVD pseudo-inverse with the absolute cutoff 1e-7, `B⁺ = Bᵀ G⁺` | `optimization/redundant_internals.rs:242-260` (`:249`) | ports (a Cholesky inverse first when it is accepted) |
| a rank-deficient `B` used without a test | `optimization/redundant_internals.rs:243-260` | deviates (row "a molecule whose primitives span fewer …") |
| the inverse Hessian 2.0 / 5.0 / 8.0 per kind, installed only when the count differs from `3N` | `optimization/ric_bfgs.rs:16-25`, `:40-50` (`:44-46`) | ports the values; deviates in the restart (row "the inverse Hessian of `RICOptimizer` …") |
| step caps 0.30 (stretch) and 0.50, the step scaled by the largest ratio | `optimization/ric_bfgs.rs:60-74` (`:64-65`) | ports |
| the back-transformation: at most 10 iterations, `B` rebuilt each iteration, `‖Δq‖ < 1e-6` | `optimization/ric_bfgs.rs:78-99` | ports (`back_transform!`) |
| the line search along the back-transformed Cartesian direction from α = 1 | `optimization/ric_bfgs.rs:101-106` | ports |
| the primitives rebuilt each step; the update skipped unless `sᵀy > 1e-8` | `optimization/ric_bfgs.rs:37`, `:113-127` | ports |
| the simplified Lindh Hessian `0.45 exp(−0.529177 (r − R_i − R_j))`, translational invariance, `+0.05` on the diagonal | `optimization/lindh.rs:39-110` | ports (`:lindh_simplified`) |
| the Lindh radii (Å, Z ≤ 48, 1.5 above), converted with 0.529177210903; the `0.529177` of the exponent is per bohr | `optimization/lindh.rs:7-36`, `:49` | ports |
| the Lindh (1995) model with its parameter tables | not in the oracle (the file cites the paper; the code is the simplified form) | not implemented |
| BFGS: reset when `gᵀp ≥ 0`, 0.10 bohr per-atom cap, update when `sᵀy > 1e-10` | `optimization/bfgs.rs:11-85` | ports (`CartesianBFGS`) |
| L-BFGS: two-loop recursion, `H₀ = I`, no curvature check, no cap, `m` without a default | `optimization/lbfgs.rs:8-65` | ports; `m = 10` by default (row "the L-BFGS history length") |
| Armijo line search, c₁ = 1e-4, quadratic backtracking clamped to [0.1 α, 0.5 α], stop below α = 1e-4 | `optimization/line_search.rs:11-34` | ports |
| constraint kinds and targets (bond in bohr, angles in degrees in the input) | `optimization/constraints.rs:16-27`; `input/parser.rs:421-453` | ports |
| a constraint without a target takes the current value at every call | `optimization/constraints.rs:82-92` | deviates (row "the restore of a constraint without a target") |
| the restore: Newton step `−Bᵀ (B Bᵀ)⁻¹ r`, dihedral residual wrapped into (−π, π] | `optimization/constraints.rs:166-236` | ports (`restore_constraints!`) |
| `penalty_energy_and_grad`, called by nothing | `optimization/constraints.rs:239-271` | not needed |
| NEB: `spring_k` 0.1, 7 images, climbing image on | `optimization/neb.rs:20-37`; `input/types.rs:243-245` | ports |
| the improved tangent with energy weighting | `optimization/neb.rs:128-165` | ports (`neb_force!`) |
| perpendicular true force plus spring `k (d_next − d_prev) τ`; climbing image `F − 2 (F·τ) τ` at the highest interior energy | `optimization/neb.rs:83-122` | ports |
| images evaluated in parallel, each SCF warm-started from its image | `optimization/neb.rs:49-72` | ports with one evaluator per image (row "the NEB of an input") |
| the driver: 30 steps of 0.1, per-atom cap 0.25 bohr, `max \|F\| < 1e-3` after the move, a final SCF of every image | `optimization/neb.rs:194-273`; `runners/geom_opt.rs:159` | ports (`NEBOptions`) |
| the initial band by linear interpolation (`linear_synchronous_transit`; `interpolate_geometries` is the same formula and has no caller) | `optimization/synchronous_transit.rs:6-27`; `optimization/neb_utils.rs:4-26`; `runners/geom_opt.rs:145` | ports (`interpolate_images`) |
| `[OPT] Step %3d: E = %17.10f \|grad\| = %.3e` on every evaluation | `io/writer.rs:55-56`; `optimization/optimizer.rs:175` | ports the bytes; deviates in writing one line per step (row "the `[OPT] Step` line") |
| output files: no trajectory; the NEB path `<base>.neb.xyz` | `runners/geom_opt.rs:196-198` | ports the NEB file; adds a trajectory (row "the files of `optimize_from_input`") |

### Transition states and the IRC

The same commit, same conventions. "Port", "deviation" and "not needed" refer to `saddle_point`,
`irc` and `lst_maximum`; a deviation names its row in [Parity with the oracle](parity.md).

| oracle fact | where (file:line) | QuantumEngine |
|:--|:--|:--|
| the TS search starts from the simplified Lindh Hessian (the model, not its inverse) of the input geometry, projected `P H P` with `P` the complement of the 3 translations and 3 rotations about the unweighted centroid (Gram–Schmidt, columns below 1e-8 dropped) | `optimization/optimizer.rs:375-377`, `:555-613` | `hessian = :model` ports the start Hessian; the reduction replaces the projection (row "rigid motions in the TS search and the IRC") |
| trust radius 0.1 at the start | `optimization/optimizer.rs:364` | ports |
| ratio `ΔE_actual / ΔE_predicted`, `ΔE_predicted = gᵀh + ½ hᵀHh` with the Cartesian model `H` | `optimization/optimizer.rs:463`, `:482-486` | ports, the predicted change formed in the reduced eigenbasis (the same number) |
| trust update: halve if the ratio is below 0.25 or above 2; double (at most 0.3) if it lies in (0.75, 1.25) and the step is longer than 0.9 times the trust radius; otherwise unchanged | `optimization/optimizer.rs:487-491` | ports (`_trust_update`) |
| every step accepted; no rejection or retry | `optimization/optimizer.rs:466-499` | ports |
| convergence: `‖g‖ < grad_tol` on the unprojected Cartesian gradient, tested before each step; no index check | `optimization/optimizer.rs:412-422` | ports with `require_all = false`; adds the index check (row "TS index check") |
| near-zero modes: eigenvalues with `\|b\| ≤ 1e-7` dropped, both in the driver and in the step | `optimization/optimizer.rs:399-403`; `optimization/eigenvector_following.rs:29-36` | deviates: the rigid motions are removed by rank, not by an eigenvalue cutoff (row "rigid motions in the TS search and the IRC") |
| mode choice: the lowest kept mode at step 0, then the kept mode of largest `\|overlap\|` with the previous followed eigenvector | `optimization/optimizer.rs:424-449` | ports (D2 of the plan) |
| maximized mode: `σ = (b + √(b² + 4F²))/2`, `h = −F/(b − σ)`, skipped when `\|b − σ\| ≤ 1e-14` | `optimization/eigenvector_following.rs:57-67` | ports the root in its cancellation-free form; `|F_p| ≤ τ_F` takes the climbing kick only when the caller asks for it (`saddle_point` with `hessian = :exact`) |
| minimized modes: `α` the lowest eigenvalue of the bordered matrix of the other kept modes, `h_i = −F_i/(b_i − α)`, skipped when `\|b_i − α\| ≤ 1e-14` | `optimization/eigenvector_following.rs:69-91` | ports; `α` from its secular equation, not a dense eigensolve |
| the step scaled to the trust radius when longer | `optimization/eigenvector_following.rs:96-100` | ports |
| a NaN step or one shorter than 1e-12 ends the search unconverged | `optimization/optimizer.rs:458-461` | deviates: a zero step at an index-one point is convergence of the step; the evaluator result decides (row "TS index check") |
| the Hessian update: `ξ = Δg − H s`, `ζ = 1 − (ξᵀs)²/((sᵀs)(ξᵀξ))`, `H ← (1 − ζ) H_P + ζ H_PSB` with `H_P = H + ξξᵀ/(ξᵀs) − (Hs)(Hs)ᵀ/(sᵀHs)` and the PSB update; unchanged when `sᵀs < 1e-12`, `\|ξᵀs\| < 1e-12`, `ξᵀξ < 1e-12`, `\|sᵀHs\| < 1e-12` or the result holds a NaN | `optimization/optimizer.rs:519-553` | deviates: Bofill's mix of SR1 and PSB with weight `φ = 1 − ζ` on SR1 (S3); the oracle's first term is SR1 minus `(Hs)(Hs)ᵀ/(sᵀHs)` (row "the Hessian update of the TS search") |
| the update is skipped after the last step | `optimization/optimizer.rs:498-501` | not needed (the last update is never read) |
| each SCF of the search starts from the core guess, not the previous density | `optimization/optimizer.rs:476-477` | QuantumEngine's evaluator decides (06) |
| `run ts`: `max_steps` = the input's `max_iterations` (default 50), `grad_tol` 5e-4, the other options at their defaults; no LST step; the final SCF and the exports only when converged; no trajectory file | `runners/geom_opt.rs:88-130`; `input/types.rs:238` | ports the options; adds the trajectory (row "the files of `ts_from_input`") |
| `find_lst_maximum`: the highest energy of a given path (all points, endpoints included), each SCF from the previous density, grid level 0 | `optimization/synchronous_transit.rs:36-63` | `lst_maximum` ports the maximum over the interior points of a `npoints` band; no caller in the oracle |
| IRC defaults: step 0.10 amu^½ bohr, 30 points per direction, `grad_tol` 5e-4, both directions | `optimization/irc.rs:43-52`; `input/types.rs:282-284` | ports |
| IRC masses from the element symbol (`atomic_mass`) | `optimization/irc.rs:192` | ports through `atom.mass` (D7) |
| the transition vector: the lowest eigenvector of the mass-weighted simplified Lindh model at the start, unprojected, its sign as the eigensolver returns it | `optimization/irc.rs:136-170`, `:202-207` | deviates: the reduced mass-weighted exact Hessian by default, the model with `hessian = :model`, the sign fixed (row "the IRC transition vector") |
| the first point at `±s M^{-1/2} v`; then `x ← x − s g/(m ‖M^{-1/2} g‖)` | `optimization/irc.rs:227-236`, `:76-109`, `:276-282` | ports the first point; the later steps with `rule = :euler` (`irc_step!`), the default is the quadratic rule (row "the IRC step rule") |
| stop rules, tested at each point from point 1: `‖M^{-1/2} g‖ < grad_tol`; from point 3, the energy more than 0.1 kcal/mol above the previous point (`points[step − 2]` is point `step − 1`); at most `max_points` | `optimization/irc.rs:238-274` | ports (D7) |
| each IRC SCF starts from the previous point's density | `optimization/irc.rs:224`, `:239-240` | QuantumEngine's evaluator decides (06) |
| the path: backward points reversed, the TS, forward points | `optimization/irc.rs:301-309` | ports (D8) |
| `run irc` files `<base>_irc_path.xyz` (Å, `"{:2} {:14.8} {:14.8} {:14.8}"`, comment `IRC Step …`) and `<base>_irc_profile.csv` (header `step,s_amu_half_bohr,energy_hartree,delta_energy_kcal_mol,grad_norm_mw`, rows `"{},{:.6},{:.12},{:.6},{:.8e}"`) | `optimization/irc.rs:344-368`; `runners/geom_opt.rs:246-261` | ports (`write_irc_xyz`, `write_irc_csv`) |
| the P-RFO unit test: `E = −x² + y²` at (1, 1), `g = (−2, 2)`, `H = diag(−2, 2)`, mode 0, trust 1.0, both step components −0.61803 ± 1e-4 | `tests/gradients_opt/test_ts_neb_core.rs:5-34` | `"prfo: oracle 2d model"` |
| no TS test on a molecule; the IRC test runs H2 at 1.6 bohr forward only | `tests/gradients_opt/test_irc_and_constraints.rs:106-156` | not needed; the H3 items cover both |

### Sources of the transition-state and IRC formulas

The primary papers below are behind paywalls and were not read; each formula rests on the open
secondary source named with it and on the closed-form tests of `test/geometry_prfo_tests.jl`.

- **S1, P-RFO.** A. Banerjee, N. Adams, J. Simons, R. Shepard, J. Phys. Chem. 89, 52–57 (1985),
  doi:10.1021/j100247a015; J. Baker, J. Comput. Chem. 7, 385–395 (1986),
  doi:10.1002/jcc.540070402. Read: the Q-Chem manual, section "Eigenvector-Following"
  (manual.q-chem.com/5.1/sect-ef.html), Eqs. (A.10)–(A.13): `λ_p` the highest root of the 2 × 2
  bordered problem (A.11) of the maximized mode, `(b_p + √(b_p² + 4F_p²))/2`, and `λ_n` the lowest
  root of the bordered problem (A.12) of the minimized modes. The manual's (A.13) prints the
  minimized-mode sum with a sign whose Newton limit is uphill; the step used is `−F_i/(b_i − λ_n)`,
  the oracle's (`optimization/eigenvector_following.rs:88`).
- **S2, mode following by maximum overlap.** Baker 1986; read in the same manual section. The
  oracle follows the same rule (`optimization/optimizer.rs:424-449`).
- **S3, Bofill update.** J. M. Bofill, J. Comput. Chem. 15, 1–11 (1994),
  doi:10.1002/jcc.540150102. Read: `H + φ ΔH_SR1 + (1 − φ) ΔH_PSB`,
  `φ = (ξᵀs)²/((ξᵀξ)(sᵀs))`, `ξ = y − Hs`, in the documentation source of pysisyphus
  (`optimizers/hessian_updates.py`, `bofill_update`) and in the inverse form of Levi et al.,
  arXiv:2006.15922 (equations `eq:Bofill1`, `eq:Bofill2`), which agree.
- **S4, IRC.** K. Fukui, Acc. Chem. Res. 14, 363–368 (1981), doi:10.1021/ar00072a001: the
  steepest-descent path in mass-weighted Cartesians from the saddle. `s` is in amu^½ bohr with
  `atom.mass` in amu; 0.1 kcal/mol is converted with `Units.HARTREE_TO_KCAL`.
- **S5, trust radius.** The oracle's constants (`optimization/optimizer.rs:364`, `:486-491`); no
  outside source.

### Oracle changes since 4a78a1d

`git diff 4a78a1d 8871d5f1 -- src/optimization` touches four files; none changes a minimization or the
NEB.

| change | where at 8871d5f1 | effect on QuantumEngine |
|:--|:--|:--|
| `calculate_prfo_step` diagonalizes with `faer_symmetric_eigen_dmatrix` | `optimization/eigenvector_following.rs:1`, `:25-26`, `:80-82` | none here (P-RFO is not built) |
| `write_irc_xyz` writes Å | `optimization/irc.rs:344-353` | none (the writers format Å) |
| `optimize_geometry` reports a user cancellation | `optimization/optimizer.rs:176-178` | none |
| `optimize_saddle_point` prints with `println!` | `optimization/optimizer.rs:408-492` | none here |
| `find_lst_maximum` no longer adds the nuclear repulsion | `optimization/synchronous_transit.rs:52` | none here |
| `runners/geom_opt.rs` replaces `src/engine/geometry.rs`; its constants are unchanged | `runners/geom_opt.rs:19-28`, `:145`, `:159`, `:196` | none |

## Speed against the oracle

`oracle_gate.jl measure --kernels lindh,ric_build,ric_backtransform,constraint_step,opt_total` times
QuantumEngine's geometry kernels against the oracle's cached timings of the same kernels
(`bench/oracle_harness`, kept in `bench/results/oracle_cache`). The statistic is the median of
per-call times, QuantumEngine pooled over 3 rounds of 10 calls in one warm process per thread count
(Chairmarks, a warm-up call first, `--check-bounds=auto`, one BLAS thread for the serial kernels), the
oracle's from the cached process of the build with the lower median. The raw samples are in
`bench/results/oracle_gate_geometry_2026-12-21.json`; the clock was locked at 2000 MHz on every CPU of
the Linux timing host (AMD Ryzen AI 7 350), verified before and after. The speed-up is the oracle's
median over QuantumEngine's. Each kernel's `check` agrees with the oracle's within the gate's
`TOL_CHECK` (a relative 1.256e-8), except `opt_total`, whose two optimizers stop at
different points: their final energies agree within 1e-6 Ha, the energy change both stopping rules
accept (measured 2.4e-9 Ha apart).

What each QuantumEngine call does (`bench/geometry_arm.jl`, strict under `StrictModeTest`):

  - `lindh`: `model_hessian!` with `Val(:lindh_simplified)` and the Cholesky inverse of it;
    the count is `3N`.
  - `ric_build`: `internals(mol; torsions = false)` (the oracle's primitives, `count` the number of
    primitives), with B and B⁺. The oracle's `RedundantInternalCoordinates::build` does the same work:
    it generates the primitives, their values and B-matrix, and the pseudo-inverse of `G = B Bᵀ` (an
    SVD, cutoff 1e-7), allocating all of them in the call. `ginverse!` tries a Cholesky inverse of `G`
    first when the primitives are no more than the internal degrees of freedom, and accepts it when
    `1 / ‖G⁻¹‖_F` exceeds the cutoff (a lower bound on the smallest eigenvalue); otherwise the
    eigendecomposition runs. `RedundantInternals` takes its eleven arrays from one block of memory.
  - `ric_backtransform`: `back_transform!` of `dq = B dx`, `dx_k = 0.01 sin(k + 1)` bohr, on a fresh
    copy of the starting geometry, 10 iterations at most.
  - `constraint_step`: `constraint_rows!`, `range_space_step!` (the constrained step from the inverse
    Lindh Hessian, an `m × m` solve) and `restore_constraints!` (10 iterations, 1e-6) on the geometry
    displaced by `0.02 sin(k + 1)` bohr, with the gradient `0.01 cos(k + 1)`; the oracle projects the
    gradient and restores.
  - `opt_total`: `optimize` of H2 RHF/STO-3G from ±0.8 bohr on z with `scf_convergence` 1e-6, against the
    oracle's Cartesian BFGS. `RICOptimizer` and `CartesianBFGS` at their default criteria are gated;
    `CartesianLBFGS` is reported; `CartesianBFGS` with `require_all = false` is reported and must take the
    5 evaluations of the oracle's run (checked on every call).

| kernel | case | n | threads | QuantumEngine median | oracle median | speed-up | status |
|:--|:--|--:|--:|--:|--:|--:|:--|
| lindh | water | 9 | 1 | 1.79 µs | 1.9 µs | 1.06 | gated |
| lindh | water | 9 | 4 | 1.53 µs | 1.83 µs | 1.19 | gated |
| lindh | benzene | 36 | 1 | 25.17 µs | 45.05 µs | 1.79 | gated |
| lindh | benzene | 36 | 4 | 25.41 µs | 42.8 µs | 1.68 | gated |
| lindh | tetraglycine | 93 | 1 | 183.97 µs | 414.72 µs | 2.25 | gated |
| lindh | tetraglycine | 93 | 4 | 184.62 µs | 422.99 µs | 2.29 | gated |
| ric_build | water | 3 | 1 | 2.1 µs | 2.26 µs | 1.08 | gated |
| ric_build | water | 3 | 4 | 2.14 µs | 2.27 µs | 1.06 | gated |
| ric_build | benzene | 30 | 1 | 82.3 µs | 106.73 µs | 1.3 | gated |
| ric_build | benzene | 30 | 4 | 84.09 µs | 106.59 µs | 1.27 | gated |
| ric_build | tetraglycine | 79 | 1 | 807.37 µs | 1.32 ms | 1.63 | gated |
| ric_build | tetraglycine | 79 | 4 | 792.37 µs | 1.36 ms | 1.72 | gated |
| ric_backtransform | water | 3 | 1 | 4.88 µs | 7.24 µs | 1.48 | gated |
| ric_backtransform | water | 3 | 4 | 4.82 µs | 7.25 µs | 1.5 | gated |
| ric_backtransform | benzene | 30 | 1 | 700.84 µs | 1.12 ms | 1.6 | gated |
| ric_backtransform | benzene | 30 | 4 | 703.11 µs | 1.12 ms | 1.6 | gated |
| ric_backtransform | tetraglycine | 79 | 1 | 6.54 ms | 13.06 ms | 2.0 | gated |
| ric_backtransform | tetraglycine | 79 | 4 | 6.61 ms | 12.74 ms | 1.93 | gated |
| constraint_step | water | 1 | 1 | 496 ns | 682 ns | 1.38 | gated |
| constraint_step | water | 1 | 4 | 641 ns | 696 ns | 1.09 | gated |
| constraint_step | water | 3 | 1 | 1.81 µs | 1.97 µs | 1.09 | gated |
| constraint_step | water | 3 | 4 | 1.78 µs | 1.9 µs | 1.07 | gated |
| constraint_step | benzene | 1 | 1 | 997 ns | 1.54 µs | 1.55 | gated |
| constraint_step | benzene | 1 | 4 | 961 ns | 1.59 µs | 1.65 | gated |
| constraint_step | benzene | 3 | 1 | 2.02 µs | 4.15 µs | 2.05 | gated |
| constraint_step | benzene | 3 | 4 | 1.98 µs | 4.06 µs | 2.05 | gated |
| constraint_step | benzene | 6 | 1 | 3.63 µs | 6.46 µs | 1.78 | gated |
| constraint_step | benzene | 6 | 4 | 3.55 µs | 6.63 µs | 1.87 | gated |
| constraint_step | benzene | 12 | 1 | 8.12 µs | 12.63 µs | 1.56 | gated |
| constraint_step | benzene | 12 | 4 | 8.41 µs | 12.43 µs | 1.48 | gated |
| constraint_step | tetraglycine | 1 | 1 | 2.68 µs | 3.62 µs | 1.35 | gated |
| constraint_step | tetraglycine | 1 | 4 | 2.57 µs | 4 µs | 1.56 | gated |
| constraint_step | tetraglycine | 3 | 1 | 3.96 µs | 10.27 µs | 2.6 | gated |
| constraint_step | tetraglycine | 3 | 4 | 3.8 µs | 10.16 µs | 2.67 | gated |
| constraint_step | tetraglycine | 6 | 1 | 5.82 µs | 11.98 µs | 2.06 | gated |
| constraint_step | tetraglycine | 6 | 4 | 6.05 µs | 11.72 µs | 1.94 | gated |
| constraint_step | tetraglycine | 12 | 1 | 12.26 µs | 23.08 µs | 1.88 | gated |
| constraint_step | tetraglycine | 12 | 4 | 12.22 µs | 22.7 µs | 1.86 | gated |
| opt_total (opt_total_ric) | h2 | 6 evaluations | 1 | 3.35 ms | 29.6 ms | 8.84 | gated |
| opt_total (opt_total_bfgs) | h2 | 6 evaluations | 1 | 3.39 ms | 29.6 ms | 8.72 | gated |
| opt_total (opt_total_lbfgs) | h2 | 6 evaluations | 1 | 3.37 ms | 29.6 ms | 8.79 | reported |
| opt_total (opt_total_bfgs_any) | h2 | 5 evaluations | 1 | 3.12 ms | 29.6 ms | 9.47 | reported |
| opt_total (opt_total_ric) | h2 | 6 evaluations | 4 | 3.36 ms | 22.11 ms | 6.57 | gated |
| opt_total (opt_total_bfgs) | h2 | 6 evaluations | 4 | 3.29 ms | 22.11 ms | 6.72 | gated |
| opt_total (opt_total_lbfgs) | h2 | 6 evaluations | 4 | 3.27 ms | 22.11 ms | 6.77 | reported |
| opt_total (opt_total_bfgs_any) | h2 | 5 evaluations | 4 | 3.07 ms | 22.11 ms | 7.21 | reported |
| opt_total (opt_total_ric) | water PBE/6-31G | 4 evaluations | 1 | 1.57 s | 24.5 s | 15.5 | gated |
| opt_total (opt_total_bfgs) | water PBE/6-31G | 5 evaluations | 1 | 2.03 s | 24.5 s | 12.1 | gated |
| opt_total (opt_total_lbfgs) | water PBE/6-31G | 8 evaluations | 1 | 3.05 s | 24.5 s | 8.02 | reported |
| opt_total (opt_total_bfgs_any) | water PBE/6-31G | 4 evaluations | 1 | 1.70 s | 24.5 s | 14.4 | reported |
| opt_total (opt_total_ric) | water PBE/6-31G | 4 evaluations | 4 | 577 ms | 6.65 s | 11.5 | gated |
| opt_total (opt_total_bfgs) | water PBE/6-31G | 5 evaluations | 4 | 743 ms | 6.65 s | 8.95 | gated |
| opt_total (opt_total_lbfgs) | water PBE/6-31G | 8 evaluations | 4 | 1.11 s | 6.65 s | 6.00 | reported |
| opt_total (opt_total_bfgs_any) | water PBE/6-31G | 4 evaluations | 4 | 624 ms | 6.65 s | 10.7 | reported |
| neb_total (neb_total_serial) | h3 | 5 images, 30 steps | 1 | 80.8 ms | 2.30 s | 28.4 | gated |
| neb_total (neb_total_images) | h3 | 5 images, 30 steps | 1 | 85.9 ms | 2.30 s | 26.7 | gated |
| neb_total (neb_total_serial) | h3 | 5 images, 30 steps | 4 | 81.9 ms | 700 ms | 8.54 | gated |
| neb_total (neb_total_images) | h3 | 5 images, 30 steps | 4 | 39.8 ms | 700 ms | 17.6 | gated |
| ts_total (ts_total_exact) | h3 | 9 steps | 1 | 13.2 ms | 502 ms | 38.1 | gated |
| ts_total (ts_total_exact) | h3 | 9 steps | 4 | 13.5 ms | 278 ms | 20.6 | gated |
| ts_total (ts_total_model) | h3 | 9 steps | 1 | 8.87 ms | 502 ms | 56.6 | not comparable |
| ts_total (ts_total_model) | h3 | 9 steps | 4 | 8.91 ms | 278 ms | 31.2 | not comparable |
| irc_total (irc_total_exact) | h3 | 57 evaluations | 1 | 75.9 ms | 175 ms | 2.31; 26.8 per evaluation | gated |
| irc_total (irc_total_exact) | h3 | 57 evaluations | 4 | 77.9 ms | 99.7 ms | 1.28; 15.0 per evaluation | gated |
| irc_total (irc_total_euler) | h3 | 45 evaluations | 1 | 47.1 ms | 175 ms | 3.71; 25.6 per evaluation | reported |
| irc_total (irc_total_euler) | h3 | 45 evaluations | 4 | 46.6 ms | 99.7 ms | 2.14; 14.9 per evaluation | reported |
| irc_total (irc_total_points) | h3 | 3 points per branch | 1 | 17.7 ms | 175 ms | 9.87 | reported |
| irc_total (irc_total_points) | h3 | 3 points per branch | 4 | 17.6 ms | 99.7 ms | 5.65 | reported |
| irc_total (irc_total_model) | h3 | 3 points per branch | 1 | 14 ms | 175 ms | 12.5 | not comparable |
| irc_total (irc_total_model) | h3 | 3 points per branch | 4 | 14 ms | 99.7 ms | 7.14 | not comparable |

The `irc_total` rows are `bench/results/oracle_gate_irc_quadratic_2026-12-22.json` (tag `archive/qe07b-quad-cells`), the `ts_total` and `neb_total` rows `bench/results/oracle_gate_ts_small_work_2026-12-22.json` and the H₂ `opt_total` rows
`bench/results/oracle_gate_opt_total_h2_small_work_2026-12-22.json`, timed at the tag `archive/qe07b-small-cells`; the water `opt_total` rows are `bench/results/oracle_gate_opt_total_water_threaded_2026-12-22.json`, timed at 8cf8fba2 (same host and clock lock, one warm process per thread count; the oracle's water run is one call, its H3 band one call at one thread). QuantumEngine's process peaks at 2.36 to 2.42 GB of resident memory on the water `opt_total` rows, 2.34 to 2.39 GB on the `neb_total`, 1.92 to 1.97 GB on the `ts_total` and 2.37 to 2.39 GB on the `irc_total` rows. The oracle's peak is not given for any row here: the stored value is `ru_maxrss`, which on Linux a process takes over from the one that starts it, here the Julia process that ran the harness. The `CartesianBFGS` water run takes 5 evaluations at QuantumEngine's criteria and `CartesianLBFGS` 8; the energies of the arms agree with the oracle's within the `dft_closed.energy` row (1e-5 Ha) and the band's energy sums within 2e-4 Ha.

`n` is the matrix dimension `3N` (`lindh`), the number of primitives (`ric_build`,
`ric_backtransform`), the number of constraints (`constraint_step`) or the number of evaluations
(`opt_total`, whose oracle run takes 5 steps). The H₂ `opt_total` rows peak at 2.41 to 2.44 GB of resident
memory in QuantumEngine's process, which includes the Julia runtime and compiled code.

`ts_total` is the transition-state search from the capture's start. From the exact Hessian (4.3 ms of the call at one thread) at the
default criteria it ends 4.8e-7 Ha below the oracle's end point, in 9 steps against 19. The variants that start from the Lindh model
take other steps than the oracle ("[Parity with the oracle](parity.md)", row "the start Hessian of the TS search"), so their rows are no comparison.

The two programs' `irc_total` runs do not give the same result. The oracle's path starts along a bend of the Lindh model, rises on both sides and stops by the
energy-rise rule after three points per branch, at −1.546352 Ha, 0.48 kcal/mol above the transition state (−1.547122 Ha): 7 evaluations.
`irc_total_exact` follows the reaction by the quadratic rule for 27 points per branch to the end of both branches, −1.583942 Ha: 57 evaluations, three of them at the
transition state, and five exact Hessians. `irc_total_euler` takes the oracle's Euler rule for 21 points per branch, down to −1.577119 Ha: 45 evaluations and one
Hessian. There is no common end point, so several rows stand side by side: the whole paths, the time per evaluation (the
Hessians taken out), and `irc_total_points`, the same reaction path cut to the oracle's number of points.

The H₂ and H₃ runs (2 and 3 shells) take one worker at every thread count ([`run_workers`](@ref QuantumEngine.SCF.run_workers)), so 4 threads take as long as
1, except for the band whose images run as tasks.

The `lindh`, `ric_build` and `ric_backtransform` rows are a run of `measure --kernels
lindh,ric_build,ric_backtransform` on the code of the step's final kernels
(`bench/results/oracle_gate_geometry_final_2026-12-21.json`, same host and clock lock); their smallest
margins are the `water` cells, 1.06 to 1.19.
The `constraint_step` rows are a separate run of
`measure --kernels constraint_step,opt_total` (`bench/results/oracle_gate_constraint_step_2026-12-21.json`,
same host and clock lock). The water `constraint_step` cells have the smallest margins: 1.07 to 1.09
except n = 1 at one thread (1.38).

### Where the time goes

Median times of the sub-steps in one warm process, the same clock lock:

| cell | step | time |
|:--|:--|--:|
| `ric_build` water | whole call (before: 3.08 µs) | 2.10 µs |
| | `ginverse!` (Cholesky inverse of `G = B Bᵀ`, `B⁺`; before: eigendecomposition, 1.86 µs) | 0.88 µs |
| | primitives, values, `B`, workspace construction (28 allocations; before 38) | 0.19, 0.06, 0.20, 0.35 µs |
| `constraint_step` water n = 1 / 3 | rows, step and restore | 0.42 / 1.50 µs |
| | `range_space_step!` | 0.19 / 0.47 µs |
| | `restore_constraints!` (1 / 2 Newton iterations) | 0.20 / 0.89 µs |
| `constraint_step` benzene n = 1 / 12 | rows, step and restore | 0.80 / 8.34 µs |
| | `range_space_step!` | 0.55 / 3.27 µs |
| | restore | 0.21 / 4.59 µs |
| `constraint_step` tetraglycine n = 1 / 12 | rows, step and restore | 2.34 / 12.4 µs |
| | `range_space_step!` (of which `H⁻¹ g`: 1.65 / 1.68 µs) | 2.19 / 6.65 µs |
| | restore | 0.21 / 5.00 µs |

The sub-steps are timed over repeated calls without the per-call setup of the gate, so they sum to
less than the gate's medians. `range_space_step!` forms `H⁻¹ g` (an `n²` product, BLAS above 16
rows) and `H⁻¹ Bcᵀ` from the columns of each constraint's atoms, then solves the `m × m` system
`Bc H⁻¹ Bcᵀ`; the restore rebuilds the rows in closed form and solves `Bc Bcᵀ` at each Newton
iteration. Neither forms a `(3N + m)` matrix.
Bounds checks were a third of the water calls on the Linux timing host (a diagnostic run with
`--check-bounds=no`: water n = 1 722 to 511 ns, n = 3 2254 to 1663 ns), so the inner loops of the
constraint rows, the range-space step, the `L D Lᵀ` solve and the restore run with `@inbounds` behind
entry checks of every size and atom index; the tests run with `--check-bounds=yes`.
