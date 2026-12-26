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
sums every term). The simplified model is the reference program's; `:lindh` has no reference program counterpart and is not part of
the speed gate; warm median times of `model_hessian!` with one thread on an Apple M6: water 0.69 µs (simplified 0.08 µs), benzene 0.60 ms (1.6 µs), tetraglycine 4.8 ms (10.8 µs).

## Redundant-internal optimizer

[`optimize`](@ref QuantumEngine.Geometry.optimize) runs an optimizer on an evaluator; it owns the
evaluations, the convergence test, the `[OPT]` log and the trajectory. The default optimizer,
[`RICOptimizer`](@ref QuantumEngine.Geometry.RICOptimizer), is the reference program's: each step maps the
Cartesian gradient to the internals (`g_q = B⁺ᵀ g`), takes `dq = −H⁻¹ g_q` from a BFGS inverse
Hessian started at 2.0 (stretch), 5.0 (bend) and 8.0 (torsion), scales the whole step so that no
stretch moves more than 0.30 and no bend or torsion more than 0.50, transforms it back to Cartesians
(at most 10 Newton iterations to 1e-6) and backtracks along the resulting Cartesian direction
(Armijo, `c₁ = 1e-4`, quadratic interpolation, a trial accepted below `α = 1e-4`).

Where it differs from the reference program's and:

- The log line and the trajectory frame are written once per step, the first evaluation being step 1;
  the reference program writes a line for every evaluation, the trial points of the line search included. The
  two coincide when the line search accepts `α = 1`.
- The convergence test is applied after the last permitted step too, so a run that converges on its
  final step reports `converged = true`; the reference program reports `false` there.
- The primitives include torsions (`torsions = true`), which the reference program never generates; the
  internal step `s` of the BFGS update wraps a torsion difference into (−π, π].
- The inverse Hessian is restarted when the primitives change (a bond forms or breaks, a bend
  enters or leaves its window), whether or not their number changes; the reference program restarts it only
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

[`CartesianBFGS`](@ref QuantumEngine.Geometry.CartesianBFGS) is the optimizer of the reference program's
`optimize` command: BFGS on the inverse Cartesian
Hessian, started at the inverse of the simplified Lindh model Hessian at the starting geometry. A
step `p = −H⁻¹ g` that is not a descent direction resets the inverse Hessian and takes `p = −g`;
`p` is scaled so that no atom moves more than 0.10 bohr; the line search is `RICOptimizer`'s; the
update is skipped unless `sᵀy > 1e-10`. With constraints it takes the step of the next section in
Cartesians (`C = B_c`) from the same inverse Hessian by the range-space solve, with the same cap and
restore and no reset.
[`CartesianLBFGS`](@ref QuantumEngine.Geometry.CartesianLBFGS) is the reference program's: the
two-loop recursion over the last `m` (default 10) steps from `H₀ = I`, with no curvature check and no
cap; it takes no constraints. With `require_all = false` both stop, as the reference program's driver does,
when the Euclidean norm of the gradient is below `grad_tol`. At those criteria `CartesianBFGS`
reproduces the reference program's `h2_opt` run: 5 evaluations, final bond length 1.34601077 bohr (reference program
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
it applies the reference program's rule, in which either the gradient test or the energy-change test is
enough.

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

The reference program capture `h3_neb_sto3g` (H + H2 → H2 + H, the collinear endpoints (0, 0, 0), (0, 0, 1.40), (0, 0, 5.40)
and (0, 0, 0), (0, 0, 4.00), (0, 0, 5.40) bohr, UHF/STO-3G at multiplicity 2, 5 images, climbing image, `neb_k` 0.1) does not
converge: its largest interior force component is 0.0895 Ha/bohr after its 25th step, and it ends after its 30 fixed
steps. QuantumEngine runs the same 30 steps from the same band, so the item "neb: oracle" compares the two unconverged
bands as they stand, not a minimum: the final image energies agree within 5e-5 Ha (measured 4.45e-5 Ha at the largest) and
the final geometries within 2.5e-4 Å (measured 2.14e-4 Å). The difference is the noise of 30 steps of the SCF: the reference program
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
taken along a mode with zero gradient, as in the reference program (row "TS index check" of the parity page).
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
then shorter than `step`; `s` is the sum of the lengths. With `rule = :euler`, the reference program's, each later point is one
Euler step `x ← x − step M^(-1) g / ‖M^(-1/2) g‖`, and the points lie at `s = ±k step`. The stop rules are the reference program's, tested after each point has been
evaluated and kept: the mass-weighted gradient norm below `grad_tol` (default 5e-4), tested from point 1 and not at the
transition state; from point 3, the energy more than `0.1 / HARTREE_TO_KCAL` Ha above that of the previous point; and
`max_points` (default 30) points. The reference program's code compares point `k` with `points[k − 2]` of its zero-based list, which is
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
[`write_irc_csv`](@ref QuantumEngine.Geometry.write_irc_csv) write the reference program's files byte for byte: from the values the capture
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
(`RICOptimizer` by default, the reference program's `CartesianBFGS` with `OptimizationOptions(; require_all = false)` for its
criteria).

The logs of the runs of an input begin with the reference program's summary of the input and its table of the start geometry ([`log_summary`](@ref QuantumEngine.Input.log_summary)).
The reference program names its files from the log: `<name>.log` holds the `[OPT] Step` lines (`optimize_from_input` writes the same lines to
the input's `output` or `<input>.log`) and the band is `<name>.neb.xyz`, one frame per image with the comment
`NEB Image E=<energy>`. The log of `neb_from_input` holds one line per step, `NEB step`, with the highest energy of the band and the largest force
component, then the energies of the images and the barrier. The logs of these runs end, at verbosity 1 and above, with the total energy (of the highest image, of the transition state), the number of worker threads and the names of the other files.
After `opt`, `ts` and `neb` the tables of a single point stand below the energy: the coordinates, the orbital energies, the charges, the spin populations and the dipole moment
([`write_results`](@ref QuantumEngine.SCF.write_results)). They come from the self-consistent field of the last evaluation at that geometry, which the evaluator keeps; no further one runs. When an end point of a band is its highest image, only its coordinates
are printed: its evaluator has gone on to the next image. The reference program's optimization writes no trajectory; `optimize_from_input` writes its frames to
`<name>.xyz` as `write_trajectory_frame` does.

[`ts_from_input`](@ref QuantumEngine.Vibrations.ts_from_input) and
[`irc_from_input`](@ref QuantumEngine.Vibrations.irc_from_input) run the inputs with `run ts` and `run irc`. They belong to
`Vibrations`, whose exact Hessian both start from; it is available to an input with Hartree–Fock or with Kohn–Sham without a second-order term, density-fitted or not and in a solvent or not, and any other
method throws `NotImplemented` before any SCF unless `hessian = :model` is asked for. `ts_from_input` takes the input's
`max_iterations` as the number of steps, as the reference program does, and writes the log and the frames `optimize_from_input` writes.
`irc_from_input` takes `irc_step_size`, `irc_max_points` and `irc_direction` and writes the reference program's `<name>_irc_path.xyz` and
`<name>_irc_profile.csv`, and a log with the settings of the path, one line per point (the branch, the coordinate `s` and the energy) and the table of the profile; it refuses an input with constraints. Both turn the SCF's Newton-CG switch on for an open-shell molecule,
as the band does.

The reference program captures `h2_opt` and `water_pbe_631g_opt_1e10` are optimizations by Cartesian BFGS at the reference program's criteria, and
the items "h2 opt: oracle" and "water pbe opt: oracle path" run `CartesianBFGS` with `require_all = false` on the capture
inputs. H2 reproduces the capture: 5 steps, the energies within 4.8e-11 Ha of the capture's and the printed gradient norms
identical digit for digit, the bond length 1.34601077 bohr. Water PBE/6-31G takes the capture's 4 steps; its energies lie
within 5.2e-6 Ha of the capture's (1.5e-6 at the shared first geometry, from the angular grid), its gradient norms within
4.9e-5 Ha/bohr, and its final geometry within 4.3e-5 Å of the capture's: the rows `dft_closed.energy` (1e-5 Ha) and
`gradient.norm` (5e-5 Ha/bohr) of `tolerances.toml`. `RICOptimizer` at the same criteria takes 4 steps as well and ends at an
energy within the same row. At QuantumEngine's own criteria (`require_all = true`) both optimizers converge to a minimum at or
below the reference program path's energy within the row, with O–H and H–O–H within 7e-4 bohr and 0.07° of the reference program's unconverged
geometry.

## Log line and trajectory

[`write_opt_line`](@ref QuantumEngine.Geometry.write_opt_line) writes the reference program's
`[OPT] Step %3d: E = %17.10f |grad| = %.3e` line with the reference program's exponent spelling (`1.411e-1`).
[`write_trajectory_frame`](@ref QuantumEngine.Geometry.write_trajectory_frame) writes one xyz frame
per step with the comment `E = <energy>`.

