# Self-consistent field

`QuantumEngine.SCF` holds the options, references and result types of the self-consistent field,
its symmetric eigensolver, the orthogonalizer, the Roothaan solve, the occupations and the density,
the starting guesses, the DIIS extrapolation, the Fock builders, the restricted and unrestricted
runs, and the spin contamination of an unrestricted result.
Its `ArgumentError` and `DimensionMismatch` messages start with `scf:`. The error type
`SCFCancelled` (in `Errors`) prints as `scf: <msg>`.

## Options

[`SCFOptions`](@ref QuantumEngine.SCF.SCFOptions)`{T}` holds the options of a run in the
floating-point type `T`, `Float64` or `Float32` (the types with tolerance floors; any other `T`
throws); `SCFOptions(; kw...)` is `SCFOptions{Float64}(; kw...)`. Every field is
concrete, and the constructor checks each value and throws an `ArgumentError` naming the field.

| Option | Default | Meaning |
|---|---|---|
| `max_iterations` | 50 | the most iterations (≥ 1) |
| `energy_tol` | 1e-6 (Float64) | threshold on `abs(ΔE)`, Ha |
| `commutator_tol` | `min(100 energy_tol, 1e-5)` (Float64) | threshold on `‖FPS − SPF‖` |
| `density_tol` | `min(10 energy_tol, 1e-5)` (Float64) | threshold on `maximum(abs.(ΔP))` |
| `converge_all` | `true` | all three criteria must hold |
| `diis` | `:cdiis` | `:cdiis`, `:none`, `:ediis` or `:adiis` |
| `diis_subspace` | 6 | Fock matrices kept by DIIS (≥ 2) |
| `diis_start` | `(3, 2)` | first DIIS iteration, restricted and unrestricted |
| `damping` | 0 | weight of the previous Fock matrix, in `[0, 1)` |
| `level_shift` | 0 | virtual-orbital shift, Ha (≥ 0) |
| `auto_stabilize` | `true` | the stabilizer |
| `robust` | `false` | the robust start |
| `diis_reset_threshold` | 0.1 | stabilizer trigger on a relative energy jump, applied as `min(diis_reset_threshold, 0.01)` (> 0) |
| `beta_break` | 0.99 | β column-0 scaling of the unrestricted core guess; 1 disables it |
| `smearing` | `:none` | `:none`, `:fermi_dirac` or `:gaussian` |
| `smearing_width` | 0 | `k_B T` or σ, Ha; finite, and positive when `smearing` is not `:none` |
| `nworkers` | 1 | workers of every pool a run opens |
| `memory_limit_bytes` | 512 000 000 | limit of each in-memory store |
| `lenient` | `false` | a nearly linearly dependent basis is a warning, not an error |
| `rohf_canonicalization` | `(0.5, 0.5, 0.5)` | `(A_cc, A_oo, A_vv)`, the weights of `F̃_α` in the diagonal blocks of the restricted open-shell effective Fock matrix; finite |
| `newton_below` | 0 | with a positive value, an unrestricted or restricted open-shell Hartree–Fock run takes Newton steps on the orbitals from the first iteration whose `‖FPS − SPF‖` is below it (≥ 0, finite; see "Newton steps") |

The Float64 defaults of `commutator_tol` and `density_tol` are evaluated as the comparisons
`energy_tol ≥ 1e-7` and `energy_tol ≥ 1e-6` against the caps, so the default `energy_tol = 1e-6`
gives `density_tol = 1e-5` exactly (the product `10 × 1e-6` rounds to one ulp below it).

## Tolerances in T

A computation in `T` cannot resolve a change below the rounding of the quantities it compares. The
floors are the smallest thresholds each criterion resolves; each has a constant per type, the method
`energy_floor_c(T)`, `commutator_floor_c(T)` or `density_floor_c(T)`, written `c(T)` below:

- energy: [`energy_floor`](@ref QuantumEngine.SCF.energy_floor)`(T, E) = c(T) eps(T) |E|`;
- commutator: [`commutator_floor`](@ref QuantumEngine.SCF.commutator_floor)`(T, n, ‖F‖_F, ‖P‖_F, ‖S‖_F) = c(T) n eps(T) ‖F‖_F ‖P‖_F ‖S‖_F`;
- density: [`density_floor`](@ref QuantumEngine.SCF.density_floor)`(T, n, max|P|) = c(T) n eps(T) max|P|`.

| `T` | energy | commutator | density |
|---|---|---|---|
| `Float64` | 32 | 4 | 16 |
| `Float32` | 8 | 4 | 4 |

The Float64 energy and density constants are set above twice the iteration noise measured at
convergence (see "Iteration noise against the floors" below).

For `Float64` an omitted threshold takes its default above. For `Float32` the thresholds are given
all three or none: with none, `auto_tolerances` is `true`, the stored thresholds are zero, and each
threshold is defined as
[`FLOOR_MULTIPLE`](@ref QuantumEngine.SCF.FLOOR_MULTIPLE)` = 10` times its floor.

A Float32 run at the automatic thresholds agrees with the Float64 energy within

    |E32 − E64| ≤ e1 + e2 + eS + eO + a + FLOOR_MULTIPLE · energy_floor(Float32, E_1).

The energy at a density from S-orthonormal orbitals is stationary under changes of the orbitals that
keep them orthonormal. To first order in the Float32 errors it moves by the terms below, each
bounded by the magnitudes of the parts that carry it:

- `e1`, the one-electron integrals: `8 eps(Float32) K² (max|T| + max|V|) Σ_σ Σ_ij |P_σ,ij|`, with
  `K` the longest contraction (K² primitive-pair terms of at most 8 roundings each);
- `e2`, the two-electron integrals: each `(ij|kl)` is within `8 eps(Float32) · N · S_ijkl` of its
  Float64 value, with `N` the number of its primitive-quartet products and `S_ijkl` the sum of their
  magnitudes, weighted by `½ |P_ij| |P_kl|` (Coulomb, total density) and by `¼` or `½` per spin
  (exchange); with density fitting, the fit's per-entry bound `8 eps(Float32) · naux · cond_kept`
  times the sum of the magnitudes of the terms of J and K instead;
- `eS`, the overlap integrals, through `−tr(W δS)` with `W` the energy-weighted density:
  `8 eps(Float32) K² Σ_σ Σ_ij |W_σ,ij|`;
- `eO`, orbitals that are S-orthonormal only to the backward error of the Float32 eigensolver and
  Löwdin orthogonalizer, `|C_oᵀ S C_o − I| ≤ 8 n eps(Float32) κ(S)`, through
  `Σ_k occ_k ε_k (C_oᵀ S C_o − I)_kk`: `8 n eps(Float32) κ(S) Σ_σ Σ_k |occ_k ε_k|`;
- `a`, the run's own Float32 sums: `n² eps(Float32) Σ_σ Σ_ij |P_σ,ij| (2|H_ij| + 2 Σ_kl |(ij|kl)| |P_kl|
  + 2 Σ_kl |(ik|jl)| |P_σ,kl|) + 2 eps(Float32) |V_nn|`, plus `2 n⁴ max|P| (density + (schwarz +
  primitive) max|P|)` for the quartets the J/K screen skips;
- the Float32 energy threshold, which bounds the last iteration's `|ΔE|`.

The per-entry bounds of S, T, V and the ERIs hold in Float32 against Float64, the Float32 basis's
rounding included, on each system below (the largest ERI error is 0.93 of its bound, on O2). Two
second-order effects are not bounded: the distance from the fixed point that the stop leaves (the
energy threshold does not bound it; the measured iteration noise after the stop is below the energy
floor, see "Iteration noise against the floors"), and the eigensolver's residual at fixed
orthonormality, which rotates the orbitals at a stationary point.

Measured against Float64 runs at `energy_tol = 1e-10`, the same to the last digit in every run (1
and 4 threads, with and without coverage); the tests also hold each difference within 20 times its
measured value:

| Case | iterations (Float32 / Float64) | `|E32 − E64|` (Ha) | bound (Ha) |
|---|---|---|---|
| water RHF/STO-3G | 10 / 16 | 4.8e-6 | 0.187 |
| water RHF/6-31G | 9 / 18 | 7.2e-5 | 0.237 |
| O2 triplet UHF/6-31G | 9 / 30 | 4.0e-5 | 0.676 |
| H atom UHF/6-31G, RI-J+RI-K (oracle-def2-svp-jkfit) | 2 / 2 | 1.4e-7 | 1.43 |

The bound is 3e3 to 1e7 times the measured difference. For the H atom it exceeds the energy itself:
the fit's sum of term magnitudes is 159 against `tr P J = 0.63`, since `V⁺` has entries of both
signs.

The eigenvalue threshold of the overlap matrix is
[`overlap_tol`](@ref QuantumEngine.SCF.overlap_tol)`(T, n, λ_max) = max(1e-10, n eps(T) λ_max)`,
the larger of the oracle's threshold and the backward error of a symmetric eigensolve in `T`.

## References and results

The reference is a typed argument: [`RestrictedReference`](@ref QuantumEngine.SCF.RestrictedReference)
or [`UnrestrictedReference`](@ref QuantumEngine.SCF.UnrestrictedReference), with
[`nspin`](@ref QuantumEngine.SCF.nspin) 1 and 2, and the restricted open-shell
[`RestrictedOpenReference`](@ref QuantumEngine.SCF.RestrictedOpenReference) (`nspin` 2; see "The restricted
open-shell Fock operator" below). The names differ from the `Input.Reference` values
`Restricted` and `Unrestricted`, so both modules can be loaded together.

The result of a converged run is an [`SCFResult`](@ref QuantumEngine.SCF.SCFResult)`{R, N, T}` with
`N = nspin(R())`: a restricted result stores the total density, Fock matrix, orbitals, orbital
energies and occupations once, an unrestricted one stores α and β. Its arrays hold `T` and have 1-based
axes; others are refused with an `ArgumentError`, never converted to another precision. The total density of an
unrestricted result is computed, never stored; [`total_density`](@ref QuantumEngine.SCF.total_density),
[`alpha_density`](@ref QuantumEngine.SCF.alpha_density) and
[`beta_density`](@ref QuantumEngine.SCF.beta_density) return each as a new matrix. The energy terms
are an [`EnergyComponents`](@ref QuantumEngine.SCF.EnergyComponents), summed in field order by
[`total`](@ref QuantumEngine.SCF.total); its `nuclear` term is
[`nuclear_repulsion`](@ref QuantumEngine.System.nuclear_repulsion), which holds the interactions of
the point charges with the nuclei and with each other, as the oracle's `V_nn` does. `history` holds one
[`IterationRecord`](@ref QuantumEngine.SCF.IterationRecord) per iteration, numbered from 1.
[`SCFSummary`](@ref QuantumEngine.SCF.SCFSummary) holds the scalar outcome of a run.

## Symmetric eigensolver

[`symmetric_eigen!`](@ref QuantumEngine.SCF.symmetric_eigen!)`(λ, V, A, ws)` writes the eigenvalues of
the symmetric matrix `A`, ascending, into `λ` and orthonormal eigenvectors into the columns of `V`,
reading only the lower triangle of `A` and allocating nothing. Its buffers are an
[`EigenWorkspace`](@ref QuantumEngine.SCF.EigenWorkspace)`{T}(n)`. The solver is generic in `T`:
Householder reduction to tridiagonal form with the transforms accumulated, then the implicit QL
iteration with Wilkinson shifts (Golub & Van Loan, *Matrix Computations*, 4th ed., §8.3). The
matrix is first scaled by a power of two, exactly, so that its largest entry lies in [1, 2); a
non-finite entry of its lower triangle throws a `NumericalError` before any work. Each reflector is
built from its column scaled by a power of two, as LAPACK's `dlarfg` builds it, and each plane
rotation whose f² + g² is not a normal number from f and g scaled the same way, as `dlartg` does;
an off-diagonal entry is negligible below eps(T) times the sum of its neighbors on the diagonal,
or below √floatmin(T), the floor of LAPACK's `dsteqr`. These keep matrices whose entries lie far
below their largest one accurate. A QL iteration that has not converged after `30n` steps throws a
`NumericalError`.

The LinearAlgebra eigensolvers (`eigen!(Symmetric(A))` and the `LAPACK.sy*` wrappers) allocate their
workspace and outputs on every call, so they cannot serve a function that allocates nothing.

## Orthogonalizer, Roothaan solve, occupations and density

[`lowdin_orthogonalizer!`](@ref QuantumEngine.SCF.lowdin_orthogonalizer!)`(X, Shalf, S, ws)` writes
the symmetric orthogonalizer `X = S^{-1/2}` and `S^{1/2}` from the eigenpairs of the overlap matrix.
With `t = overlap_tol(T, n, λ_max; tol)`, an eigenvalue below `−t` throws a `NumericalError` (the
overlap matrix is not positive definite), and eigenvalues in `[−t, t)` throw a `NumericalError`
naming their count and the smallest eigenvalue: the basis is nearly linearly dependent. With
`lenient = true` those eigenvalues are raised to `t` and their count is stored in `ws.nfloored`; the
caller logs it. Unlike the oracle, which raises them silently, no such floor happens without
`lenient`.

[`roothaan!`](@ref QuantumEngine.SCF.roothaan!)`(C, ε, F, X, ws)` solves `F C = S C diag(ε)` through
`F′ = Xᵀ F X`: `F` and `X` are copied into the workspace, so the matrix products see `Matrix`
arguments whatever the input array type, and `C = X C′` is copied out through the axes of `C`.
[`occupations!`](@ref QuantumEngine.SCF.occupations!)`(occ, ε, nelec_σ, g, options, ws)` puts `g`
electrons (2 restricted, 1 unrestricted) on each of the `nelec_σ ÷ g` lowest orbitals, equal energies
in index order, and returns the entropy term, zero for integer occupations; with `smearing` it sets
the fractional occupations and entropy term of "Smearing" below.
[`density!`](@ref QuantumEngine.SCF.density!)`(P, C, occ, ws)` forms `Σ_k occ[k] C[:, k] C[:, k]ᵀ`:
each entry of the lower triangle is summed in ascending `k`, in register tiles, and mirrored, so `P`
is exactly symmetric and every occupation and array type takes the same arithmetic.

## Starting guesses

[`DefaultGuess`](@ref QuantumEngine.SCF.DefaultGuess) is the superposition of atomic densities for a restricted
run, where it is defined, and the generalized Wolfsberg–Helmholz guess otherwise (see "The default guess"). The oracle starts an unrestricted run from the core guess (`parity.md`; the
reason is in "Unrestricted runs").
[`GWHGuess`](@ref QuantumEngine.SCF.GWHGuess) and [`CoreGuess`](@ref QuantumEngine.SCF.CoreGuess)
force either; [`DensityGuess`](@ref QuantumEngine.SCF.DensityGuess) starts from given densities,
orbitals and occupations. [`gwh_guess!`](@ref QuantumEngine.SCF.gwh_guess!) solves the matrix with
`H[i, i]` on the diagonal and `1.75 S[i, j] (H[i, i] + H[j, j]) / 2` off it;
[`core_guess!`](@ref QuantumEngine.SCF.core_guess!) solves `H` and multiplies column 1 of the
orbitals by `beta_break` (the oracle scales the first β orbital by 0.99 when the α and β counts
differ).

[`SADGuess`](@ref QuantumEngine.SCF.SADGuess) is the superposition of atomic densities, beyond the
oracle, which has only the core and GWH guesses (`parity.md`). Each atom with electrons contributes
the density of a restricted Hartree–Fock run of the atom alone in the molecule's functions on it,
with fractional occupations fixed by angular momentum: the electrons of
[`ground_state_configuration`](@ref QuantumEngine.SCF.ground_state_configuration)`(Z, q)` (NIST
ground-state configurations, Z = 1–36 and Cu⁺, Cu²⁺, Zn²⁺) fill the lowest orbitals of each `l`,
2 per orbital, and the electrons of a partly filled subshell are spread equally over its `2l + 1`
orbitals, so the atomic density is spherical. An orbital's `l` is the one carrying its largest
Mulliken weight; the components of a Cartesian shell of angular momentum `L` are split into
`l = L, L − 2, …` by the projectors built from `L̂² p = L(L + 1)p − r²∇²p` on the monomials, so the
`x² + y² + z²` combination of a d shell counts as s and the `r²·p` combinations of an f shell as p.
The run for one element, charge and set of shells is made once per guess. The molecular density is
the block-diagonal sum of the atomic densities; an unrestricted reference takes
`P_α,β = ½P_A ± ½ m_A D_A` per atom, `m_A` the requested unpaired electrons (a sign pattern gives a
broken-symmetry start) and `D_A` the atom's open-subshell density with one electron in all. The
guess orbitals are the natural orbitals of each channel's density, with occupations in `[0, g]`,
which an `RIJK` or `RIK` builder reads in the first iteration, `nalpha(mol)` at a time.

The atomic runs grow with the number of distinct atoms, not with the molecule: Cu has 36
functions in def2-SVP (52 in def2-TZVP), so its atomic run has
`36^4 ≈ 1.7e6` function quartets, against `102^4 ≈ 1.1e8` for benzene in 6-31G* (`120^4 ≈ 2.1e8`
in def2-SVP) and `1000^4 = 1e12` at 1000 functions. The guess holds one atomic density and one
open-subshell density per atom and three `nao × nao` work matrices. The atomic runs store
their integrals where the memory limit allows it, so each computes them once.

### The default guess

The first iterations of the restricted mixing schedule lead a rough guess towards the solution. Iteration 0 solves `½F + ½H`,
which has half of the electron repulsion. For C32H66 (PBE, 6-31G) from the GWH guess this turns a density 8.1 Ha above the
solution, with atomic charges up to 0.6, into one 114 Ha above it with charges up to 2.1 and no gap, and DIIS diverges
from there. Without the start-up iterations the same guess converges in 14 iterations. Over random geometries of twelve
small molecules, however, the GWH guess fails more often without them, so it keeps them, and a restricted run starts from
the atomic densities and leaves them out (400 geometries of each set, RHF/6-31G, `energy_tol = 1e-8`, 50 iterations at most,
`bench/survey/startup_states.jl`):

| geometries | GWH: failed | GWH without the start-up: failed | atomic densities without the start-up: failed |
|---|---|---|---|
| coordinates moved by up to 0.4 bohr | 6 | 16 | 3 |
| the same, and stretched by up to 2 | 111 | 116 | 76 |

Where both converge, the atomic densities reach a lower energy than the GWH guess in 2 geometries and a higher one in 2, all
stretched. An unrestricted run keeps the GWH guess, from which H3 (UHF/STO-3G) ends in a higher state less often.

## DIIS

[`DIIS`](@ref QuantumEngine.SCF.DIIS)`{T}(nao, subspace)` holds up to `subspace` pairs of a Fock
matrix and its error, with the oracle's rules. [`push!`](@ref Base.push!(::QuantumEngine.SCF.DIIS, ::Any, ::Any))`(d, F, e)`
stores a pair, then takes `min_err`, the smallest Frobenius norm of the stored errors, once, and
drops the oldest pair while more than `subspace` are stored, or more than 3 with the oldest error's
norm above `20 min_err`. [`extrapolate!`](@ref QuantumEngine.SCF.extrapolate!)`(F, d)` needs two
pairs; it solves `[B −1; −1ᵀ 0][c; λ] = [0; −1]` with `B_ij = ⟨e_i, e_j⟩_F` and
`max(1e-7, 8 eps(T)) · max(|B_11|, 1e-12)` added to the diagonal (the oracle's `1e-7` in Float64) by
partial-pivot LU, and writes `F = Σ c_i F_i` when `Σ|c_i| ≤ 4` (the default of its argument `max_sum`,
which a run raises near convergence, see below). A larger sum, or an exactly zero
pivot, drops the oldest pair and repeats the solve. The oracle's solver (faer's partial-pivot LU)
has no zero-pivot test; what it returns for an exactly singular matrix has not been checked. The
errors are stored divided by a power of two near their largest entry and `B` is formed in units of
the largest one's scale; the `extrapolate!` docstring lists the scales checked and the one range
(a largest scale above `2^511` with a much smaller oldest error) where the regularization vanishes.
A pushed `F` or `e` with an entry that is not finite in `T` throws a `NumericalError`.
[`reset!`](@ref QuantumEngine.SCF.reset!)`(d, keep)` keeps the newest `keep` pairs.

### DIIS near convergence

The oracle's limit `Σ|c_i| ≤ 4` rejects DIIS where it is needed most. When the plain iteration shrinks
the error by a factor `ρ` per step, `e_2 = ρ e_1`, the solution of two pairs is `c = (−ρ, 1)/(1 − ρ)`, so
`Σ|c_i| = (1 + ρ)/(1 − ρ)`, which is above 4 for `ρ > 0.6`. Every extrapolation of such a run is
rejected, one pair is left, and the run goes on at the plain rate: `ρ = 0.82` for OH/STO-3G restarted
from the density of a neighboring geometry, about 0.99 for NO/6-31G from the default guess.

`scf_step!` therefore raises the limit to 1000 while the norm of the newest error is below 1e-2, in a
restart (a run from a `DensityGuess`) from its first iteration and in every other run from the 0-based
iteration 24 on. Both conditions are needed. Large coefficients far from the solution, or early in a
cold start, can settle a run on a saddle point of the unrestricted energy that the plain iteration
leaves: with the limit raised to 100 at any error, 22 of the 61 cases of the first set below that converge
under the limit 4 end up to 0.30 Ha higher; with the limit raised below an error of 1e-2 from the start,
3 of them do (0.05 to 0.07 Ha); from iteration 24 on, none.

Bent and stretched H3, UHF/STO-3G from the default guess, `energy_tol = 1e-10`, at most 50 iterations.
The first set chose the iteration 24, the lowest of 20 to 25 at which no case that converged before ends
in another state: at 23 one of the 61 does. At 25 one more geometry does not converge in 50 iterations. NO/6-31G
stays a case at the limit, 48 to 51 iterations at any of these values; CN/6-31G takes 38. The other two sets
were run only with the choice made. "Before" is the limit 4 throughout, with
a stabilizer that counts a fall of the energy as a jump:

| geometries | not converged before | not converged now | converged before: energy changed | converged before: more iterations |
|---|---|---|---|---|
| 120 | 59 | 4 | 0 of 61 | 0 |
| 400 | 180 | 8 | 0 of 220 | 1 |
| 400 | 199 | 15 | 0 of 201 | 2 |

With `max_iterations` of 24 or less the raised limit never acts in a cold start, and a slowly converging
run throws `SCFNotConverged` as it does under the limit 4; a restart has the raised limit from its first
iteration.

The largest coefficients amplify rounding, which matters in `Float32` first. The 120 geometries in
`Float32` at the automatic tolerances: 29 do not converge under the limit 4, 2 with the raised one, and
none of the 91 others changes its energy by more than 1e-4 Ha or takes more iterations.

A converged run is a stationary point, not always the lowest one. Of the 411 runs that converge only
now, 67 lie above the lowest energy found from three starting guesses with `stability = :follow` (of the
482 that converged before, 86 do). [`stability`](@ref QuantumEngine.SCF.stability) reports 50 of the 67
as unstable; the other 17 are local minima of their own, 3e-4 to 0.021 Ha above the lowest, which a
stability analysis cannot tell from it.

## Fock builders

[`fock_builder`](@ref QuantumEngine.SCF.fock_builder)`(method, ref, bs, mol, S, H; nworkers, memory_limit_bytes)`
returns the builder of a method; [`HartreeFock`](@ref QuantumEngine.SCF.HartreeFock) takes its J/K
path, [`PackedJK`](@ref QuantumEngine.SCF.PackedJK) (the in-core packed integrals, built and summed
serially or on `nworkers` workers) or
[`DirectJK`](@ref QuantumEngine.SCF.DirectJK) (integral-direct, serial or on `nworkers` workers).
[`fock!`](@ref QuantumEngine.SCF.fock!)`(F, b, P, C, occ)` takes one density (restricted) or two
(unrestricted) and forms J and K with one `jk!` call. On the lower triangle it writes
`F = (H + J) − (a_x/2) K` for one density and `F_σ = (H + J_α + J_β) − a_x K_σ` for two, with
`a_x` = [`exact_exchange`](@ref QuantumEngine.SCF.exact_exchange)`(b)` (1 for Hartree–Fock), and
mirrors it, so `F` is exactly symmetric. It returns the Coulomb and exchange energies, traces over
the lower triangles (`½ tr(P J)` and `−¼ a_x tr(P K)`, or `½ Σ_σ tr(P_σ J)` and
`−½ a_x Σ_σ tr(P_σ K_σ)`); the caller adds the one-electron and nuclear terms. `close(b)` stops the
builder's worker pool.

[`WithField`](@ref QuantumEngine.SCF.WithField)`(method, field)` puts `method` in a uniform electric field `f` (atomic
units): its [`FieldBuilder`](@ref QuantumEngine.SCF.FieldBuilder) runs the inner builder, adds `Σ_k f_k D_k` to each Fock matrix
(`D_k` the dipole matrices about the origin) and returns
`field = Σ_σ Σ_k f_k tr(P_σ D_k) − Σ_k f_k Σ_A Z_A R_A,k`, the energy of the electrons and the nuclei in the field, which
`scf_step!` sums into the energy. The Hamiltonian is `H₀ − μ̂·f` with the dipole operator `μ̂ = Σ_A Z_A R_A − r̂` in
atomic units (Lai and Matthews, arXiv:2604.01189, eqs. (4), (5) and (7)), so the derivative of the energy with
respect to `f` is `−μ`, the dipole moment of [`dipole_moment`](@ref QuantumEngine.SCF.dipole_moment) about the origin of the
coordinates. A positive `f_z` lowers the energy of a molecule whose dipole points along `+z`. The ORCA 6.1 manual,
section "Finite Electric Fields", uses the same sign. Three consequences:

- The energy of a neutral molecule does not depend on the origin. A shift of a molecule of net charge `Q` by `d`
  changes its energy by `−Q f·d`, so energies of an ion compare only at equal coordinates.
- The energy of the external point charges in the field is left out, as `dipole_moment` leaves them out.
- The potential of a uniform field has no lower bound. In a strong field and a large basis set the electrons of any
  molecule leave it, and the energy then falls without limit as the basis set grows.

Both spins of an unrestricted reference feel the field. The oracle adds the electronic term to the core Hamiltonian
(`scf_cycle.rs:347-358`) and has no nuclear term. Its first-iteration mixing `½F + ½H` and its guesses therefore see the
field; here `H` is the field-free core Hamiltonian and the field enters `F` only, which changes the path of the
iterations and not the converged state.

The density-fitted paths build the [`HFBuilder`](@ref QuantumEngine.SCF.HFBuilder) on an `RIContext` of
the auxiliary basis set: [`RIJ`](@ref QuantumEngine.SCF.RIJ) forms J by `ri_coulomb!` and K by the
exact `exchange!` on the context's engine, [`RIJK`](@ref QuantumEngine.SCF.RIJK) J by `ri_coulomb!` and
K by `ri_exchange!`, and [`RIK`](@ref QuantumEngine.SCF.RIK) J by the exact `coulomb!` and K by
`ri_exchange!` (beyond the oracle, `parity.md`). Two densities take one J of `P_α + P_β`. RI-K reads
the orbitals: each of positive occupation becomes a column `C_i √(occ_i / g)` of the builder's
`nao × max_occupied` buffer (`g` = 2 restricted, 1 unrestricted), the other columns are zero, and
`ri_exchange!` of the occupied columns is the exchange of `P/2` (restricted, so K is twice it) or of
`P_σ`. More occupied orbitals than columns go through the buffer in batches, whose exchange matrices are added; only the first
iteration from atomic densities has more. In an iteration whose input density is mixed (`½P_new + ½P`), RI-K reads the orbitals of
`P_new` while J and the energy take the mixed density, as the oracle does (`scf_cycle.rs:437`,
`:641-646`); at convergence the two agree. `max_occupied` is `nalpha(mol)`, or `nao` with smearing; the builder refuses a
`memory_limit_bytes` below the exchange scratch of its context before building it. The tests
(`test/scf_ri_tests.jl`, water/6-31G, `energy_tol = 1e-10`): RI-J lies −7.4e-13 Ha
(def2-universal-jkfit) and −4.3e-14 Ha (oracle-def2-svp-jkfit) from the captures, RI-J+RI-K −6.3e-12
Ha (def2-universal-jkfit, the RI-J+RI-K run built with `relative_cutoff = 0` as the oracle's has no
relative cutoff); against the exact run RI-J+RI-K is +1.5587e-5 and +5.3454e-3 Ha above, RI-K +3.8723e-5 Ha and RI-J −2.3139e-5 Ha
(def2-universal-jkfit, default `relative_cutoff`).

Workers: `run_scf` takes the `nworkers` of its options. The evaluators, the Hessian and the runs of an input file treat theirs as an upper
limit and take [`run_workers`](@ref QuantumEngine.SCF.run_workers): one worker for Hartree–Fock on an exact path with 4 shells or fewer, whose pools
cost more time than they save.

Worker pools: with `nworkers > 1` every pool takes `nworkers` workers and keeps `nworkers − 1`
threads until `close` (the calling task runs one chunk); an in-core RI context's pool closes inside
its constructor. An `RIJ` or `RIK` builder with a direct context (the packed three-center tensor above
`memory_limit_bytes`) splits them, `w_ri = cld(w + 1, 2)` for the context and `w + 1 − w_ri` for the
`JKWorkspace` (`w = 4`: 3 and 2), and [`SCFState`](@ref QuantumEngine.SCF.SCFState) logs the split at
`Normal`. A builder runs every check before it opens a pool and closes the context's pool when the
workspace's workers do not start. `SCFState` runs the builder's checks that need neither `S` nor
`H` (worker counts, store and scratch memory, pool threads) before it computes `S` and `H`, so a
refused configuration computes no integral.

The default J/K path: the rule for the input driver is that the default J/K path is `PackedJK`,
whenever the packed store (with the buffers of its workspace at `nworkers > 1`) fits
`memory_limit_bytes`, and `DirectJK` otherwise, so a
default run is the configuration the speed gate times. The gate's `--jk auto`
selection measures both paths on each cell and is the justification: on an Apple M6 (OpenBLAS,
medians of 10 whole SCFs, `energy_tol = 1e-8`) serial `PackedJK` took 0.92 ms (water/6-31G) and
286 ms (benzene/6-31G), against 3.05 ms and 831 ms for `DirectJK` on four workers and 8.44 ms and
2538 ms for `DirectJK` serially, and `auto` chose `PackedJK` at one and at four threads.

### Hubbard +U

[`WithHubbard`](@ref QuantumEngine.SCF.WithHubbard)`(method, U; projection)` adds the energy of the simplified rotationally
invariant +U functional (Cococcioni and de Gironcoli, *Phys. Rev. B* **71**, 035105 (2005), arXiv:cond-mat/0405160, eq. (9)),

`E_U = (U/2) Σ_{I,σ} tr[n^{Iσ}(1 − n^{Iσ})]`,

where `n^{Iσ}` is the occupation matrix of the localized orbitals of the shell `I` and `U` stands for `U − J`. That paper
attributes this use of one parameter to Dudarev, Botton, Savrasov, Humphreys and Sutton, *Phys. Rev. B* **57**, 1505 (1998). The
derivative of `E_U` with respect to `n^{Iσ}` is the potential `V^{Iσ} = U (½ I − n^{Iσ})`, which the builder adds to the Fock
matrix. In the eigenvalues `λ` of `n^{Iσ}`, which lie between 0 and 1, the energy is `(U/2) Σ λ(1 − λ)`: it vanishes for empty and
for full orbitals and penalizes a fractional occupation.

**The localized orbitals.** The paper projects on the `2l + 1` orbitals of a localized shell. The basis functions here are
Cartesian: a d shell has six components, whose combination `x² + y² + z²` is an s function, and an f shell has ten, of which three combinations
are p functions. The projection `:spherical`, the default, separates them. `T` is the block-diagonal matrix that takes each Cartesian
shell of the basis set to an orthonormal set of functions of pure angular momentum `l`, `l − 2`, …. In that basis the density is
`T⁻¹ P_σ T⁻ᵀ` and the overlap matrix `S′ = Tᵀ S T`, and the occupations of its Löwdin orbitals are

`n_σ = Qᵀ P_σ Q`, `Q = T⁻ᵀ (Tᵀ S T)^{1/2}`,

of which the columns of the `2l + 1` pure functions of the correlated shells are kept. Every shell is transformed, not only the correlated ones. The
Löwdin orbitals of one atom depend on the whole overlap matrix, and `S^{1/2}` follows a change of basis only when that change
is orthogonal. A rotation of the molecule mixes functions of one pure angular momentum by an orthogonal matrix, but not normalized Cartesian
components: a turn by 45° about z takes `xx` to `½ xx + ½ yy + xy/√3`, whose squared coefficients sum to 5/6.

All d shells of an atom form one block of `n_σ`, and all f shells another. In a split basis set the 3d orbital is a combination of
several radial functions, and an occupied one has the eigenvalue 1 in the joint block only.

The projection `:cartesian` is the form of the oracle: the components of all d and f shells of an atom in one block, in the
Löwdin orbitals of the Cartesian basis. `U` then acts on s and p electrons too, and the energy depends on the orientation of the molecule:

| | `:spherical` | `:cartesian` |
|---|---|---|
| [CuCl4]²⁻, UHF/def2-SVP, U = 4 eV on Cu: `tr n_α`, `tr n_β` | 5.083, 4.162 | 6.770, 5.852 |
| the same: `E_U` (Ha) at a loosely converged density without a U | 0.019794 | 0.172341 |
| change of `E_U` when the ion is turned by 45° (Ha) | below 1e-16 | 4.5e-5 |
| O2, UHF/6-31G*, U = 4 eV: change of the total energy on a turn by 0.7 rad about (1, 2, 3) (Ha) | 4.0e-13 | 9.1e-5 |
| O2, the same runs: `E_U` (Ha) | 0.015698 | 0.070950 |

The numbers of O2 are those of the items "hubbard: rotation" and "hubbard: occupations"; those of [CuCl4]²⁻ were measured in December 2026, and the item
"hubbard: copper in four charges" tests the same turn on Cu²⁺ in the field of four charges −1. Löwdin orbitals of the
basis functions are one choice of localized orbitals; a `U` fitted with other projectors does not carry over to them.

An input file sets the values with the block `hubbard` and the projection with the keyword `hubbard_projection`.

#### The oracle's form

This record covers the oracle's `src/scf/hubbard.rs` at be9ed6b (115 lines; callers
`scf_cycle.rs:654-716` and `:465` for RHF, `uhf.rs:170-208` for UHF). Its occupation matrices come from
symmetric (Löwdin) orthogonalization, Löwdin, *J. Chem. Phys.* **18**, 365 (1950),
doi:10.1063/1.1747632 (checked against Crossref): `P′ = S^{1/2} P S^{1/2}` is the density in the
Löwdin-orthogonalized atomic orbitals, and `n_A` is its block on atom A's correlated orbitals.

Every item was read in the source:

- Projection set: on each atom whose geometry symbol is a key of the `hubbard` map, the atomic
  orbitals of its shells with `l = 2` or `l = 3`, Cartesian components (6 per d shell, 10 per f
  shell; `hubbard.rs:19-33`). s, p and `l ≥ 4` shells are not projected, so an atom with no d or f
  shell contributes nothing. The map's keys are compared with `Atom.symbol` as written, case
  included (`:56`; the parser keeps the case, `parser.rs:564-567`); a ghost atom's symbol (`Bq…`,
  `…@`) never matches an element.
- Units: `U` is read in eV and divided by 27.211386245988 (`:59`), which is `Units.HARTREE_TO_EV`.
  An atom with `|U| < 1e-10` eV is skipped (`:57`); a negative `U` is accepted.
- `S^{1/2}`: `faer_symmetric_orthogonalizer(S, 1e-12).1` (`:15`), rebuilt on every Fock build
  (`:49`). Each eigenvalue `λ < −1e-12` panics; each `λ ∈ [−1e-12, 1e-12)` is replaced by 1e-12, so
  its square root is 1e-6 (`math/linalg.rs:192-215`). `lowdin_population` uses the same call with the
  same floor and panic (`population.rs:68`).
- Restricted spin factor: with one density (the total `P`), both spins take `n = ½ (S^{1/2} P S^{1/2})_AA`
  (`:76`); with two, `n^σ = (S^{1/2} P_σ S^{1/2})_AA`.
- Energy: `E_U = Σ_A Σ_σ (U_A/2)(tr n_A^σ − tr(n_A^σ n_A^σ))` (`:81-86`), so restricted
  `E_U = Σ_A U_A (tr n_A − tr n_A²)`.
- Fock: `V_A^σ = U_A(½ I − n_A^σ)` on the block, zero elsewhere, mapped back as
  `S^{1/2} V^σ S^{1/2}` (`:88-105`). Restricted adds the α potential once to `F` (`scf_cycle.rs:712`),
  which is `∂E_U/∂P` (both spins' `½ S^{1/2} V S^{1/2}`). Unrestricted adds `V^σ` to `F_σ`
  (`uhf.rs:177-178`), `∂E_U/∂P_σ`.
- Total energy, unrestricted: `½ Σ_σ tr(P_σ (H + F_σ)) − ½ Σ_σ tr(P_σ V^σ) + E_U` (`uhf.rs:198-208`),
  the Dudarev energy.
- Total energy, restricted: `½ tr(P (H + F)) + E_U` with the +U potential inside `F`
  (`scf_cycle.rs:465`), with no `−½ tr(P V)` term. The printed energy therefore exceeds the Dudarev
  energy of the same density by `½ tr(P S^{1/2} V S^{1/2}) = Σ_A U_A (½ tr n_A − tr n_A²)`. The Fock
  matrix is the derivative of the Dudarev energy, so the converged density is the Dudarev one;
  only the printed restricted energy carries the extra term. This is an oracle defect.

`WithHubbard(method, U; projection = :cartesian)` takes `symbol => U` pairs in hartree and
has the projection set, the spin factors, `E_U` and the Fock terms above, for both references,
returning `E_U` in the `hubbard` energy component; an atom with `U = 0` adds nothing. The input
conversion applies the eV conversion and the `|U| < 1e-10` eV skip, and logs a warning naming the
symbol and the basis for a U that selects no orbital (the oracle applies such a U silently, to no
effect). Its
[`HubbardBuilder`](@ref QuantumEngine.SCF.HubbardBuilder) forms the occupations `Qᵀ P Q` and the potential `Q V Qᵀ` from the `K`
correlated columns `Q` only (`O(n² K)` per spin, not the `O(n³)` products of the whole matrices). Two departures:

- The total energy is the Dudarev energy under both references, as the oracle's at 8871d5f1; at
  be9ed6b the restricted oracle energy carried the term above (`parity.md`, "Known oracle defects").
- `lowdin_orthogonalizer!` forms the Löwdin orbitals once per geometry for the run.
  An overlap eigenvalue below its threshold throws a `NumericalError`, or is raised to the
  threshold with `lenient` and logged. The spherical projection applies the same threshold to `Tᵀ S T`, whose eigenvalues differ from
  those of `S`, and logs a raised one in a line of its own. The oracle's silent 1e-12 floor and its panic do not occur.
  For a well-conditioned basis the two `S^{1/2}` agree to rounding.

Parity is checked with the Cartesian projection, on an unrestricted case, whose oracle energy is the Dudarev energy at both commits: O2 triplet,
6-31G* (a Cartesian d shell on each O), `hubbard` with `O 4.0` (`test/scf_input_tests.jl`,
`energy_tol = 1e-10`): run minus the `o2_uhf_631gs_hubbard_1e10` capture -1.45e-9 Ha, within the
UHF tolerance 1e-7 Ha. The restricted energy is checked on water RHF/6-31G* with `O 4.0`: run
minus the `water_rhf_631gs_hubbard_1e10` capture −1.1e-12 Ha, within the HF tolerance 1e-9 Ha.

## The run

[`SCFState`](@ref QuantumEngine.SCF.SCFState)`(ref, mol, bs, method; options, guess, S, H, logger, boys, boys_eri)`
allocates every buffer of a run: it checks the options against what is built (`diis = :ediis` or
`:adiis` throws `NotImplemented("04-scf §EDIIS", …)`), copies a given `S` and `H` into
`Matrix{T}` or computes them on a `OneElectronWorkspace` with `nworkers` workers, closed
before it goes on, forms `X` and `S^{1/2}` (logging the eigenvalues `lenient` raised),
takes the guess, builds one [`DIIS`](@ref QuantumEngine.SCF.DIIS) for all spin channels and, last, the
Fock builder, which may open a worker pool. The DIIS subspace is `diis_subspace` as given: the
oracle caps its subspace at `min(max_vecs, 6)`, and QuantumEngine honors a larger value (the two
agree at the default 6).

[`scf_step!`](@ref QuantumEngine.SCF.scf_step!)`(st)` is one iteration and allocates nothing: the
Fock matrix of the input density and its energy, the DIIS error `FPS − SPF`, the DIIS push and,
from iteration `diis_start` (0-based; a restart counts from 3, see below), the extrapolation, the mixing (for a restricted run the
oracle's RHF schedule, [`mix!`](@ref QuantumEngine.SCF.mix!): `½F + ½H` at iteration 0,
`0.7F + 0.3F_prev` at 1 and 2, `½F + ½F_prev` after them, a used extrapolation as it is, and a
failed one mixed twice; for an unrestricted run none, see "Unrestricted runs"; a restart and a restricted
run from atomic densities take the schedule as it is from iteration 3 on, see below and "The default guess"), the Roothaan
solve of the mixed Fock matrix, the occupations, the density and the three criteria. The
next input density is `½P_new + ½P` while `(sign_flips ≥ 2 || iter < 3)` and the extrapolation was
not used. The sign flips of ΔE are counted in the [`Stabilizer`](@ref QuantumEngine.SCF.Stabilizer)
by the oracle's rule. Damping, the level shift and the stabilizer change this path as described
under "Level shift, damping and the stabilizer".

The iterations 0 to 2 of the schedule lead a rough guess towards the solution. A run from a
`DensityGuess` (a geometry step, a dynamics step, a checkpoint, a followed instability) starts near it,
and the schedule would throw the density away: at step 41 of a water trajectory the first commutator
norm is 5.7e-3 and the second, after `½F + ½H`, 0.88. A run from a given density whose first commutator norm is below 1 is a restart: it starts at iteration 3 of
the schedule (also for `diis_start`), with the first Fock matrix itself in the place of `F_prev`; leaving out only the mixing with
`H` is not enough (water/STO-3G then fails at the first restart). Over 200 steps of 0.5 fs, water/STO-3G
takes 10.4 iterations per step on average and at most 12, against 16 from the GWH guess.

How far the given density may be from the solution, measured on the 120 H3 geometries of "DIIS near
convergence" (UHF/STO-3G), each restarted from the density of a displaced copy and compared with the
schedule that starts at iteration 0 and the limit 4: with displacements up to 0.02, 0.1, 0.3 and 0.6 bohr
per coordinate none of the 366 runs that converged changes its energy, and the runs that fail fall from
108 to 5. With 1 bohr 2 of 87 end in a higher state, and from the density of an unrelated geometry 5 of 83;
[`stability`](@ref QuantumEngine.SCF.stability) reports all 7 as unstable. The first commutator norm does not tell them apart: theirs is 0.016 to 0.082,
and that of the restarts within 0.6 bohr reaches 0.16. The steps of `saddle_point` are at most 0.3 bohr long, and
`neb` goes from image to neighboring image; the internal-coordinate optimizer allows a bend or torsion of 0.5
rad per step, which moves an atom 2 bohr from its axis by about 1 bohr. A run from the density of a very
different geometry is a choice of the starting state, and `stability = :follow` checks it.

[`resume_scf`](@ref QuantumEngine.SCF.resume_scf)`(st; logger, cancel)` runs the iterations: it
checks `cancel` before each, logs one line per iteration at `Normal`, evaluates the floors after the
first (an explicit threshold below its floor throws an `ArgumentError`; with `auto_tolerances` the
thresholds become `FLOOR_MULTIPLE` times the floors), and stops when all three criteria hold, from
iteration 2 on (with `converge_all = false`, by the oracle's rule). The result holds the energy of
the last iteration's input density and its unmixed Fock matrix, and the orbitals, orbital energies
and density of that Fock matrix, as the oracle returns them. After `max_iterations` it throws
`SCFNotConverged` with the numbers of the last iteration.
[`run_scf`](@ref QuantumEngine.SCF.run_scf) builds the state, runs it and closes it, whether the run
returns or throws.

### Unrestricted runs

An unrestricted run has an α channel of `n_α` and a β channel of `n_β` electrons (`System.nalpha`,
`System.nbeta`), one electron per orbital. Its default guess is the GWH guess in both channels;
`CoreGuess()` takes the core guess in both channels, with column 1 of the β orbitals multiplied by
`beta_break` when `n_α ≠ n_β`, the oracle's default (`uhf.rs:56-61`). `scf_step!` builds both
Fock matrices with one `fock!` call and pushes both Fock matrices and their errors onto one DIIS,
from iteration 0, extrapolating from `diis_start[2]` (2 by default) with one set of coefficients
for both channels, found from the errors of both channels together. It then treats each channel in
turn: the level shift with the channel's spin density, the Roothaan solve, the occupations, the
density and the density mixing rule above, judged by the extrapolation.

The oracle keeps one DIIS per channel (`uhf.rs:354-392`); QuantumEngine does not port that. Each
Fock matrix depends on both spin densities, so separate coefficients per channel combine the α
iterations with one mixture of the β densities and the β iterations with another. Near convergence
the two subspaces then reach a fixed point of the extrapolation that is not self-consistent: on the
O2 triplet (6-31G*, `DirectJK`, U = 4 eV on O, `energy_tol = 1e-10`) the per-channel extrapolation
held the predicted error near 1e-10 while `‖FPS − SPF‖` stayed at 1.7e-8 for five iterations at a
time, with `max|ΔP|` near 1e-11, falling only when the subspace cap dropped the oldest pair; it did
not converge in 50 iterations on one host and took 40 on another. The Fock build was affine in the
density to 1e-13 there, so the stall was the extrapolation, not the problem's precision. With one
set of coefficients the same run converges in 17 iterations on both hosts, to the same energy.

The default guess is not the oracle's core guess because aufbau from the core orbitals can put an
open-shell molecule in a state of the wrong spatial symmetry. The Fock matrix of a density with the
molecule's point-group symmetry keeps that symmetry, so the iteration cannot mix the symmetry
blocks, and the state it converges to within them can be a saddle point of the UHF energy. Only
rounding noise along the unstable modes leads away from it, and that noise is a property of the
machine: from the core guess, OH/6-31G (O–H 0.9697 Å) reaches the ²Σ⁺ state, β 3σ empty and
1π⁴, at −75.2079765426 Ha, with two UHF stability eigenvalues of −0.2933. With the thresholds of
the gradient tests (`energy_tol = 1e-12`, `commutator_tol = 1e-9`, `density_tol = 1e-10`) one
host left it after 178 iterations for the ²Π ground state at −75.3631699162 Ha and another after
171; moving H by 1e-10 bohr at a time, 13 of 19 runs on the first host stopped at the saddle point.
UHF/6-31G, `DirectJK`, `energy_tol = 1e-10`, `commutator_tol = 1e-8`, one run per guess (`bench/survey/uhf_guess_survey.jl`,
which gives the geometries; lowest stability eigenvalue in parentheses; a value near zero is a rotation between degenerate orbitals):

| molecule | core guess | GWH guess (default) | SAD guess |
|---|---|---|---|
| OH | −75.2079765426, 25 iterations (−0.293) | −75.3631699162, 23 (1e-12) | −75.3631699162, 23 (3e-13) |
| NH2 | −55.4653317842, 21 (−0.132) | −55.5327809121, 20 (0.138) | −55.5327809121, 23 (0.138) |
| H2O+ | −75.5135314342, 21 (−0.136) | −75.5833893486, 20 (0.143) | −75.5833893486, 21 (0.143) |
| CN | −92.1626252606, 108 (0.275) | same state, 66 | same state, 37 |

O2, CH3, CH2, NO, HF+ and H3 reach one state from all three guesses, in 18 to 22 iterations (NO in
341 to 345). The GWH guess does not rule out such a state: the O2 triplet in STO-3G ends at a
saddle point from it, which the stability analysis reports (lowest eigenvalue −0.0613). The
restricted open-shell run defaults to the GWH guess for the same reason (OH, item "rohf: guesses").

The mixed Fock matrix of an unrestricted channel is its Fock matrix, or its DIIS extrapolation, as it
is: the oracle's UHF passes it to the Roothaan solve without the RHF schedule (`uhf.rs:354-392`; the
schedule is RHF-only, `scf_cycle.rs:537-563`). Damping `d > 0` applies to both references. The
schedule matters here: with it, the O2 triplet (6-31G) goes from the core guess to a stationary state
0.2422 Ha above the oracle's, with ⟨S²⟩ − 2 = 0.0288.

The record of an iteration holds `√(Σ_σ ‖FPS − SPF‖_F²)` over the channels, the largest density
change in either channel, and `diis_used` when the extrapolation was used. The floors
take `‖F‖_F` and `‖P‖_F` of both channels together and the largest entry of either density. With
`converge_all = false` an unrestricted run stops on `|ΔE| < energy_tol` alone, the oracle's rule
(`uhf.rs:291`). A channel without electrons (`n_β = 0`, the H atom) has a zero density throughout,
so its DIIS errors are zero. The result holds both densities, rebuilt from the orbitals of the final
unmixed Fock matrices; the oracle returns the iteration's input densities.

[`spin_contamination`](@ref QuantumEngine.SCF.spin_contamination)`(r, S)` returns
`⟨S²⟩ − S(S+1) = n_β − Σ_ij |(C_αᵀ S C_β)_ij|²` over the occupied α and β orbitals. It is zero for a
spin-pure determinant and positive otherwise. The occupations must be 0 or 1, with `n_α` and `n_β`
ones.

### The oracle's open-shell paths

What the Rust oracle (`quantum_engine` at commit 8871d5f1) does for open-shell systems, read from
its source; each item is ported or deliberately not ported, with the QE counterpart.

| Oracle fact | File and line | QE |
|---|---|---|
| ROHF exists only as a GUI menu entry: the enum value, the sidebar item and the input-file writer, which writes `rohf` | `src/gui/app.rs:291`, `src/gui/panels/sidebar.rs:593`, `src/gui/file_io.rs:91` | `method rohf` (`Input.RestrictedOpen`), read and run (see `parity.md`) |
| The input parser maps `rhf`, `hf` and `uhf` to one `Method::RHF` and rejects every other name (`Unknown method`), so `rohf` written by the GUI cannot be read back | `src/input/parser.rs:1127`, `:1165` | `rohf` is a method word; a row in `parity.md`: beyond the oracle |
| `scf_dispatch` runs the closed-shell cycle for multiplicity 1 and `uhf_cycle` for any other multiplicity; there is no restricted open-shell cycle | `src/scf/scf_cycle.rs:318-332` | `RestrictedOpenReference` |
| `core_hamiltonian_guess` diagonalizes the core Hamiltonian | `src/scf/guess.rs:11` | `CoreGuess` |
| `gwh_guess` (Wolfsberg–Helmholz, factor 1.75) | `src/scf/guess.rs:23` | `GWHGuess` |
| `initial_density_guess` is the GWH guess; the file header calls the guesses "SAD-like" and the restart-failure message says "SAD guess", but no atomic densities are formed anywhere | `src/scf/scf_cycle.rs:310`, `:499`, `src/scf/guess.rs:1` | `DefaultGuess` reproduces these starts; `SADGuess` is new and opt-in |
| UHF starts from the core guess in both channels, column 0 of the β orbitals scaled by 0.99 when `n_α ≠ n_β` (and in the restart fallback at `:240`); a restart density is re-split by its trace | `src/scf/uhf.rs:38-61`, `:240` | `beta_break` |
| UHF auto-stabilizer: on an energy jump or two sign flips the DIIS space is reset (size 6, or 4 after more than 3 flips), damping rises by 0.15 to at most 0.9, and the level shift by 0.1 to at most 2.0 Ha when `robust_convergence`, more than 2 jumps or an oscillation | `src/scf/uhf.rs:260-290` | the stabilizer of step 04 (`stabilize.jl`) |
| UHF DIIS per channel from iteration 2, damping, then the level shift `apply_level_shift`; the Fock matrix is passed on unmixed (the RHF mixing schedule is RHF-only) | `src/scf/uhf.rs:354-392`; the RHF mixing schedule, `src/scf/scf_cycle.rs:567-577` | `scf_step!` for `UnrestrictedReference`, with one DIIS for both channels (deliberately not ported: see "Unrestricted runs") |
| Closed-shell stabilizer: damping raised by 0.20 to at most 0.6 after 8 sign flips with `|ΔE| > 0.10`, with a cooldown of 8 iterations | `src/scf/scf_cycle.rs:531-547` | step 04 |
| No stability analysis, orbital Hessian, second-order or Newton step, and no SAD guess exist under `src/scf`; the only "stability" strings are the auto-stabilizer messages above | `src/scf/` (no analysis code: a search for `newton`, `second.order` and `orbital hessian` finds nothing, and `stabil` and `sad` find only the auto-stabilizer options and messages and the guess-file text above) | `stability`, `SADGuess`: beyond the oracle |
| The element table of the input parser ends at argon: any geometry line with a symbol above Ar (`Cu`, `Zn`, …) is rejected as `Unknown element`, so the oracle runs no transition-metal case | `src/system/periodic_table.rs:4-33` (`atomic_number`, `_ => None` after `"AR"`), `src/input/parser.rs:591-592` | the Zn and Cu target cases have no oracle arm (no oracle parity item and no oracle arm of a gate row exists for them); they are checked against the independent references and the convergence tests only |

### Survey of the Zn and Cu target class

The unrestricted runs of this survey were measured with one DIIS per spin channel and have not been
measured again with the shared DIIS of "Unrestricted runs".

One SCF per case, guess and option with the existing SCF (`bench/survey/open_shell_survey.jl`, `bench/survey/inputs/`; def2-SVP, UHF for the open-shell cases and RHF for the closed-shell ones, `DirectJK`, 1 thread, `max_iterations = 200`, the guesses `DefaultGuess`, `GWHGuess` and `CoreGuess`, each with the default options, `level_shift = 0.3` and `damping = 0.5`; the geometries are cited in the input files). Energies in Ha, wall times on a 12-core Linux host.

| case | AOs | outcome over the nine runs | iterations | energy | d population of the metal | wall per run |
|---|---|---|---|---|---|---|
| Cu atom, doublet (3d10 4s1) | 36 | all converge to one state | 81 to 116 | -1638.6917142566, ⟨S²⟩ − 3/4 = 0.000573 | 10.016 | 6 to 9 s |
| Zn atom, singlet | 36 | all converge | 16 to 43 | -1777.5649561899 | 10.034 | 0.7 to 1.9 s |
| [ZnCl4]2−, singlet | 112 | all converge | 21 to 57 | -3615.2057937466 | 10.051 | 36 to 93 s |
| [CuCl4]2−, doublet | 112 | none converges (default, shifted, damped from the default, GWH and core starts, each 200 iterations) | 200 | stops at -3476.3206 to -3476.3297 | not reached | 400 to 650 s |

The energy threshold of the 112-AO cases is 1e-8: at `scf_convergence 1e-10` the derived `commutator_tol` of 1e-8 is below the resolvable floor of Float64 for 112 AOs (8.459e-8 for [CuCl4]2− from the default guess), and `run_scf` refuses the run with an `ArgumentError`; the survey reruns a refused run at 1e-8. The floor depends on the first iteration, so a GWH start of the same case passed the check at 1e-10.

Starts of [CuCl4]2− with the superposition of atomic densities (`bench/survey/open_shell_sad.jl`, threshold 1e-8, 200 iterations; the configuration table holds no anions, so Cu is Cu²⁺ with spin 1 and Cl neutral; `neutral` is neutral atoms with spin 1 on Cu):

| start | outcome | E at the last iteration | ‖[F,P]‖ |
|---|---|---|---|
| `neutral` | not converged | -3476.3373038 | 1.8e-5 |
| `ion` with `level_shift = 0.3` | not converged | -3476.3373034 | 9.7e-5 |
| `ion` with the shift held until ‖[F,P]‖ < 1e-2 or 1e-3 | not converged | -3476.3373036 | 6.0e-5, 6.2e-5 |
| `ion` with Fermi–Dirac smearing, width 0.001 or 0.005 Ha | not converged | -3476.3373037 | 4.7e-5, 5.4e-5 |
| `ion` with `stability = :follow` (the `:check` variant is the same run, analyzed afterwards) | not converged (the analysis needs a converged result) | -3476.3373035 | 8.5e-5 |
| `ion` converged to 1e-4 in the commutator and density | converges in 186 iterations | -3476.3373034 | 1e-4 |

The SAD starts reach a state 0.008 to 0.017 Ha below the default-guess runs and do not converge to `commutator_tol = 1e-6`. The state reached at 1e-4 has a Cu d population of 9.19, ⟨S²⟩ − 3/4 = 0.0027 and a positive UHF stability (lowest eigenvalue +3.19e-2 after 48 Hessian products), so it is the intended Cu(II) state and the stall is slow convergence of the Roothaan–DIIS iteration toward a stable minimum, not a saddle. Of the convergence fixes in order of cost, (a) the held shift, (b) SAD with a spin pattern and (c) smearing do not cure it; the first that can is (d), a second-order step with the orbital Hessian product.

### Newton steps

With `newton_below = x > 0`, an unrestricted or restricted open-shell Hartree–Fock run (`HartreeFock`
on any J/K path, in a solvent or not, no smearing; other references and methods are refused when the state is built) iterates by Roothaan–DIIS
until an iteration has `‖FPS − SPF‖ < x`, and from the next iteration on by Newton steps on the orbital
rotations. A step takes the idempotent densities of the current orbitals `C`, builds `F_α`, `F_β`,
and forms the orbital gradient `g = 2 C_oᵀ F C_v` of each channel (`dE/dκ_ia` of the rotation
`C exp(X)`, `X[a, i] = κ_ia`, `X[i, a] = −κ_ia`, in the layout of
[`orbital_hessian_product!`](@ref QuantumEngine.SCF.orbital_hessian_product!)). The step `κ` solves
`H κ = −g` by preconditioned conjugate gradients on the Hessian products of that function, with
the diagonal of its Fock term as preconditioner, stopped at a residual of `min(½, √‖g‖) ‖g‖`
(Dembo, Eisenstat and Steihaug, SIAM J. Numer. Anal. 19, 400 (1982): superlinear convergence of the
outer iteration), and truncated at `‖κ‖₂ = ½` (Steihaug, SIAM J. Numer. Anal. 20, 626 (1983)): a
direction of negative curvature ends on that sphere, so at a saddle point the step is a descent
step, and a direction of curvature within `√eps ‖p‖²` of zero (a rotation among degenerate orbitals)
ends the iteration with the preconditioned gradient step, whose size vanishes with the gradient. The orbitals become `C exp(α X(κ))` for the first `α` of
`1, ½, ¼, …` (at most 9) with `E(α) ≤ E + 10⁻⁴ α g·κ + energy_floor(E)`; a step with none throws a
`NumericalError`. The Hessian is the one of
`orbital_hessian_product!`, which is exact at a stationary point and omits terms proportional to `g`
elsewhere, so the step is a quasi-Newton step whose error shrinks with `‖g‖`. The record of a Newton
iteration is that of `scf_step!`: the energy and commutator norm of the input densities, `dP` the
largest density change of the step, and `diis_used = false`. The result's orbitals come from the
Roothaan solve of the last Fock matrix, as for every run.

For a restricted open-shell run the rotations are those of its
[`ROHFStabilityWorkspace`](@ref QuantumEngine.SCF.ROHFStabilityWorkspace) (closed–open, closed–virtual
and open–virtual pairs of the one orbital set `C`, both channels rotated by the same `exp(X)`),
the gradient is `2 Σ_σ (d_σp − d_σq) F̃_σ,pq` with `F̃_σ = Cᵀ F_σ C` (the slope of the energy along
`C exp(t X)`), the Hessian products are those of that workspace, and the norm in the record is that of
the effective-Fock gradient `rohf_gradient!`, the commutator of `scf_step!` for that reference. The
conjugate-gradient iteration, the trust region and the energy backtracking are the same code.

The cost of an iteration over a Roothaan–DIIS one is the Hessian products of the conjugate-gradient
iteration, each one `jk!` of a first-order density, and one more Fock build for the energy of the
trial orbitals.

[CuCl4]2− doublet, UHF/def2-SVP (112 AOs), the `SADGuess` start with Cu²⁺ (spin 1) and neutral chlorine, `PackedJK`, one thread,
`energy_tol = 1e-8`, `max_iterations = 200` (`bench/survey/open_shell_sad.jl`, variant `ion_newton_<x>`):

| `newton_below` | outcome | iterations | E | ⟨S²⟩ − 3/4 | Cu d population | lowest Hessian eigenvalue |
|---|---|---|---|---|---|---|
| 0 (Roothaan–DIIS) | not converged: ‖[F,P]‖ 2e-5 to 1e-4 | 200 | -3476.3373 | | | |
| 1e-2 | converged, ‖[F,P]‖ = 1.3e-8 | 21 | -3476.3373037740 | 0.002719 | 9.1938 | +3.1936e-2 (49 products) |

The same case with the restricted open-shell reference from the default guess:
Roothaan–DIIS ends after 200 iterations at ‖[F,P]‖ = 5.5e-4, E = -3476.33416 Ha; with `newton_below = 1e-2`
it converges in 17 iterations (‖[F,P]‖ = 3.7e-11) to E = -3476.334166300848, 3.1e-3 Ha above the unrestricted
energy, with a Cu d population of 9.1898 and a positive stability (lowest ROHF Hessian eigenvalue +3.154e-2).

Where one iteration's time goes at 112 AOs on one thread (`bench/survey/jk_timing.jl`, medians of
warm runs; the Roothaan solve of both channels takes 0.9 ms):

| J/K path | integral store | `fock!` | `scf_step!` | 200 iterations |
|---|---|---|---|---|
| `DirectJK` | none (integrals recomputed) | 3.15 s | 3.15 s | 630 s |
| `PackedJK` | built with the state: 3.9 s against 1.0 s | 0.59 s | 0.59 s | 117 s |
| `RIJK` | not available: the Cu auxiliary set of `def2-universal-jkfit` has an I shell (l = 6) | | | |

The time of an iteration is the Fock build (`scf_step!` and `fock!` medians agree within the timing
noise); `PackedJK` is 5.3 times faster per iteration than `DirectJK`, which recomputes the integrals
each iteration. The target-class tests run on `PackedJK`.

### Acceptance runs on Cu2(HCOO)4 and Zn4O(HCOO)6

The unrestricted runs below were measured with one DIIS per spin channel and have not been measured
again with the shared DIIS of "Unrestricted runs".

Two metal–organic framework node models, def2-SVP, neutral, `energy_tol = 1e-8` (`bench/acceptance/open_shell.jl`,
inputs in `bench/acceptance/inputs/`, geometries from `bench/acceptance/cut_clusters.jl`, raw results in
`bench/results/open_shell_acceptance_2026-12-19.toml`). Cu2(HCOO)4 (18 atoms, 272 AOs, Cu–Cu 2.490 Å) is the copper
paddlewheel of HKUST-1, Crystallography Open Database entry 4002052 (Peterson et al., Chem. Mater. 26, 4712
(2014)). Zn4O(HCOO)6 (29 atoms, 459 AOs) is the Zn4O(CO2)6 node of MOF-5, entry 1516287 (Lock et al., J. Phys.
Chem. C 114, 16181 (2010)). Both are cut from the Fm-3m crystal structures by symmetry expansion, and the ring
carbon bonded to each carboxylate carbon is replaced by a hydrogen at 1.09 Å along the same bond.

Unrestricted runs start from `SADGuess` with charge +2 on every Cu and Zn and spin +1 on each Cu (+1 and −1 for the
broken-symmetry singlet); restricted open-shell runs start from the default guess, since the superposition refuses
them. Hartree–Fock runs of open-shell states take Newton steps from `newton_below = 1e-2`; Kohn–Sham runs use DIIS
alone. Cu2(HCOO)4 runs on `PackedJK` (the in-core store needs 5.5 GB), Zn4O(HCOO)6 on `DirectJK` (its in-core store
would need about 44 GB) with four workers. Times are wall seconds on four threads; "stable" is the stability analysis
at its default tolerance. The runs were made on two machines (a 12-core Linux host: the Cu2 Hartree–Fock rows,
the Cu2 ROKS row and the 770-point singlet; a 12-core Apple-silicon Mac: the Zn4O rows, the level-1 UKS triplet and
the 770-point triplet), so times are not comparable between rows of different machines. The Cu d population is
the Mulliken population of the l = 2 shells of one Cu atom. The first Cu2 singlet run gave
−4029.8423245735 Ha (3.05e-7 Ha above the value tabled, the same iteration count); the UHF splitting is
good to that.

| Run | Iterations | Energy (Ha) | ⟨S²⟩ − S(S+1) | Cu d population | Stable | SCF s | Peak MiB |
|---|---|---|---|---|---|---|---|
| Cu2 triplet UHF | 18 | −4029.8421845431 | 0.006716 | 9.2219 | yes (λ₁ = +9.06e-2, 79 products) | 1077 | 6191 |
| Cu2 triplet ROHF | 64 | −4029.8353207607 | 0 | 9.2183 | yes (λ₁ = +8.93e-2, 102 products) | 3963 | 6424 |
| Cu2 singlet UHF (broken symmetry) | 13 | −4029.8423248788 | 1.007376 | 9.2222 | yes (λ₁ = +9.11e-2, 76 products) | 1035 | 6064 |
| Zn4O RHF | 25 | −8313.9035962271 | | Zn d 10.0482 | yes (λ₁ = +1.175, 129 products) | 733 | 1075 |
| Cu2 triplet UKS PBE | 103 | −4035.5878162729 | 0.002089 | 9.5189 | skipped | 449 | 6328 |
| Cu2 triplet ROKS PBE | 39 | −4035.5869525190 | 0 | 9.5189 | skipped | 453 | 6211 |
| Cu2 singlet UKS PBE, 770 points | 184 | −4035.5930143749 | 0.762740 | 9.5313 | skipped | 2681 | 6261 |
| Zn4O RKS PBE | 27 | −8324.0832047595 | | Zn d 10.0509 | skipped | 1342 | 1163 |

The triplet and singlet Hartree–Fock states have a Cu d population of about 9.22 (two Cu²⁺ ions, d⁹) and the
triplet is a pure spin state to 0.7 percent of a unit of ⟨S²⟩ in UHF. The broken-symmetry singlet has
⟨S²⟩ = 1.007 (an equal mixture of singlet and triplet gives 1). The triplet–singlet splitting is E(triplet) − E(broken-symmetry singlet) = +1.403e-4 Ha in UHF
(the singlet is lower) and +4.874e-3 Ha in UKS PBE, both states on the 770-point grid (triplet −4035.5881399978 Ha,
103 iterations, 738 s, 6385 MiB); no reference value is claimed. The ROHF energy lies 6.9e-3 Ha above the UHF triplet and the
ROKS energy 8.64e-4 Ha above the UKS triplet, as a restricted open-shell determinant must.

The stability analyses of the broken-symmetry singlet UHF state and of Zn4O(HCOO)6 RHF run with the default
`tol = sqrt(eps)` and `max_products = 200`; with the 64-vector Davidson subspace they converge in 76 and 129
products and both states are stable. Both analyses are made on the SCF result of a rerun (the singlet energy
agrees to the digits tabled, Zn4O to 3e-10 Ha).

One run does not reach its result at the tolerances stated, and no tolerance was changed:

- The singlet UKS PBE run on the default grid (level 1) did not converge in 200 iterations: the energy changed by
  1e-10 Ha per iteration, and the commutator fell from 5e-5 at iteration 147 to 1.2e-5 at iteration 200 against
  the threshold 1e-6. On the 75-shell, 770-point atomic grid the same run converges in 184 iterations. The
  triplet UKS and ROKS runs and the Zn4O RKS run converge on level 1.

  The grid error on the converged singlet density (`bench/acceptance/grid_probe.jl`; reference: 150 shells, 770
  points, the largest Lebedev rule in the table) is, for level 1 (75, 302): XC energy +3.30e-4 Ha, electron count
  −3.76e-4 per spin, largest potential-matrix entry error 2.98e-4; for (75, 770): +1.09e-5 Ha, +3.4e-5, 2.0e-6.
  The two converged runs differ by 3.19e-4 Ha, the level-1 XC energy error. The commutator falls by a few percent
  per iteration on both grids (the 770-point run needs 184 iterations, the triplet 103); the level-1 commutator
  was still falling at iteration 200. Started from the converged 770-point density, the level-1 run converges in
  13 iterations (200 s) to −4035.5926957229 Ha, ⟨S²⟩ − S(S+1) = 0.7625, Cu d population 9.5312, at the unchanged
  tolerances: level 1 has a converged state, and the default-start run's stall is slow convergence of DIIS on this
  broken-symmetry state, not a property of the grid.

Handoffs for the step 04b completion gate (Task 10): step 10 takes a Kohn–Sham second-order step with UKS
stability, which this state needs (DIIS alone takes 184 to 200 or more iterations on it, against 103 for the
triplet); step 06 notes that the evaluator on broken-symmetry UKS is slow at level 1, since each such SCF needs
the 770-point-grade start or hundreds of iterations.

The oracle's element table stops at Ar, so none of these runs has an oracle arm: only the
wall time and the peak memory of QuantumEngine are recorded. Zn4O(HCOO)6 on `DirectJK` takes 83 s per iteration on
one worker after the first iteration (24 s) and holds 1.0 GiB.

### Citations of the open-shell design

Each reference below matches its published record (Crossref); the
configurations against the NIST Atomic Spectra Database, "Ground Levels and Ionization Energies".

- M. F. Guest and V. R. Saunders, Mol. Phys. 28, 819–828 (1974), doi:10.1080/00268977400102171,
  "On methods for converging open-shell Hartree-Fock wave-functions". The default
  canonicalization `A = B = ½` on the diagonal blocks is the choice named after these authors; it
  is a convention that changes the orbital energies and no converged energy.
- C. C. J. Roothaan, Rev. Mod. Phys. 32, 179–185 (1960), doi:10.1103/RevModPhys.32.179, "Self-Consistent
  Field Theory for Open Shells of Electronic Systems": the origin of the restricted open-shell
  method. Its own canonicalization is `(A_cc, A_oo, A_vv) = (−½, ½, 3/2)`, the set the test
  "rohf: canonicalization" uses as the non-default one.
- R. Seeger and J. A. Pople, J. Chem. Phys. 66, 3045–3050 (1977), doi:10.1063/1.434318, "Self-consistent
  molecular orbital methods. XVIII. Constraints and stability in Hartree–Fock theory": the
  stability conditions for RHF, UHF and the restricted open-shell solutions.
- S. Lehtola, J. Chem. Theory Comput. 15, 1593–1604 (2019), doi:10.1021/acs.jctc.8b01089,
  "Assessment of Initial Guesses for Self-Consistent Field Calculations. Superposition of Atomic
  Potentials: Simple yet Efficient".
- T. V. Russo, R. L. Martin and P. J. Hay, J. Chem. Phys. 101, 7729–7737 (1994), doi:10.1063/1.468265,
  "Density functional calculations on first-row transition metals": the restricted open-shell
  Kohn–Sham operator (read in the author's preprint, arXiv:chem-ph/9403005; see "The restricted
  open-shell Kohn–Sham run").
- Ground-state configurations (NIST): Cu `[Ar] 3d10 4s`, Cu⁺ `3d10`, Cu²⁺ `3d9`, Zn
  `[Ar] 3d10 4s2`, Zn²⁺ `3d10`, as the `SADGuess` table lists them.

### The restricted open-shell Fock operator

[`RestrictedOpenReference`](@ref QuantumEngine.SCF.RestrictedOpenReference) (`nspin` 2) is one set of
orbitals `C` with `n_c = n_β` closed, `n_o = n_α − n_β` open and the remaining virtual columns, and the
two densities `P_α = C_{c∪o} C_{c∪o}ᵀ`, `P_β = C_c C_cᵀ`. Its energy is the unrestricted expression of
these densities, so `fock!` with two channels and `(C, C)` gives `F_α` and `F_β` on every J/K path.
`SCFState`, `run_scf` and `scf_from_input` (`method rohf`) run it; see "The restricted open-shell run" below.

[`rohf_fock!`](@ref QuantumEngine.SCF.rohf_fock!)`(FR, R, Fα, Fβ, C, SC, nc, no, can, ws)` forms, with
`F̃_σ = Cᵀ F_σ C` and `F̃_c = ½(F̃_α + F̃_β)`, the effective Fock matrix `R` in the orbital basis

| block | c | o | v |
|---|---|---|---|
| c | `A_cc F̃_α + B_cc F̃_β` | `F̃_β` | `F̃_c` |
| o | `F̃_β` | `A_oo F̃_α + B_oo F̃_β` | `F̃_α` |
| v | `F̃_c` | `F̃_α` | `A_vv F̃_α + B_vv F̃_β` |

(C. C. J. Roothaan, Rev. Mod. Phys. 32, 179 (1960)) and the AO operator `FR = (SC) R (SC)ᵀ`, whose
Roothaan solve gives the next orbitals. The off-diagonal blocks follow from `dE = Σ_σ tr(F_σ dP_σ)`: a
closed–open rotation moves only β density, an open–virtual rotation only α density and a
closed–virtual rotation both. Rotating `C_k` into `C_k − t C_l` and `C_l` into `C_l + t C_k` (`k` in the
earlier space) changes the energy at the rate `−2 R[k, l]` for closed–open and open–virtual pairs and
`−4 R[k, l]` for closed–virtual pairs; the item "rohf: blocks are the energy gradient" checks each rate
against central differences of the energy on O2 and OH in STO-3G. The diagonal blocks, with
`can = (A_cc, A_oo, A_vv)` (the option `rohf_canonicalization`) and `B = 1 − A`, set the orbital
energies only: the off-diagonal blocks vanish at convergence, whatever `can`. The default `A = B = ½`
is the canonicalization of M. F. Guest and V. R. Saunders, Mol. Phys. 28, 819 (1974). The cost over the
unrestricted Fock build is four `n × n` matrix products and the block fill; the products use `ws.A`,
`ws.B` and `ws.V` of an `EigenWorkspace`, so the call allocates nothing.

[`rohf_gradient!`](@ref QuantumEngine.SCF.rohf_gradient!)`(E, R, nc, no)` writes the antisymmetrized
off-diagonal blocks of `R` (closed–open, closed–virtual, open–virtual), the orbital gradient in the
orthonormal orbital basis; its norm is zero at convergence.

[`energy_weighted_density!`](@ref QuantumEngine.SCF.energy_weighted_density!)`(W, C, F, occ, ws)` forms
`W = Σ_σ C_σ sym(diag(occ_σ) C_σᵀ F_σ C_σ) C_σᵀ`, the Lagrangian of `dE = Σ_σ tr(F_σ dP_σ)` under the
orthonormality of the orbitals, which the energy gradient contracts with the overlap derivative. For
the orbitals of a Roothaan solve of `F_σ` it is `Σ_σ Σ_i occ_i ε_i C_i C_iᵀ` (item "energy weighted
density: rhf uhf", on water RHF and O2 UHF in 6-31G); a restricted open-shell result passes `(C, C)`,
where `Cᵀ F_σ C` is not diagonal and the full form is needed.

### The restricted open-shell run

`run_scf(RestrictedOpenReference(), mol, bs, method)` iterates one set of orbitals. Each step builds
`F_α`, `F_β` with `fock!` on `(P_α, P_β)` and `(C, C)` (the occupations tell the RI-K builder which
columns each spin holds), forms `FR` with `rohf_fock!`, and solves one Roothaan problem on it, where
the unrestricted run solves two. The commutator criterion is the Frobenius norm of the antisymmetrized
off-diagonal blocks `e` of `R` (`rohf_gradient!`), the orbital gradient in the basis of the current
orbitals. The DIIS error is `A e Aᵀ` with `A = S^{1/2} C`, the same gradient in the orthonormal AO
basis and of the same norm: the signs and degenerate mixtures an eigensolver gives the orbitals change
`e` from one iteration to the next but not `A e Aᵀ`, so the errors DIIS combines share one basis. DIIS
extrapolates `FR`, and damping mixes it. The level shift `s` adds `s` on the virtual and `s/2` on the open diagonal of `R`.
The default guess is `GWHGuess`, as for the restricted reference; `CoreGuess` and `DensityGuess` are
taken, `SADGuess` is refused (its natural orbitals differ per spin). Smearing is refused (fractional
occupations break the closed, open and virtual partition). Both occupations are those of aufbau on
the eigenvalues of `FR`, so a run finds the stationary point that the starting orbitals lead to: for
O2/6-31G the GWH and core starts reach a stationary point 8.9e-4 Ha above the lowest one, which a run
from rotated orbitals reaches (item "rohf: independent reference"; the stability analysis of
a restricted open-shell result, see "Stability analysis" below).

The result stores `C` and the eigenvalues of `FR` in both channels, `spin_contamination` is zero, and the
checkpoint carries the reference tag `rohf` (`reference` attribute; a checkpoint of another reference
tag is refused). The energy is the unrestricted expression of `P_α`, `P_β`: item "rohf: above uhf"
checks it lies above the unrestricted energy, "rohf: closed shell equals rhf" and "rohf: h atom" check
the limits, and "rohf: independent reference" compares it with the direct minimization of
`test/reference/fermi/rohf.jl` (OH/6-31G to 1e-9 Ha).

### The restricted open-shell Kohn–Sham run

`run_scf(RestrictedOpenReference(), mol, bs, KohnSham(spec, jk))` is the restricted open-shell iteration
above with the Kohn–Sham matrices: `fock!` of the [`KSBuilder`](@ref QuantumEngine.SCF.KSBuilder) on
`(P_α, P_β)` and `(C, C)` gives `F_α = H + J + V_xc^α − a_x K_α` and `F_β = H + J + V_xc^β − a_x K_β`, which
go into `rohf_fock!` unchanged; no operator is specific to ROKS. The energy is the unrestricted
Kohn–Sham expression of `P_α`, `P_β` (`xc` included in `energy_components`), the result, the
checkpoint, the level shift, DIIS and damping are those of the Hartree–Fock run. The default guess is
`GWHGuess`. Smearing throws as for ROHF; a functional with a PT2 term (`pt2(spec) ≠ (0, 0)`: `b2plyp`,
`dsd_pbep86`, `mpw2plyp`) throws `NotImplemented("09-post-hf §double hybrid", …)` in `SCFState`, before any
integral is computed, because the PT2 term of a restricted open-shell determinant is not defined here;
hybrids are accepted. `stability` of a restricted open-shell Kohn–Sham result throws `NotImplemented("10 §ROKS stability", …)`
(its orbital Hessian is not built), and `run_scf(…; stability)` takes no request for the
restricted open-shell reference. The input file converts only Hartree–Fock methods at present
(`scf_from_input` throws `NotImplemented("05-dft", …)` for another one), so `reference restricted_open` with
a functional method has no input route yet; the Julia call above is the only one.

**Source.** T. V. Russo, R. L. Martin and P. J. Hay, J. Chem. Phys. 101, 7729–7737 (1994),
doi:10.1063/1.468265, "Density functional calculations on first-row transition metals". The author's
preprint, arXiv:chem-ph/9403005 (submitted version), contains the section "ROKS formalism". It builds `F^i = h + J + F^{XC i}` for
`i = α, β` and, for high-spin open-shell states, one operator from the orbitals partitioned into closed,
open and virtual blocks: `F_0 = ½(F^α + F^β)` in the closed–closed, open–open, virtual–virtual and
closed–virtual blocks, `F_CO = F^β` in the closed–open block and `F_OV = F^α` in the open–virtual block,
"identical to Hamilton and Pulay's one-hamiltonian formulation of Hartree–Fock theory, except that the
closed shell exchange matrix (K) is replaced by `F^{XCβ}` and the open shell exchange matrix with
`F^{XCα} − F^{XCβ}`" (the unpaired electrons carry α spin). It uses DIIS in the open-shell form of
Hamilton and Pulay.

*Correspondence with the block table.* The preprint's matrix is the table of `rohf_fock!` with
`A = B = ½` in the three diagonal blocks, `F̃_β` in c–o, `F̃_α` in o–v and `F̃_c` in c–v, entry for entry.
Its description in terms of `K` and `F^{XC}` is the same statement as `F_σ = h + J − K_σ` (Hartree–Fock)
with the closed-shell exchange `K_β` and the open-shell exchange `K_α − K_β`, so replacing `−K_σ` by
`F^{XC σ}` (and, for a hybrid, adding `−a_x K_σ`) changes `F_σ` and nothing in the combination: the
blocks derive from `dE = Σ_σ tr(F_σ dP_σ)`, which holds for any energy that is a functional of the two
densities. The preprint treats pure functionals (B-LYP) only, so the hybrid terms are not in it; they
follow from the same derivation, and the item "roks: blocks are the energy gradient" checks the blocks
against central differences of the energy for PBE and B3LYP. No difference between the preprint and
the implementation was found. The preprint's convergence remedy (symmetry-constrained occupations of
the `d` orbitals) is not part of this operator.

Items of `test/scf_roks_tests.jl`: "roks: blocks are the energy gradient" (O2 and OH in STO-3G, PBE and
B3LYP, the three block types against central differences with the bound of "rohf: blocks are the energy
gradient"), "roks: closed shell equals rks" (water/6-31G, PBE and B3LYP: ΔE at most 1.4e-14 Ha, density
difference below 1e-10), "roks: h atom" (equals UKS to 5.6e-17 Ha), "roks: above uks" (O2 and OH in
6-31G, PBE and B3LYP: E_ROKS − E_UKS from 4.1e-4 to 3.3e-3 Ha), "roks: canonicalization invariance",
"roks: float32" (water cation: E32 − E64 = 1.6e-6 Ha), "roks: refused" and the StrictMode items.

Linear open-shell Π states need an angular grid that keeps the rotation about the bond axis flat to
below the convergence threshold. For the OH radical in 6-31G (75 radial shells) the energy of a rigid
rotation of the density about the bond axis has a ripple of 1e-8 Ha with 302 Lebedev points and 5e-11 Ha
with 770. With 302 points the restricted open-shell run stalls at a commutator of 1.3e-7; with 770 it
reaches `commutator_tol = density_tol = 1e-7` at `energy_tol = 2e-12` in 13 to 19 iterations.
"roks: independent reference" runs OH on 770 points (`KohnSham(spec, jk; grid = AtomicGridSpec(75, 770))`);
"roks: above uks" runs it on 302 points at `energy_tol = 1e-8`.

### Stability analysis

A converged Hartree–Fock or Kohn–Sham solution is stationary, but it can be a saddle point of the energy over
orbital rotations. [`stability`](@ref QuantumEngine.SCF.stability)`(r, mol, bs, method; kind, nroots, tol, max_products, options)`
returns the `nroots` lowest eigenvalues of the real orbital Hessian of the result `r` (R. Seeger,
J. A. Pople, J. Chem. Phys. 66, 3045 (1977)) as a
[`StabilityReport`](@ref QuantumEngine.SCF.StabilityReport): RHF → RHF (`kind = :rhf_singlet`, the
default of a restricted result), RHF → UHF (`:rhf_triplet`) and UHF → UHF (`:uhf`, the default of an
unrestricted one), ROHF → ROHF (`:rohf`, the only kind of a restricted open-shell result). A negative eigenvalue below `−tol` (default `√eps(T)`) marks the solution
unstable: a rotation of the orbitals along its eigenvector lowers the energy.

The rotations are the pairs of an occupied and a virtual orbital of each spin channel. An orbital
rotation `C(t) = C exp(tX)`, with `X[a, i] = κ_ia` and `X[i, a] = −κ_ia`, changes the density at
first order by `D = C_o κ C_vᵀ + C_v κᵀ C_oᵀ` per channel, and the Hessian is the second derivative
`d²E/dt² = κᵀHκ`. [`orbital_hessian_product!`](@ref QuantumEngine.SCF.orbital_hessian_product!)`(Hκ, ws, κ)`
forms `Hκ` on a [`StabilityWorkspace`](@ref QuantumEngine.SCF.StabilityWorkspace) without
allocating: the response of the Fock matrix to `D` (J, K with the exact-exchange fraction `c_x`, and the second derivative of the
functional) from a [`ResponseWorkspace`](@ref QuantumEngine.SCF.ResponseWorkspace) on the integrals of the run's Fock builder, and the Fock term `κ F̃_vv − F̃_oo κ` in the basis of the result's
orbitals, `4(… + C_oᵀ(2J(D) − c_x K(D) + V^(1)[2D])C_v)` for the singlet, `4(… + C_oᵀ(−c_x K(D) + V_α^(1)[D, −D])C_v)` for the triplet and
`2(… + C_oᵀ(J(D_α + D_β) − c_x K(D_σ) + V_σ^(1)[D_α, D_β])C_v)` per channel for an unrestricted result. Every J/K path works. All new vectors of an
iteration share one pass over the integrals and the grid. The workers of the run's builder stop before those of the response start. The
Newton iteration, whose products fall between two Fock builds of a running self-consistent field, takes J and K from the running builder instead.

Davidson's method finds the lowest eigenvalues from the unit vectors at the `nroots + 4` smallest
diagonal entries of the Fock term, `4(ε_a − ε_i)` or `2(ε_a − ε_i)`, and two pseudo-random vectors of fixed seeds
(SplitMix64), which reach every symmetry block of the rotations, so the analysis is deterministic;
that diagonal is the preconditioner; its
subspace holds at most `max(8 nroots, 2 nroots + 64)` vectors, `16 · max_subspace · m` bytes for the
vectors and their products together, `m` the dimension of the rotation space (1.8 MB at `nao = 102`
with 21 occupied orbitals, RHF, `nroots = 1`; 170 MB at `nao = 1000` with 200), and restarts from the
`max(nroots, min(2 nroots + 8, half the subspace))` lowest Ritz vectors when full. It stops
when every residual is within `tol` or the subspace spans the rotation space, and throws a
`NumericalError` naming the option after `max_products` products (default 200).

The products are checked against second central differences of the energy along `C exp(tκ)` on every
J/K path ("stability: product is the second derivative") and Davidson against the full Hessian built
from the products ("stability: davidson against the full hessian"). Stretched H2 (6-31G, 4 bohr)
shows an instability: its RHF solution has a negative triplet eigenvalue, and the UHF solution
reached by following it equals the energy of a run started from broken-symmetry orbitals ("stability:
h2 stretched"). Water RHF and the O2 triplet UHF in 6-31G are stable, the degenerate open π* pair of
O2 included ("stability: stable cases"). Measured: the H2 triplet eigenvalue is −1.051 and the
followed UHF energy matches the broken-symmetry start to 4e-16 Ha; the lowest eigenvalues are 1.440
(water singlet), 1.137 (water triplet) and 0.0308 (O2 UHF, a degenerate pair). The O2 triplet UHF
in STO-3G is unstable from the default guess (lowest eigenvalue −0.0613, a degenerate pair) and
from the core guess (−0.525).

A Kohn–Sham result is analyzed with the method of its run (`KohnSham`); with `HartreeFock` it is an `ArgumentError`. The Hessian is checked against
second differences of the Kohn–Sham energy for LDA, PBE, PBE0 and TPSS ("ks stability: second derivative"), and against the triplet matrix `A + B` of the
excitation energies, which is a quarter of it ("ks stability: tddft link"). A restricted open-shell Kohn–Sham result throws
`NotImplemented("10 §ROKS stability", …)`. Another method, and a result with fractional occupations (smearing), throw an `ArgumentError`. So does a
restricted open-shell (ROHF) result passed to `StabilityWorkspace` (it takes a `ROHFStabilityWorkspace`), and
`run_scf` with `RestrictedOpenReference()` and a stability request (call `stability` on its result).

The restricted open-shell Hessian ([`ROHFStabilityWorkspace`](@ref QuantumEngine.SCF.ROHFStabilityWorkspace))
is over the closed–open, closed–virtual and open–virtual rotations of the one set of orbitals; rotations
within the closed, open or virtual space change neither density and are not in it, so the degenerate open
pair of O2 produces no spurious mode. Its Fock term comes from the second derivative of the densities
along `C exp(tX)` and is exact away from a stationary point; the response term is the unrestricted one
(`orbital_hessian_product!` on a `ROHFStabilityWorkspace` gives the formula). For O2 in 6-31G the aufbau
stationary point of `run_scf` (8.9e-4 Ha above the lowest, "The restricted open-shell run") is a saddle point
with a degenerate pair of eigenvalues −0.0490 (items "stability: rohf o2"); the lowest point is stable, its
lowest eigenvalue zero within the tolerance: the rotation of the molecule about its axis.

`run_scf(…; stability = :check)` analyzes the converged result with the run's own builder before it
closes it (a restricted result in both RHF kinds, an unrestricted one in the UHF kind) and logs one
line per analysis, `scf: stability uhf: lowest eigenvalue …, stable (k products)`; the result is
returned unchanged. With `stability = :follow`, an unstable result is rotated along its lowest mode,
`C ← C exp(−λX)`. The step `λ` is not a line search: the energy is evaluated on the 16-point grid
`λ = jπ/32`, `j = 1, …, 16`, up to `π/2`, and the point of lowest energy is taken. The run is then
repeated from that `DensityGuess`, at most `max_follow` (3) times; a result still unstable then
throws `SCFNotConverged` with its eigenvalue. Each analysis of a run forms at most
`stability_max_products` (200) products and throws a `NumericalError` naming that option when it
needs more. A restricted run cannot follow an RHF → UHF instability,
whose rotation breaks the spin symmetry its result type holds, so it throws `SCFNotConverged` naming
the instability and naming [`run_scf_follow`](@ref QuantumEngine.SCF.run_scf_follow).

`run_scf_follow(mol, bs, method; …)` follows it. It runs a restricted SCF, writes the result in UHF
form (half the density and the occupations in each spin channel, the restricted Fock matrix, orbitals
and orbital energies in both) and analyzes it in the UHF → UHF kind, whose Hessian at a restricted
point holds both the RHF → RHF and the RHF → UHF rotations. A stable result is returned in that UHF
form; an unstable one logs `scf: the restricted solution is unstable toward UHF (eigenvalue …):
switching to UHF` and is followed by an unrestricted run as above. Its result is always an
`SCFResult{UnrestrictedReference, 2, T}`, one concrete type whatever the outcome. On H2/6-31G at
4 bohr it reaches the broken-symmetry UHF energy ("stability: h2 stretched"); on water it returns the
restricted solution unchanged ("stability: stable cases").

### Populations and the dipole moment

[`population`](@ref QuantumEngine.SCF.population) returns one charge per atom of the molecule, in
the iteration order of `mol.atoms`, from the total density of a result (both spin densities summed
for an unrestricted one), as the oracle's `run_population_analysis` (`population.rs:102-151`) does:

- `Mulliken()`: `q_A = Z_A − Σ_{μ on A} (P S)_μμ` (`population.rs:23-57`).
- `Lowdin()`: `q_A = Z_A − Σ_{μ on A} (S½ P S½)_μμ`, with `S½` given; the oracle forms it with the
  orthogonalizer at tolerance 1e-12 (`population.rs:68`).

  `SCF.Mulliken` and `SCF.Lowdin` share their names with the values `Input.Mulliken` and
  `Input.Lowdin` of the input enum `PopulationKind`, which record the analyses an input file
  requests (`population mulliken lowdin`); the `SCF` kinds select the analysis `population`
  computes. `QuantumEngine` exports neither pair, so code that uses both modules qualifies them:
  `population(SCF.Mulliken(), r, S, bs, mol)` and `Input.Mulliken in inp.population`.
- `OracleDDAPC()`: the oracle's `ddapc_population` (`population.rs:154-256`), a least-squares fit of
  point charges on the atoms to the electrostatic potential `Σ_B Z_B/|r − R_B| − Σ P_μν ⟨μ|1/|r_e − r||ν⟩`
  at up to 26 × 4 points per atom: the 26 nonzero vectors of {−1, 0, 1}³, normalized, at 1.4, 1.6,
  1.8 and 2.0 times the atom's van der Waals radius (`get_vdw_radius`, `:258-267`; the table is in
  "The oracle's DDAPC fit" below), divided by `Units.BOHR_TO_ANGSTROM` = 0.529177210903, the oracle's
  constant (`system/units.rs:7`). A point strictly inside another atom's sphere of its van der Waals
  radius, `|r − R_B|² < r_B²`, is dropped (`:183-190`).
  The normal equations `Σ_i w_ia w_ib` (`w_ia = 1/max(|r_i − R_a|, 1e-12)`, `:224`) carry `1e-8` on
  the diagonal (`:237`) and a Lagrange row for the total charge `ΣZ − tr(P S)`, with `S` rebuilt
  from the shells (`:208-211`), not the molecule's charge; the system is solved by LU. The oracle's
  zero-charge fallback after the solve (`:244`) is unreachable, since `faer_solve_linear` returns
  `Some`. The potential is that of [`potential!`](@ref QuantumEngine.Integrals.potential!), which contracts the density in Hermite form with each point,
  instead of a full `esp_matrix` per point as the oracle builds it (`integrals/esp.rs:90-125`). The normal equations are accumulated by the kernel of
  `esp_charges` (below).

The oracle's fourth set, "Bloechl", is `½(Mulliken + Löwdin)` (`population.rs:138-142`); it is not
offered (below). [`dipole_moment`](@ref QuantumEngine.SCF.dipole_moment)`(r, dipole_ints, mol)` is
`Σ_A Z_A (R_A − O) − Σ_ij P_ij D_ij` about the point `O` (keyword `origin`, default the coordinate
origin, where it is the oracle's `calculate_dipole_moment`, `spectroscopy/dipole.rs:8-36`), with
the dipole matrices `D` built about the same point (`dipole(bs; origin)`).

Parity on water RHF/6-31G (`test/scf_population_tests.jl`). The oracle's printed charges and dipole
(`test/oracle/captured/water_rhf_631g.log`) belong to its state at `|ΔE| < 1e-10` alone, which
QuantumEngine reproduces with the oracle's stopping rule (`converge_all = false`, 12 iterations):
there the Mulliken and Löwdin charges equal the 8871d5f1 harness's full-precision values within
5.0e-14 and `OracleDDAPC` within 2.2e-14. QuantumEngine's own
converged state lies 3.1e-7 from the oracle's in `max|ΔP|`: its O Mulliken charge is −0.7918058,
which prints as −0.791806, as the oracle's 1e-12 capture also prints it
(`captured/water_rhf_631g_1e12.log`). The tests bound that difference by its linear propagation
through each charge and the dipole. Its `OracleDDAPC` charges lie within 4.0e-7 of the oracle's.

#### The oracle's DDAPC fit

The oracle's fit is a least-squares fit of atom-centered point charges to the electrostatic
potential, with the total charge as a constraint, on points around the molecule, not Blöchl's fit
(below). The two choices that changed at 8871d5f1 were compared with the literature:

- The radii. The oracle names its table "Bondi van der Waals radii" (`population.rs:259`). The
  values were compared with A. Bondi, "van der Waals Volumes and Radii", *J. Phys. Chem.* **68**,
  441 (1964), doi:10.1021/j100785a001, and M. Mantina, A. C. Chamberlin, R. Valero, C. J. Cramer and
  D. G. Truhlar, "Consistent van der Waals Radii for the Whole Main Group", *J. Phys. Chem. A*
  **113**, 5806 (2009), doi:10.1021/jp8111556, through the tables of Wikipedia's "Van der Waals
  radius" article, which cite both; the papers' full texts were not reachable. By that source the
  values of H 1.20, Li 1.82, C 1.70, N 1.55, O 1.52, F 1.47, Na 2.27, Mg 1.73, Si 2.10, P 1.80, S
  1.80, Cl 1.75, K 2.75, Cu 1.40, Zn 1.39 and Br 1.85 Å are Bondi's, and those of Be 1.53, B 1.92, Al
  1.84 and Ca 2.31 Å are Mantina's, not Bondi's. He 1.40, Ne 1.54, Ar 1.88 and Kr 2.02 Å match the
  article's main table, which it does not attribute to either paper, and Fe 2.00 Å is not confirmed by
  either source. Every other element takes 1.80 Å. The tests' molecules use H, C, N, O and F, whose
  values are Bondi's.
- The excluded points. The oracle's comment gives the reason, "to prevent 1/r nuclear
  singularities" (`population.rs:182`): a point near a nucleus samples the steep nuclear potential.
  No literature source for the rule was read. It drops a point inside another atom's sphere of 1
  times its radius, while each atom's own points lie at 1.4 to 2.0 times its radius, so a point that
  lies between 1 and 1.4 times another atom's radius is kept. This is the oracle's rule, ported as it
  is.

`OracleDDAPC` ports both. At be9ed6b the oracle used H 1.20, C 1.70, N 1.55, O 1.52 and 1.80 Å for
every other element, divided by 0.529177, and kept every point.

#### Blöchl's charges

P. E. Blöchl, "Electrostatic decoupling of periodic images of plane-wave-expanded densities and
derived atomic point charges", *J. Chem. Phys.* **103**, 7422–7428 (1995),
doi:[10.1063/1.470314](https://doi.org/10.1063/1.470314); the citation is checked against Crossref's
record of that DOI. Its abstract: the density of a molecule is fitted by atom-centered Gaussians
"which reproduces the long-range electrostatic potential of the original density", and "an atomic
point charge model of the charge density is obtained". CP2K implements these charges under the name
DDAPC ("Bloechl charges or density derived atomic point charges", input section
`FORCE_EVAL/DFT/DENSITY_FITTING`, citing Blöchl 1995): `NUM_GAUSS` Gaussians per atom (3), radii from
`MIN_RADIUS` (0.5 bohr) by the factor `PFACTOR` (1.5), fitted in reciprocal space below `GCUT`
(√6 bohr⁻¹).

What the paper defines (section II; equation numbers are the paper's):

- **Setting.** The density `n(r)` is a periodic array of molecules, each inside one cell of volume
  `V`, expanded in plane waves `n(G)`. The model density is `n̂ = Σᵢ qᵢ gᵢ(r)` (Eq. 2) with the
  normalized spherical Gaussians `gᵢ(r) = (√π r_c,i)⁻³ exp(−(|r − Rᵢ|/r_c,i)²)` (Eq. 3). Every atom
  carries several Gaussians of different `r_c`; dummy atoms are allowed. The point-charge model
  `n̄ = Σᵢ qᵢ δ(r − Rᵢ)` puts at each site the sum of the charges of the Gaussians there, so the
  atomic charge is that sum.
- **Functional minimized (Eq. 15).** `F(qᵢ, λ) = (V/2) Σ_{G≠0} w(G) |n(G) − Σᵢ qᵢ gᵢ(G)|² − λ [n(G=0) V − Σᵢ qᵢ gᵢ(G=0) V]`:
  a weighted least-squares fit of the Gaussians' Fourier components to the density's, over `G ≠ 0`,
  with the `G = 0` term as a constraint.
- **Weighting.** `w(G) = 4π (G² − G_c²)² / (G² G_c²)` for `|G| < G_c`, zero otherwise. It
  diverges at `G = 0`, which is why that term is a constraint; it emphasizes the low-`G` region that
  fixes the multipole moments and the width `∫ r² n` (Eqs. 13, 14), and ignores high `G`.
- **Charge constraint.** `Σᵢ cᵢ qᵢ = N` with `cᵢ = V gᵢ(G=0) = 1` and `N = V n(G=0)`, the total charge
  (Eqs. 16, 17); the multiplier `λ` enforces it.
- **Solution (Eqs. 16–18).** With `bᵢ = V Σ_{G≠0} w(G) Re[n*(G) gᵢ(G)]` and
  `Aᵢⱼ = V Σ_{G≠0} w(G) gᵢ*(G) gⱼ(G)`, the stationarity condition is the linear system
  `Σⱼ Aᵢⱼ qⱼ + λ cᵢ = bᵢ`, `Σᵢ cᵢ qᵢ = N`, with
  `qᵢ = Σⱼ (A⁻¹)ᵢⱼ [bⱼ − cⱼ (Σ_{kl} c_k (A⁻¹)_{kl} b_l − N) / (Σ_{mn} c_m (A⁻¹)_{mn} c_n)]`.
- **Widths and cutoff (section IV).** Each Gaussian's decay length differs from the next by the factor
  1.5; at least three Gaussians per site are needed, and three to four with the smallest
  "variance" between 0.5 and 1 a.u. give dipoles within 0.1 D (above 1 a.u. the results degrade
  abruptly). The tests use `G_c²/2 = 3 Ry`, as printed (CP2K's `GCUT` √6 bohr⁻¹ is the same number,
  `G_c² = 6 bohr⁻²`, if the paper's energy unit is read as Hartree). Varying `G_c` from 1 to 9 Ry
  changes the total energy by under 0.13 meV. The paper does not say whether "variance" is `r_c`
  or `r_c²`.
- **Method of the numbers.** All test systems were computed with the PAW method and the local
  density approximation (no parametrization is named), a 30 Ry wave-function cutoff (40 Ry for the
  F entries of Table I), in an fcc supercell whose periodic images are about 6 Å apart. Molecular
  geometries are not given anywhere in the paper.
- **Limits it states.** A homonuclear diatomic's charges are always half the molecular charge, so a
  point-charge model cannot reproduce its quadrupole; dummy atoms carrying Gaussians are the remedy.

The tables of charges. A minus sign is typeset as "2" in the text extraction of the PDF and read as
"−" here.

Table II, charges (e) of the hydrogen or oxygen atom: present theory, charge equilibration (QEq,
Rappe and Goddard), and charges derived from measured electrostatic moments:

| Compound | Atom | Present | QEq | Experiment |
|---|---|---|---|---|
| HF | H | 0.405 | 0.46 | 0.41 |
| H₂O | H | 0.325 | 0.35 | 0.33 |
| NH₃ | H | 0.275 | 0.24 | 0.27 |
| CH₄ | H | 0.140 | 0.15 | 0.14 |
| C₂H₄ | H | 0.148 | 0.15 | 0.17 |
| C₂H₆ | H | 0.019 | 0.16 | 0.016 ± 0.07 (as printed) |
| CO₂ | O | −0.345 | −0.45 | −0.33 |

Table III, histidine (the tripeptide Ala–His–Ala for the two comparison columns). Present / QEq /
AMBER, in e; a dash is a blank in the paper:

| Atom | Present | QEq | AMBER | Atom | Present | QEq | AMBER |
|---|---|---|---|---|---|---|---|
| C1 | 0.58 | 0.02 | 0.04 | O11 | −0.48 | −0.46 | −0.50 |
| C2 | −0.35 | −0.20 | −0.10 | H12 | 0.11 | 0.29 | 0.23 |
| C3 | −0.07 | 0.16 | −0.03 | H13 | 0.08 | 0.09 | 0.02 |
| C4 | 0.19 | 0.12 | 0.20 | H14 | 0.11 | 0.11 | 0.04 |
| C6 | 0.14 | 0.20 | 0.24 | H15 | 0.09 | 0.14 | 0.04 |
| C9 | 0.45 | — | — | H16 | 0.00 | 0.14 | 0.03 |
| N5 | −0.59 | −0.32 | −0.51 | H17 | 0.33 | — | — |
| N7 | −0.02 | −0.50 | −0.15 | H18 | 0.31 | — | — |
| N8 | −0.87 | — | — | H19 | 0.41 | — | — |
| O10 | −0.45 | — | — | H20 | 0.10 | 0.14 | 0.04 |

The paper lists each atom's bonded neighbors (for example C1: C2, N8, C9, H16). Table I also gives,
for the same method, ionization potentials and electron affinities of atoms B, C, N, O, F and
molecular dipoles (CO 0.09 D, HF 1.83 D, H₂O 1.87 D, NH₃ 1.49 D, HCN 3.10 D); those are energies and
dipoles, not charges.

Verdict: `½(Mulliken + Löwdin)` is not Blöchl's charges. Blöchl's charges are fitted to the
density's electrostatics; Mulliken and Löwdin charges are partitions of `tr(P S)` by basis function,
which involve no electrostatics, and their mean is no fit. The oracle's own comment calls it an
approximation ("approximated via symmetric Mulliken-Löwdin projection", `population.rs:138`). The
oracle's DDAPC is a fit to the potential, but of point charges on a 26-point cube-and-octahedron set,
not Blöchl's Gaussian fit.

No literature test case exists for a molecular Gaussian code. The printed charges come from a
plane-wave PAW/LDA calculation in a periodic cell, at geometries the paper does not state, and the
paper defines the fit only as a sum over the reciprocal lattice of that cell. The charges are
therefore computed for a molecule in a periodic orthorhombic box, the paper's own setting, and
tested against CP2K as an independent reference ("Test against CP2K"); the printed digits of Tables II and III are
not reproduced.

#### The box form (`Bloechl`, `DDAPC`)

`population(Bloechl(cell; gcut, min_radius, pfactor, num_gauss), r, bs, mol)` fits the molecule's
total charge density (the nuclei as point charges, minus the electrons) as the paper does:

- The reciprocal lattice is that of the orthorhombic `cell`: `G = 2π (n₁/L₁, n₂/L₂, n₃/L₃)`, with
  `0 < |G| < G_c`.
- The Fourier components of the electron density are analytic. In the Hermite form of
  `_hermite_density`, a primitive pair is `Σ_tuv d_tuv ∂_P^(tuv) exp(−p|r − P|²)`, whose transform is
  `(π/p)^(3/2) exp(−G²/4p) exp(−i G·P) Σ_tuv d_tuv (−iG_x)^t (−iG_y)^u (−iG_z)^v`. A nucleus
  transforms to `Z exp(−i G·R)`, and a model Gaussian of Eq. 3 to `exp(−G² r²/4) exp(−i G·R)`.
- The weight is Eq. 15's `4π (G² − G_c²)²/(G² G_c²)`, the constraint `Σq = N` with `N` the total
  charge, solved as one linear system (Eqs. 16–18). Every Gaussian is scaled by `1/√A_ii` first: the
  Gaussians of one atom are nearly dependent below `G_c`, and the scaling lowers the condition number
  of water's system from 1e9 to 5e5. The system is solved in Float64 for either element type.
- Per-wave-vector work is `_density_ft` and `_bloechl_accumulate!`, per-item kernels of isbits
  arguments, under a plain loop over the wave vectors.
- The fit does not depend on where the molecule lies in the cell: a shift multiplies the density's
  and every Gaussian's transform by the same phase. Measured on water/6-31G in a 20 bohr cube: 2.3e-12.
- Defaults are CP2K's `FORCE_EVAL/DFT/DENSITY_FITTING`
  (<https://manual.cp2k.org/trunk/CP2K_INPUT/FORCE_EVAL/DFT/DENSITY_FITTING.html>, read 2026-12-18):
  `GCUT` 2.44948974 (√6), `MIN_RADIUS` 0.264588604 Å (0.5 bohr), `PFACTOR` 1.5, `NUM_GAUSS` 3. That
  `MIN_RADIUS` is the `r_c` of Eq. 3 (rather than another width convention) is an assumption of this
  implementation; it is not stated on the manual page.

Water/6-31G RHF in a 20 bohr cube gives O −0.90126, H +0.45063 (the 30 bohr cube: −0.90184,
+0.45092; the box matters at the 6e-4 level).

#### Test against CP2K

CP2K 2025.1 (git:9635df4) implements the fit as `FORCE_EVAL/PROPERTIES/FIT_CHARGE` with the
`DENSITY_FITTING` section above, and prints "DDAP FULL DENSITY charges". The two programs were compared
on the same density, not on two self-consistent calculations:

- CP2K ran water with GPW (GTH-PADE pseudopotentials, DZVP-MOLOPT-GTH, a 20 bohr cell, no periodic images)
  and printed its density on its 120³ real-space grid (`TOT_DENSITY_CUBE`, `E_DENSITY_CUBE`,
  `test/reference/cp2k/gpw_water.inp`).
- What CP2K fits is the total charge density: the printed charges sum to 0.000000, not to the six valence
  electrons, and the manual describes `TOT_DENSITY_CUBE` as "the combined density of the valence electrons and
  charge-balanced core". The cube is positive where the electrons dominate, so the charge density is its negative.
  The cores are Gaussians of exponent `1/2 r_loc²` (8.154466 for O, 12.5 for H, as CP2K prints); the electron cube
  minus these cores equals the total cube within the cubes' rounding (1.0e-5 against the bound 3.7e-4).
- `test/reference/cp2k/reduce_cubes.jl` transforms the cubes on the cell's reciprocal lattice with FFTL (a test-only
  dependency) and stores the components with `|G| < G_c`, about 970 numbers, in `gpw_water_density_g.toml`; the
  cube files (23 MB each) are not stored.
- The fit of that transform with CP2K's `G_c`, radii and cell gives O −0.633463, H +0.316732 against CP2K's
  −0.633455, +0.316727.

The cube prints 5 significant digits, so each value is off by at most `5e-6 · 10^⌈log10 |f|⌉`. The fitted charge is
linear in the density, so the rounding moves charge `a` by `Σ_r δf_r φ_a(r)`, with `φ_a` the real-space form of the
fit operator (`charge_spectra` in `reduce_cubes.jl`). The worst case, `Σ_r e_r |φ_a(r)|`, is 1.9e-4 (O) and 1.2e-4
(H); the standard deviation of independent roundings is 6.2e-6 and 3.2e-6. The test gates the difference
on the worst case plus 5e-7 for CP2K's six printed decimals; the measured differences are 8.0e-6 and 4.5e-6.

A self-consistent comparison does not close at this level. CP2K's all-electron GAPW Hartree–Fock for water/6-31G
(the basis of `data/basis_sets/6-31g.gbs`, a 20 bohr cell) is 4.7e-4 Ha above QuantumEngine's, with O −0.909120
against −0.901257 and a dipole 1.0 % apart. The grids, the plane-wave cutoff, `LMAXN0`, the cell size and the
truncation radius of the exchange potential each move CP2K's energy by 1e-7 or less; `EPS_FIT` 1e-8 moves it by 1.7e-5
Ha. The remaining difference is in GAPW's treatment of the density, which the fit comparison above does not need.

#### Charges fitted to the electrostatic potential

[`esp_charges`](@ref QuantumEngine.SCF.esp_charges)`(kind, r, bs, mol)` fits point charges on the atoms to the molecule's electrostatic
potential at the points of `kind`, by least squares with the total charge as a constraint, and returns them in an `ESPFit` with the
root-mean-square error and the condition number of the fit. The potential is that of the nuclei and the total density
([`potential!`](@ref QuantumEngine.Integrals.potential!)); the external point charges of a molecule are not part of it.

- `CHELPG()`: a cubic grid of 0.3 Å that reaches 2.8 Å beyond the nuclei, without the points inside the exclusion spheres and those
  farther than 2.8 Å from every atom. The rule and the radii (H 1.45, C 1.5, N 1.7, O 1.7 Å, the "short" set) are those of the manual of
  Breneman's own program, `chelpg.man` in the archive of the Computational Chemistry List
  (`server.ccl.net/cca/software/SOURCES/FORTRAN/chelpg/`). The method's paper is C. M. Breneman and K. B. Wiberg, *J. Comput. Chem.* **11**, 361 (1990),
  doi:10.1002/jcc.540110311, which was not opened.
- `MerzKollman()`: spheres of 1.4, 1.6, 1.8 and 2.0 times the radii GAMESS uses (H 1.2, C 1.5, N 1.5, O 1.4 Å, and so on to Cl), at about one point per Å² on
  circles of latitude, without the points inside another atom's sphere. The rule and the radii are those of `vdw_surface.py` of
  `github.com/cdsgroup/resp` at e0da367e (BSD-3-Clause), which follows GAMESS.

An element without a published radius is an error that names it: Zn and Cu, for example. `radii = :bondi` takes the van der Waals radii
of Bondi and of Mantina et al., and a vector gives one radius per atom, in Å.

`equal` and `fixed` constrain the fit. A group of equal charges is one unknown and a fixed charge a known number, so both hold exactly, and only
the total charge needs a multiplier. `restraint = (a, b, hydrogens)` is the hyperbolic restraint of RESP. Its equations (Bayly et al., *J. Phys. Chem.* **97**, 10269 (1993),
doi:10.1021/j100142a004, not opened) are those the same package states in `espfit.py`: `a/√(q² + b²)` on the diagonal, solved again until the charges settle.

Against published charges:

| Case | Reference | Result |
|---|---|---|
| CHELPG, water, RHF/STO-3G, 0.956 Å, 104.5° | the manual: 8280 grid cells, 3953 points; O −0.6182, H 0.3091 and 0.3092 | 8280 cells, 3953 points; O −0.61825, H 0.30910 and 0.30915 |
| RESP, acetic acid, RHF/6-31G*, both stages | `test_resp.py` of the same package, from R.E.D. III.5 and GAMESS, to 5e-4 | 534 points; both stages within 3.5e-6 |

**The points are part of RESP.** The restraint is weighed against a sum over the points, and the charge of a buried atom such as a methyl carbon is poorly
determined (condition number 1.7e3 for acetic acid), so another set of points on the same spheres gives other charges. The largest difference from the published charges
of acetic acid, first stage, for Lebedev points in the place of the circles of latitude:

| Lebedev points per Å² | each point counted once | each weighted with its area in Å² |
|---|---|---|
| 1 | 0.045 | 0.024 |
| 2 | 0.111 | 0.029 |
| 4 | 0.122 | 0.014 |
| 6 | 0.148 | 0.012 |

`density` is therefore a property of the method to leave alone when the charges are to be compared with those of a force field.

**Reading the result.** `condition` is the condition number of the normal matrix on the charges the constraints leave free. A metal inside a cluster has
no nearby point, so the potential hardly depends on its charge as long as its neighbors compensate, and the number is large.

**Rotation.** The grid of CHELPG keeps its axes when the molecule turns, as in the published method, so its charges depend on the orientation. A translation and a
cyclic permutation of the axes (x to y, y to z, z to x) change nothing. For any other rotation the charges move by at most `√C_aa ‖V − Jq‖`, with `J` the inverse distances and `V` the
potential at the new points, `q` the old charges and `C` the inverse of the normal matrix on the charges that sum to zero. On a distorted H3O+ (RHF/STO-3G, one
rotation) the charges move by at most 7.3e-4 for CHELPG and 5.6e-4 for the Merz–Kollman points, whose circles keep the z axis; the bound there is 0.037 and 0.035.

**Time.** The charges beside the converged Hartree–Fock run they follow, 6-31G, milliseconds, Linux gate host at 2000 MHz, medians of 15 calls, CHELPG on benzene at one thread a single call
(`bench/results/esp_charges_2026-12-22.jsonl`). The oracle has no such charges.

| Molecule | Threads | SCF | CHELPG | Merz–Kollman |
|---|---|---|---|---|
| water | 1 | 3.9 | 58.2 | 4.4 |
| water | 4 | 3.9 | 16.5 | 1.8 |
| benzene | 1 | 1105 | 2880 | 222 |
| benzene | 4 | 1111 | 757 | 67.7 |

### Level shift, damping and the stabilizer

These change the iteration path only: the returned orbitals and energies come from the unshifted,
unmixed Fock matrix of the last input density, so a converged answer does not depend on them
(measured on water/6-31G at `energy_tol = 1e-10`: 9.9e-14 Ha with `level_shift = 0.3`, 1.4e-14 Ha
with `damping = 0.5`).

[`level_shift!`](@ref QuantumEngine.SCF.level_shift!)`(F, Shalf, P, shift, ws)` adds
`shift · X⁻ᵀ(I − Shalf P Shalf)X⁻¹` to `F` in the AO basis, the oracle's form (`utils.rs:320-367`)
with `X⁻¹ = Shalf`. With the total density of a restricted run (occupation 2) the occupied orbitals
of `P` move by `−shift` and the virtual ones by `+shift`; with the spin density of one channel of an
unrestricted run (occupation 1) the occupied ones stay and the virtual ones move by `+shift`, as the
oracle's RHF and UHF apply it. `scf_step!` applies it from iteration 1 on to a copy of the mixed
Fock matrix, with the input density, whenever the shift of the iteration is not zero:

    shift = options.level_shift + s_osc + stab.shift

`s_osc = 0.20` Ha when the iteration oscillates (`sign_flips ≥ 8` and `|ΔE| > 0.1`, judged after the
sign-flip count and before the stabilizer resets it) and 0 otherwise, and `stab.shift` is the
stabilizer's. The oracle's RHF uses `level_shift` alone when it is positive and the oscillation
shift only otherwise (`scf_cycle.rs:567-572`), and it has no stabilizer shift; the sum changes the
path only.

`damping = d > 0` replaces the Fock schedule of [`mix!`](@ref QuantumEngine.SCF.mix!) by
`(1 − d)F + d F_prev` at every iteration (`F_prev` is `H` at iteration 0); the density mixing rule
stays. The damping in effect is `options.damping` as given while the stabilizer has added nothing
(`stab.damping == 0`), any value in `[0, 1)` included; once the stabilizer has added damping it is
`min(options.damping + stab.damping, 0.9)`, so the cap bounds what the stabilizer adds and a
configured `options.damping > 0.9` is lowered to 0.9 by the first trigger. This is the oracle's UHF
`current_damping` after the same triggers (`uhf.rs:108`, `:281`). The oracle's RHF reads neither
`damping` nor its stabilizer's damping.

[`stabilize!`](@ref QuantumEngine.SCF.stabilize!) runs in every iteration of a run with
`auto_stabilize` (the default), after the sign-flip count and before the DIIS push; Restricted and
Unrestricted share the oracle's UHF stabilizer (`uhf.rs:215-289`):

- It triggers on an energy jump, with DIIS on, from iteration 6 (0-based `iter > 5`) and
  `|E_old| > 1e-10`, when the energy rises by more than `min(diis_reset_threshold, 0.01) |E_old|`;
  or on an oscillation, `sign_flips ≥ 2` from iteration 6.
- A trigger keeps the newest 4 pairs of every DIIS (both spins under Unrestricted) when
  `sign_flips > 3`, otherwise the newest 6, and sets `sign_flips` to 0.
- Each trigger counts one jump (`jumps`, the oracle's `n_jumps`, which counts every trigger, an
  oscillation included) and raises the damping by 0.15 up to 0.9. An oscillation also counts one
  oscillation (`oscillations`, the oracle's `n_oscillations`, raised only on a trigger whose
  oscillation condition holds). The level shift rises by 0.1 Ha up to 2.0 Ha on a trigger when
  `robust`, after it `jumps > 2` or `oscillations > 0`: the first oscillation trigger and every
  later trigger raise the shift, and jumps alone raise it from the third.
- A fall of the energy does not trigger, however large. Counted as a jump, the falls of a bent H3
  (UHF/STO-3G), more than 1% of its small energy in many iterations, raise the damping to 0.9, and the run
  does not converge in 50 iterations; it takes 28 otherwise.
- The damping and the shift are never lowered again. Halving them in every quiet iteration, or after
  3, 5 or 10 quiet ones, was measured: a restricted open-shell PBE run of H2O⁺ then oscillates anew and does
  not converge in 200 iterations, nor, up to 5, one of OH.

Differences from the oracle's UHF, each changing the path only:

- The oracle's `set_max_vecs` (`uhf.rs:273-274`) also lowers the DIIS capacity for later pushes;
  `reset!` keeps the newest pairs and the subspace stays `diis_subspace`.
- The stabilizer's shift adds to `level_shift` and is capped on its own; the oracle raises
  `current_level_shift`, which starts at `level_shift`, and caps the sum at 2.0 (`uhf.rs:109`,
  `:285`).
- The oracle applies Fock damping only under `use_fock_damping || robust_convergence`
  (`uhf.rs:371`); QuantumEngine applies it whenever the damping in effect is positive.
- The oracle damps only from iteration 1 (`iter > 0`, `uhf.rs:371`) and its `F_prev` is the
  previous unmixed Fock matrix (`uhf.rs:380`); QuantumEngine damps from iteration 0, with `F_prev = H`
  there, and its `F_prev` is the previous mixed matrix `Fp`.
- The oracle's robust minimums, damping at least 0.4 (`uhf.rs:370`) and level shift at least 0.1
  (`uhf.rs:384`), are not built; `robust` only lets the first trigger raise the shift.
- The oracle cuts the DIIS subspaces and resets `sign_flips` on a trigger even with
  `auto_stabilize = false` (`uhf.rs:273-276`); QuantumEngine calls `stabilize!` only under
  `auto_stabilize`, so without it nothing is cut or reset.
- QuantumEngine pushes each spin's DIIS pair from iteration 0; the oracle's UHF pushes from
  iteration 2 (`uhf.rs:358`).
- QuantumEngine mixes each spin's density `½P_new + ½P` while `(sign_flips ≥ 2 || iter < 3)` and
  that spin's extrapolation was not used. The oracle's UHF has no such mixing; its only density
  damping, `(1 − damping)P_new + damping P` without `use_fock_damping` (`uhf.rs:399-403`), is not
  built.
- QuantumEngine adds the oscillation shift (0.2 Ha) for both references; in the oracle it is
  RHF-only, and its UHF shifts by `current_level_shift` alone (`uhf.rs:384`).

### Smearing

With `smearing = :fermi_dirac` or `:gaussian` and width `w = smearing_width` (Ha),
[`occupations!`](@ref QuantumEngine.SCF.occupations!) gives orbital `i` of a channel the occupation
`g f_i` (`g = 2` restricted, 1 per spin unrestricted), with `x_i = (ε_i − μ)/w` and the Fermi level
μ set so that `Σ_i g f_i` is the channel's electron count; an unrestricted run has one μ per spin,
each spin keeping its own count. The run's energy is then the free energy `E − TS`, and
`energy_components.entropy` holds `−TS` of the occupations of the last diagonalization. While the
density mixing `½P_new + ½P` is active, the input density also carries the earlier occupations, so
the term belongs to the newest of them only; at convergence `P = P_new` and the two agree.

| `smearing` | `f(x)` | `−TS` |
|---|---|---|
| `:fermi_dirac` (`w = k_B T`) | `1/(1 + e^x)` | `w Σ_i g [f_i ln f_i + (1 − f_i) ln(1 − f_i)]` |
| `:gaussian` (`w = σ`) | `½ erfc(x)` | `−(w/(2√π)) Σ_i g e^{−x_i²}` |

A Fermi–Dirac part with `f_i` or `1 − f_i` equal to zero contributes zero; both are computed from
`e^{−|x|}`, so neither overflows and each keeps its relative accuracy where it is small.

**The Fermi level.** μ is found by bisection on `[min ε − c, max ε + c]`, `c = 40w + 1`. At the
lower end every `x_i ≥ 40 + 1/w`, so the count is below `g n e^{−40}`; at the upper end it is above
`g n (1 − e^{−40})`. The bracket is checked before the bisection, and a bracket that does not contain
the root (an end not finite, or `|ε|` so large that adding `c` rounds away) throws a
`NumericalError`. The bisection halves the bracket until the count at the midpoint equals the
electron count or the midpoint equals an end, and that midpoint is μ. The first condition matters
when the gap is far wider than `w`: every μ in the gap then gives the exact count, with occupations
that round to exactly `g` and 0, and bisecting on would end at the lower edge of that range, where
the highest occupied orbital holds one rounding less than `g`. Water/6-31G (gap 0.7 Ha) at
`w = 1e-6` Ha gives occupations exactly 2 and 0, an entropy term of 0 and the energy and iteration
count of the unsmeared run ("smearing: zero-width limit"). Otherwise the bisection stops at
adjacent floats. The occupations at μ then hold the electron count N within, to first order in
`eps`, the sum of three terms:

- `g n s |μ| eps / w` from the bisection: μ lies within `ulp(μ) ≤ eps |μ|` of where the computed
  count crosses N, and `|dN/dμ| ≤ g n s / w` with `s = max f(1 − f) = ¼` for Fermi–Dirac and
  `s = max e^{−x²}/√π = 1/√π` for Gaussian smearing;
- `g n eps` from the rounding of `x = (ε − μ)/w` (`|Δx| ≤ 2 eps |x|`, which moves each `g f` by at
  most `2 eps g max|x f′(x)| ≤ ½ g eps`; `max|x f′|` is 0.224 for Fermi–Dirac and
  `1/√(2πe) = 0.242` for Gaussian smearing), once in the count the bisection compares and once in
  the occupations;
- `2 (n + 3) N eps` from evaluating each `f` (within `4 eps` relative) and summing the `n`
  non-negative terms (within `(n − 1) eps N`), again once in each.

The first term, one ulp of μ times `dN/dμ`, exceeds the rounding of the sum when `w` is small: on
random spectra (`sort(randn(n))`, 3000 per case) it misses N by up to 161 `N eps` at `n = 40`,
`w = 0.001`. `occupations!` therefore takes one more step, `g f_i ← g f_i + g f_i (1 − f_i) δ` with
`δ = (N − Σ g f)/(g Σ f(1 − f))`, skipped when `Σ f(1 − f) = 0` (every `f` is 0 or 1 and the sum is
exact). For Fermi–Dirac smearing it is a Newton step in μ, since `df/dμ = f(1 − f)/w`; for Gaussian
smearing it is a weighting that keeps `0 ≤ f ≤ 1` and fixes the sum, not the exact `df/dμ`. After it
the occupations sum to N within `2 γ_(n+1) N`, `γ_k = k eps/(1 − k eps)`: the rounding of the sum
that sets `δ` and of a later sum (`γ_n N` each) and of the `n` updates (`eps N / 2`). On the same
36000 spectra (Fermi–Dirac and Gaussian, `n` = 13, 40 and 100, `w` = 0.01 and 0.001) the largest
error is 0.048 of that bound and every occupation stays in `[0, g]` ("smearing: occupations sum to
the electron count"), against 21 spectra over it before the step. The entropy term is that of the
occupations at μ, before the step. `Gradients.energy_weighted_density!` checks the occupations against the same bound. On
H2/6-31G at 4 bohr with `w = 0.01` Ha both kinds sum to N exactly ("smearing: electron count").

The bisection takes at most 127 passes (Float64; 70 in Float32) on constructed spectra of 2 to 4
orbitals with the Fermi level near 0, where `ulp(μ)` is smallest, at widths from 1e-6 to 1 Ha and
with energies up to ±1000 Ha: near the root the computed count equals N over a range of μ about
`eps N / |dN/dμ|` wide, and a midpoint in that range stops it before the bracket reaches `ulp(μ)`.

A channel without electrons has zero occupations and a zero entropy term, the limit μ → −∞.

**The literature.** The Fermi–Dirac form is the independent-particle case of Mermin's
finite-temperature density functional (N. D. Mermin, "Thermal properties of the inhomogeneous
electron gas", Phys. Rev. 137, A1441 (1965)): the grand potential `Ω = Σ_i g f_i ε_i − TS − μ Σ_i g f_i`
with the entropy of independent fermions, `S = −k_B Σ_i g [f_i ln f_i + (1 − f_i) ln(1 − f_i)]`, is
stationary in `f_i` exactly at the Fermi–Dirac occupations. The Gaussian form is order 0 of the
smearing of M. Methfessel and A. T. Paxton ("High-precision sampling for Brillouin-zone integration
in metals", Phys. Rev. B 40, 3616 (1989)), whose order-0 step function is `½ erfc(x)`. The two
citations were checked against the publisher's records; the entropy terms are derived here from the
property below rather than copied from the papers' text.

**The derivative property.** At fixed μ, `∂Ω/∂ε_k = g f_k + g (ε_k − μ) f_k′ + ∂(−TS)/∂ε_k`, with
`f′ = df/dε`. For Fermi–Dirac, `f′ = −f(1 − f)/w` and `ln(f/(1 − f)) = −x`, so
`∂(−TS)/∂ε_k = w g f_k′ [ln f_k − ln(1 − f_k)] = −g (ε_k − μ) f_k′`. For the Gaussian,
`f′ = −e^{−x²}/(√π w)`, so `g (ε_k − μ) f_k′ = −g x_k e^{−x_k²}/√π`, and
`∂(−TS)/∂ε_k = −(w/(2√π)) g (−2 x_k/w) e^{−x_k²} = g x_k e^{−x_k²}/√π`. In both, the last two terms
cancel and `∂Ω/∂ε_k = g f_k`. At a fixed electron count μ depends on ε, and
`∂(Σ ε g f − TS)/∂ε_k = ∂Ω/∂ε_k + (∂Ω/∂μ + N) ∂μ/∂ε_k`; the bracket is zero (`∂Ω/∂μ = −N` by the
same cancellation), so `∂(Σ ε g f − TS)/∂ε_k = g f_k`: the free energy's change with an orbital
energy is that orbital's occupation, as for integer occupations. The item "smearing: free energy
derivative" checks it by automatic differentiation (PureTaylor) for every orbital and both kinds.

**The oracle.** `src/scf/occupations.rs` holds `find_fermi_level` (`:10-46`),
`fermi_dirac_occupations` (`:49-65`) and `calculate_electronic_entropy` (`:68-83`), none of which is
called elsewhere in the oracle; its input keyword `smearing`/`smear <T>` (kelvin) sets
`smearing_temp` (`parser.rs:165-166`; the structured input's `scf.smearing` sets it too, `parser.rs:766`),
which no computation reads. It has Fermi–Dirac only: Gaussian
smearing is named in the module comment (`:4`) and has no function and no keyword. Where the two
differ:

- No spin factor: occupations and the entropy sum are per orbital in `[0, 1]`
  (`kT Σ_i [n_i ln n_i + (1 − n_i) ln(1 − n_i)]`, `:76-82`), so a closed-shell caller would pass
  `N/2` and double them. QuantumEngine carries `g`.
- Below 1 K (`:17-20`) `find_fermi_level` returns `ε[round(n) − 1]` (0-based) without bisecting, and
  the entropy is 0 (`:72`). QuantumEngine has no such switch: a width `w > 0` is always smeared, and
  a small one gives integer occupations by rounding, as above.
- The bisection (`:26-45`) runs on the fixed bracket `[ε_1 − 1, ε_last + 1]`, which is not checked
  and does not contain the root when `k_B T` is not small against 1 Ha; it stops at
  `|Σ f − n| < 1e-9`, and after `max_iter` halvings returns the midpoint without an error. With
  `n < 1e-10` it returns `ε_1 − 1` (`:16`). QuantumEngine checks its wider bracket and bisects until
  the count is exact or the bracket cannot shrink.
- `k_B = 3.166811563e-6` Ha/K (`:22`, `:54`, `:73`); CODATA 2018 gives
  `Units.BOLTZMANN_K / Units.HARTREE_TO_JOULE` = 3.166811563455608e-6, a relative difference of
  −1.4e-10. QuantumEngine takes the width in Ha and uses `Units`' constants.
- Occupations are set to exactly 0 and 1 beyond `|β(ε − μ)| > 50` (`:60-61`), and the entropy sums
  only `1e-12 < n_i < 1 − 1e-12` (`:78`). QuantumEngine evaluates every orbital, with exact zeros
  only where `e^{−|x|}` underflows.

Gaussian smearing is beyond the oracle and reachable from the Julia API only (`docs/src/parity.md`).

### Parity

Each run at `energy_tol = 1e-10` (`DirectJK`, one thread), against Fermi.jl and against the oracle's
captures (`test/scf_rhf_tests.jl`):

| Case | Iterations | E − Fermi.jl (Ha) | E − capture (Ha) |
|---|---|---|---|
| water RHF/STO-3G | 16 | −1.6e-13 | +1.4e-13 |
| water RHF/6-31G | 18 | +7.1e-14 | −8.4e-13 |
| H2 RHF/STO-3G, 1.4 bohr | 2 | −2.0e-14 | +2.3e-13 |
| water RHF/6-31G with two point charges | 19 | — | −3.1e-12 |

The point-charge case is `water_rhf_631g_charges_1e10`, read from its `charges` block by `parse_inp`;
its point-charge terms add −1.2611 Ha to the nuclear term.

The O2 triplet UHF/6-31G, default guess, `DirectJK`, accurate Boys function, against the 1e-10
capture `o2_uhf_631g_1e10` (tolerance 1e-7 Ha): at `energy_tol = 1e-8` E − capture = −3.55e-9 Ha in
13 iterations, and at 1e-10 the same energy, −149.5455536891 Ha. The capture stops on `|ΔE| < 1e-10`
alone and lies 3.45e-9 Ha above the oracle's 1e-12 capture. ⟨S²⟩ − 2 = 0.03347. The core guess reaches the same state in 14 iterations.

The DIIS error is formed as `A − Aᵀ` with `A = (F P) S`, which equals `FPS − SPF` in exact
arithmetic but is rounded differently from the oracle's two products; this changes only the path,
and the converged energies above agree with the captures within 8.4e-13 Ha.

### Iteration noise against the floors

Water RHF/STO-3G and 6-31G and the O2 triplet UHF/6-31G (both spin channels together), Float64
converged at `energy_tol = 1e-10` and Float32 at the auto tolerances, then iterated on by
`scf_step!`: the largest `|ΔE|`, `‖FPS − SPF‖` and `max|ΔP|` over a window, each divided by its floor computed with the constants 8, 4 and 4.
In Float64 the commutator and the density change still fall geometrically for some 50 iterations
after the stop, so the 10 iterations right after it measure convergence, not noise; the noise is
the level they settle at (iterations 51 to 200 after the stop). `|ΔE|` is noise from the first.

| Case | `T` | window | `|ΔE|` | commutator | `max|ΔP|` |
|---|---|---|---|---|---|
| STO-3G | Float64 | 1–10 after | 0.54 | 27.9 | 3321 |
| STO-3G | Float64 | 51–200 after | 0.54 | 0.02 | 0.57 |
| 6-31G | Float64 | 1–10 after | 1.50 | 137.7 | 9623 |
| 6-31G | Float64 | 51–200 after | 1.07 | 0.03 | 1.15 |
| STO-3G | Float32 | 1–10 after | 0.75 | 0.021 | 1.82 |
| 6-31G | Float32 | 1–10 after | 0.86 | 0.024 | 2.14 |
| O2 UHF | Float64 | 1–10 after | 0.68 | 176.4 | 27077 |
| O2 UHF | Float64 | 51–200 after | 1.13 | 0.016 | 1.68 |
| O2 UHF | Float32 | 1–10 after | 0.45 | 0.015 | 4.31 |
| O2 UHF | Float32 | 51–200 after | 0.56 | 0.005 | 0.51 |

The Float64 energy constant is 32, the next power of two above 2 × 1.50 × 8, and the Float64
density constant 16, the next above 2 × 1.15 × 4; the O2 noise (2 × 1.13 × 8 = 18.1 and
2 × 1.68 × 4 = 13.4) stays within them. The Float32 constants are 8, 4 and 4; its density noise
reaches about twice that floor on water and 4.3 times on O2 in the first 10 iterations after the
stop. The commutator noise is below 1/16 of its floor in every case.

## Coupled-perturbed response

A [`ResponseWorkspace`](@ref QuantumEngine.SCF.ResponseWorkspace) holds the response of a converged
restricted or unrestricted Hartree–Fock or Kohn–Sham result to real symmetric perturbations: the
linear-response operator `G_σ[D] = J[D_α + D_β] − c_x K[D_σ] + V_xc,σ^(1)[D]` of the run's J/K path and,
for a functional, the exchange-correlation kernel of an
[`XCSecondWorkspace`](@ref QuantumEngine.DFT.XCSecondWorkspace)
([`response_apply!`](@ref QuantumEngine.SCF.response_apply!)), the orbital response of
`(ε_a − ε_i) U_ai + (C_vᵀ G_σ[C_v U C_oᵀ + C_o Uᵀ C_vᵀ] C_o)_ai = rhs_ai`
([`solve_response!`](@ref QuantumEngine.SCF.solve_response!)), the right-hand side of the nuclear
perturbations ([`response_rhs!`](@ref QuantumEngine.SCF.response_rhs!)), the first-order density
([`perturbed_density!`](@ref QuantumEngine.SCF.perturbed_density!)) and the first-order
energy-weighted density
([`energy_weighted_derivative!`](@ref QuantumEngine.SCF.energy_weighted_derivative!)). For Hartree–Fock
these are eqs. (50), (51), (54) and (57) of J. A. Pople, R. Krishnan, H. B. Schlegel and J. S. Binkley, Int. J. Quantum Chem. Symp. 13, 225
(1979), in spin orbitals. A restricted result works with total densities: its operator is `J[D] − (c_x/2) K[D] + V_xc^(1)[D]`.

The solver is preconditioned conjugate gradients, one recurrence per right-hand side and one pass over
the integrals per iteration for every right-hand side not yet converged (in blocks under the memory
budget). The operator is symmetric and positive definite at a stable minimum; a direction with
`pᵀ(A + B)p ≤ 0` is an error. A state with a degenerate open shell, such as the ²Π ground state of OH,
has a zero mode (the rotation of the hole within the degenerate pair): the system is solvable only for
right-hand sides orthogonal to it.

## Input conversion

[`scf_from_input`](@ref QuantumEngine.SCF.scf_from_input)`(f, inp, mol, bs, logger)` runs the
Hartree–Fock calculation of an `InputFile`, calls `f(result)` on the full
[`SCFResult`](@ref QuantumEngine.SCF.SCFResult) and returns the
[`SCFSummary`](@ref QuantumEngine.SCF.SCFSummary). The reference, the J/K path and the starting
guess are values of the input, and each is an `if` whose branches call the next stage, so the
function has a concrete return type.

The options map one to one: `scf_convergence` is `energy_tol`, `conv_tol_density` is `density_tol`
(the commutator threshold keeps its default), `diis_reset_threshold`, `max_iterations`, `damping`
(when above `1e-10`), `level_shift`, `auto_stabilize` and `robust_convergence` carry over, and a
`smearing` temperature `T` in K is Fermi–Dirac smearing of width `BOLTZMANN_K / HARTREE_TO_JOULE · T`
in Ha. Another element type than `Float64` takes the commutator threshold as 100 and the density threshold, when `conv_tol_density` is absent, as 10 times `scf_convergence`, each capped at the larger of `1e-5` and `FLOOR_MULTIPLE` times the type's floor for a basis of unit norms; a threshold below the floor of the system then throws as in `SCFState`. An `AutoReference` is restricted for a singlet and unrestricted otherwise; an explicit `uhf`
on a singlet runs the unrestricted reference (`parity.md`).

The J/K path without density fitting is `PackedJK` when the packed integral store fits
`memory_limit_bytes`, and `DirectJK` otherwise, whatever the worker count: `PackedJK` runs serially
inside J/K, and a run on it takes one worker throughout (the log line names the requested count). The test of the choice runs water/6-31G at
`memory_limit_bytes` equal to the store's size (`PackedJK`) and one byte below (`DirectJK`). With
density fitting the path follows `use_ri_j` and `use_ri_k` (`RIJK`, `RIJ`, `RIK`) on `aux_basis`, and
an omitted `aux_basis` is `def2-universal-jkfit`, with a logged note.

The input key `guess sad`, `guess gwh` or `guess core` (no oracle counterpart) selects
[`SADGuess`](@ref QuantumEngine.SCF.SADGuess), `GWHGuess` or `CoreGuess`; without it the run takes
the `DefaultGuess`. `guess_charges` and `guess_spins` hold one integer per atom for `SADGuess`; the
reader refuses them without `guess sad` or with another count than the atoms, and refuses an
unknown guess word, in both modes.

With `load_checkpoint` the run starts from the checkpoint file `checkpoint` when
[`compatible`](@ref QuantumEngine.SCF.compatible) says so. A missing, unreadable or corrupt file, or one
of the other spin treatment or element type, always throws the error of the read. An incompatible
checkpoint (another molecule, charge, multiplicity or basis) throws the error of the mismatch or,
with `lenient`, logs a warning and starts from the input's `guess` (the default guess when it has none). The function reads `checkpoint` and
never writes it.

An input that asks for what is not built throws `NotImplemented` before anything is computed, naming
the specification section: coupled cluster of an open shell, EOM-CCSD and the F12 methods (`22 coupled-cluster extensions`), CASSCF and DLPNO-MP2
(`23 multireference and local correlation`), an effective core potential
(`14-embedding §ECP`), a van der Waals kernel other than D3(BJ) (`14-embedding §dispersion`), DMFT
(`25 DMFT and IQA`), ADMM (`04-scf §ADMM`), EDIIS (`04-scf §EDIIS`), a lattice (`15-planewaves`), F12 (`22 coupled-cluster extensions`) and ONIOM (`14-embedding §ONIOM`). ZORA (`99-open-questions §Q-SCOPE`). `nbo` and `fragments` are the driver's.
`compute_mode` `gpu` and `hybrid` run on the device of the `backend` that the caller gives ([Graphics processors](@ref)).

## Speed gate

Each SCF kernel and whole SCF run is timed against the Rust oracle `quantum_engine` through its
timing harness (`bench/oracle_gate.jl`, `bench/oracle_harness`). The speed-up is
`t_oracle / t_QE` (above 1: QuantumEngine is faster), each time the median of per-call times:
`t_QE` pooled over 7 rounds of 10 calls, `t_oracle` over the 10 cached calls of the oracle build
(`release`, or `native` with `-C target-cpu=native`) with the lower median. The reference is the
oracle at 8871d5f1; a kernel whose timed oracle call reaches no function changed since be9ed6b keeps
its be9ed6b timing (the commit column). The whole SCF runs stop at `scf_convergence` 1e-8 for the
oracle and at `energy_tol = 1e-8` with the other criteria at their defaults for QuantumEngine;
`scf_rik` (RI-K on exact J, which the oracle lacks) is timed against the oracle's exact `scf_rhf`
run. Each whole SCF run is guarded: an untimed QuantumEngine run at `energy_tol = 1e-10` agrees with
the oracle's 1e-10 capture within 1e-9 Ha (RHF, RI-J) or 1e-7 Ha (UHF), and the RI-J+RI-K and RI-K
energies lie within the RI fitting bound of the auxiliary set from QuantumEngine's exact-exchange run.
Every RI context of the gate is built with `relative_cutoff = 0`: the oracle drops metric eigenvalues
at the absolute cutoff 1e-10 alone.

Four whole-SCF rows have no oracle arm (`QE_ONLY_ROWS` in `bench/oracle_gate.jl`): the oracle stops at
argon and has no restricted open-shell SCF. They are the UHF run of [CuCl4]2- (def2-SVP, doublet, from the
`SADGuess` of Cu²⁺ with `newton_below = 1e-2`), its ROHF run (default guess, `newton_below = 1e-2`), the RHF run of
[ZnCl4]2- (def2-SVP) and the ROHF run of O2
triplet/6-31G, each on the in-core integral store at `energy_tol = 1e-8`. `measure` prints their median
time, iteration count and time per iteration, and for ROHF the ratio of that time per iteration to the
UHF run's of the same case; no speed-up and no verdict. The guard of the UHF run of [CuCl4]2- and of the RHF
run of [ZnCl4]2- is the recorded energy (−3476.3373037740 and −3615.2057937466 Ha) within 1e-8 Ha; a ROHF energy
must lie above the unrestricted energy of its case within 1e-7 Ha: the oracle's UHF capture
(−149.545553684343 Ha) for O2, the recorded UHF energy for [CuCl4]2-.

### Linux gate host

AMD Ryzen AI 7 350, clock locked at 2000 MHz, Julia 1.13.5
(`bench/results/oracle_gate_scf_measure_2026-12-18.json`). Minimum speed-up of the 52 SCF cells:
1.197 (benzene `level_shift`, 1 thread). This run predates the peak-RSS columns.

| Case | Auxiliary set | Kernel | Threads | QuantumEngine | Oracle | Oracle build, commit | Speed-up | QE peak RSS | Oracle peak RSS |
|---|---|---|---|---|---|---|---|---|---|
| water | — | `orthogonalizer` | 1 | 14.4 µs | 20.23 µs | native, be9ed6b | 1.4 | — | — |
| water | — | `eigen` | 1 | 11.79 µs | 17.15 µs | native, be9ed6b | 1.46 | — | — |
| water | — | `roothaan_x` | 1 | 13.55 µs | 19.08 µs | native, be9ed6b | 1.41 | — | — |
| water | — | `roothaan` | 1 | 13.6 µs | 39.6 µs | native, be9ed6b | 2.91 | — | — |
| water | — | `density` | 1 | 386 ns | 636 ns | release, be9ed6b | 1.65 | — | — |
| water | — | `diis` | 1 | 1.95 µs | 21.25 µs | native, be9ed6b | 10.87 | — | — |
| water | — | `level_shift` | 1 | 15.59 µs | 19.93 µs | native, be9ed6b | 1.28 | — | — |
| water | — | `gwh` | 1 | 14.09 µs | 41.32 µs | native, be9ed6b | 2.93 | — | — |
| water | — | `populations` | 1 | 4.22 ms | 82.98 ms | native, 8871d5f | 19.67 | — | — |
| water | — | `orthogonalizer` | 4 | 14.37 µs | 20.37 µs | native, be9ed6b | 1.42 | — | — |
| water | — | `eigen` | 4 | 11.81 µs | 16.66 µs | native, be9ed6b | 1.41 | — | — |
| water | — | `roothaan_x` | 4 | 13.79 µs | 17.94 µs | native, be9ed6b | 1.3 | — | — |
| water | — | `roothaan` | 4 | 13.72 µs | 39.31 µs | native, be9ed6b | 2.87 | — | — |
| water | — | `density` | 4 | 355 ns | 676 ns | release, be9ed6b | 1.9 | — | — |
| water | — | `diis` | 4 | 1.94 µs | 21.2 µs | native, be9ed6b | 10.91 | — | — |
| water | — | `level_shift` | 4 | 15.68 µs | 19.69 µs | native, be9ed6b | 1.26 | — | — |
| water | — | `gwh` | 4 | 14.12 µs | 41.78 µs | native, be9ed6b | 2.96 | — | — |
| water | — | `populations` | 4 | 4.22 ms | 83.64 ms | native, 8871d5f | 19.81 | — | — |
| benzene | — | `orthogonalizer` | 1 | 346.39 µs | 540.49 µs | native, be9ed6b | 1.56 | — | — |
| benzene | — | `eigen` | 1 | 305.61 µs | 407.92 µs | native, be9ed6b | 1.33 | — | — |
| benzene | — | `roothaan_x` | 1 | 372.75 µs | 473.97 µs | native, be9ed6b | 1.27 | — | — |
| benzene | — | `roothaan` | 1 | 372.63 µs | 997.79 µs | native, be9ed6b | 2.68 | — | — |
| benzene | — | `density` | 1 | 5.67 µs | 8.89 µs | native, be9ed6b | 1.57 | — | — |
| benzene | — | `diis` | 1 | 17.16 µs | 468.73 µs | native, be9ed6b | 27.31 | — | — |
| benzene | — | `level_shift` | 1 | 437.21 µs | 523.5 µs | native, be9ed6b | 1.2 | — | — |
| benzene | — | `gwh` | 1 | 377.69 µs | 1.01 ms | native, be9ed6b | 2.67 | — | — |
| benzene | — | `populations` | 1 | 284.65 ms | 6.57 s | native, 8871d5f | 23.09 | — | — |
| benzene | — | `orthogonalizer` | 4 | 350.44 µs | 661.59 µs | native, be9ed6b | 1.89 | — | — |
| benzene | — | `eigen` | 4 | 305.27 µs | 490.59 µs | native, be9ed6b | 1.61 | — | — |
| benzene | — | `roothaan_x` | 4 | 376.04 µs | 578.07 µs | native, be9ed6b | 1.54 | — | — |
| benzene | — | `roothaan` | 4 | 378.11 µs | 1.21 ms | native, be9ed6b | 3.21 | — | — |
| benzene | — | `density` | 4 | 5.74 µs | 20.34 µs | release, be9ed6b | 3.54 | — | — |
| benzene | — | `diis` | 4 | 16.86 µs | 466.9 µs | native, be9ed6b | 27.7 | — | — |
| benzene | — | `level_shift` | 4 | 438.52 µs | 683.2 µs | native, be9ed6b | 1.56 | — | — |
| benzene | — | `gwh` | 4 | 380.65 µs | 1.21 ms | native, be9ed6b | 3.18 | — | — |
| benzene | — | `populations` | 4 | 284.48 ms | 6.76 s | native, 8871d5f | 23.75 | — | — |
| water | — | `scf_rhf` | 1 | 7.9 ms | 946.53 ms | native, 8871d5f | 119.87 | — | — |
| water | — | `scf_rhf` | 4 | 7.91 ms | 317.26 ms | native, 8871d5f | 40.09 | — | — |
| benzene | — | `scf_rhf` | 1 | 1.46 s | 422.22 s | native, 8871d5f | 288.59 | — | — |
| benzene | — | `scf_rhf` | 4 | 1.46 s | 112.9 s | native, 8871d5f | 77.09 | — | — |
| o2 | — | `scf_uhf` | 1 | 19.86 ms | 4.95 s | native, 8871d5f | 249.25 | — | — |
| o2 | — | `scf_uhf` | 4 | 19.79 ms | 1.54 s | native, 8871d5f | 77.83 | — | — |
| water | def2-universal-jkfit | `scf_rij` | 1 | 45.52 ms | 2.68 s | native, 8871d5f | 58.89 | — | — |
| water | def2-universal-jkfit | `scf_rij` | 4 | 21.54 ms | 907.17 ms | native, 8871d5f | 42.12 | — | — |
| water | def2-svp-jkfit | `scf_rij` | 1 | 38.28 ms | 1.36 s | native, 8871d5f | 35.57 | — | — |
| water | def2-svp-jkfit | `scf_rij` | 4 | 15.33 ms | 459.21 ms | native, 8871d5f | 29.96 | — | — |
| water | def2-universal-jkfit | `scf_rijk` | 1 | 16.7 ms | 4.16 s | native, 8871d5f | 249.01 | — | — |
| water | def2-universal-jkfit | `scf_rijk` | 4 | 14.4 ms | 1.66 s | native, 8871d5f | 115.57 | — | — |
| water | def2-svp-jkfit | `scf_rijk` | 1 | 7.54 ms | 1.02 s | native, 8871d5f | 135.78 | — | — |
| water | def2-svp-jkfit | `scf_rijk` | 4 | 6.55 ms | 443.99 ms | native, 8871d5f | 67.74 | — | — |
| water | def2-universal-jkfit | `scf_rik` | 1 | 51 ms | 946.53 ms | native, 8871d5f | 18.56 | — | — |
| water | def2-universal-jkfit | `scf_rik` | 4 | 25.03 ms | 317.26 ms | native, 8871d5f | 12.68 | — | — |

The RI-J gradient cell `g_ri_j` (water, def2-svp-jkfit) was re-timed alone on the same host, clock
locked at 2000 MHz before and after, at QuantumEngine commit b2548a4d, with the cached oracle arm
(`bench/results/oracle_gate_scf_measure_2026-12-18_g_ri_j_svp.json`; the re-timed `g_ri_k` cells are
in `..._g_ri_k.json`). Each cell is the median of 7 rounds of 10 calls.

| Case | Auxiliary set | Kernel | Threads | QuantumEngine | Oracle | Oracle build, commit | Speed-up | QE peak RSS | Oracle peak RSS |
|---|---|---|---|---|---|---|---|---|---|
| water | def2-svp-jkfit | `g_ri_j` | 1 | 5.94 ms | 484.95 ms | native, 8871d5f | 81.7 | — | — |
| water | def2-svp-jkfit | `g_ri_j` | 4 | 5.03 ms | 157.19 ms | native, 8871d5f | 31.23 | — | — |

### Open-shell cells, Linux gate host

The whole-SCF rows of the open-shell work, timed alone on the Linux gate host at a clock locked at
2000 MHz (checked before and after), 7 rounds of 10 calls (`bench/results/oracle_gate_scf_measure_2026-12-18_open_shell.json`,
which holds every raw sample), at QuantumEngine commit baa5bb9f. Every row runs on the in-core
integral store (`jk` = `packed`, `nworkers = 1`), so the thread count changes only the BLAS and
population threads. No guard failed. The QuantumEngine arm of benzene, of the QE-only `cucl4` and
`zncl4` rows and of the O2 `scf_rohf` pair (one kernel group with the `cucl4` rows, whose warm-up call
exceeds 2 s) is a single call; the oracle arm uses its stored 10 calls. The oracle's peak resident memory is not recorded on this host
(its Mac rows are below).

The Julia runtime baseline, `using QuantumEngine` at `-t 4,0 --gcthreads=1,0`, is 332 MiB
([Oracle timing measurements](gradients.md)). The peak resident set size of a QuantumEngine row
(`Sys.maxrss`) is 1288 to 1369 MiB on every row below, the 8 ms water row and the 66 s `cucl4` row alike.

| Case | Kernel | Threads | QuantumEngine | Oracle | Speed-up | QE peak RSS |
|---|---|---|---|---|---|---|
| water | `scf_rhf` | 1 | 8.09 ms | 946.53 ms | 117.07 | 1310 MiB |
| water | `scf_rhf` | 4 | 7.98 ms | 317.26 ms | 39.78 | 1288 MiB |
| benzene | `scf_rhf` | 1 | 1.49 s | 422.22 s | 282.65 | 1315 MiB |
| benzene | `scf_rhf` | 4 | 1.47 s | 112.90 s | 76.99 | 1305 MiB |
| o2 | `scf_uhf` | 1 | 19.99 ms | 4.95 s | 247.59 | 1311 MiB |
| o2 | `scf_uhf` | 4 | 20.13 ms | 1.54 s | 76.51 | 1308 MiB |

The oracle stops at argon and has no restricted open-shell SCF, so these rows have no oracle arm, no
speed-up and no verdict: the time, the iteration count and the time per iteration. `vs UHF` is the time
per iteration of the ROHF run over that of the UHF run of the same case and threads.

| Case | Kernel | Threads | Time | Iterations | Time per iteration | vs UHF | QE peak RSS |
|---|---|---|---|---|---|---|---|
| [CuCl4]2- | `scf_uhf` | 1 | 55.86 s | 21 | 2.660 s | — | 1291 MiB |
| [CuCl4]2- | `scf_uhf` | 4 | 55.84 s | 21 | 2.659 s | — | 1367 MiB |
| [CuCl4]2- | `scf_rohf` | 1 | 65.17 s | 20 | 3.259 s | 1.225 | 1314 MiB |
| [CuCl4]2- | `scf_rohf` | 4 | 65.72 s | 20 | 3.286 s | 1.236 | 1360 MiB |
| [ZnCl4]2- | `scf_rhf` | 1 | 11.87 s | 20 | 0.593 s | — | 1292 MiB |
| [ZnCl4]2- | `scf_rhf` | 4 | 12.00 s | 20 | 0.600 s | — | 1369 MiB |
| O2 (6-31G) | `scf_rohf` | 1 | 16.58 ms | 12 | 1.382 ms | 1.452 | 1301 MiB |
| O2 (6-31G) | `scf_rohf` | 4 | 17.14 ms | 12 | 1.428 ms | 1.490 | 1288 MiB |

A ROHF iteration takes 1.23 to 1.49 times a UHF iteration on these cases; the whole ROHF run is
shorter than the UHF run on O2 (16.58 ms against 19.99 ms) and longer on [CuCl4]2- (65.17 s against 55.86 s).
The two runs of a case differ in iteration count and, for [CuCl4]2-, in guess.

The cells above are not re-timed after later commits because the code they run is unchanged in effect: since dc2d5f72
`resume_scf` calls `unpark!` and `park!` on the builder, which do nothing for a builder whose
`jk` is not a `JKWorkspace` (every row here: packed store); the `ChunkWorkers` changes are not reached
without a worker pool; `_newton_cg!` (the `[CuCl4]2-` rows) checks the same six lengths in two calls, once per
conjugate-gradient solve; `resume_scf` is split into a `try`/`finally` wrapper and `_resume_scf`, and the
state is built through `_assemble_state`, each once per run; `park!`/`unpark!` forwarders in the decorators and
the stability analysis are not called by these rows; the remaining source changes are in the gradient, DFT,
double-hybrid and RI paths, which these rows do not run.

The Mac `scf_rhf` and `scf_uhf` rows below were timed at commit 2bd37641, before the restricted open-shell,
SADGuess and Newton changes to `state.jl`, and the four QE-only rows have no Mac cell.

### Open-shell cells re-timed at 06b28388

Every cell above ran code that later commits changed (the packed J/K build, `state.jl`, `fock.jl`, and for
`scf_roks` and `g_total` the XC and gradient paths), so each was re-timed at QuantumEngine commit 06b28388
on both hosts, 3 rounds of 10 calls in one warm process per thread count, medians of the per-call times,
oracle arms read from the cache (`bench/results/oracle_gate_open_shell_2026-12-19.json` holds every raw
sample and both hosts' rows). The Linux host ran at a clock locked at 2000 MHz, checked before and after;
the Apple M6 clock cannot be pinned. A call over 2 s is a single sample. The oracle's peak resident set
size is recorded on the Mac only. The Julia runtime baseline is 332 MiB ([Oracle timing measurements](gradients.md)).
No guard failed and no cell is at or below 1.

The `g_total` cells of O2 are timed at QuantumEngine commit d263b1e0 (Linux and Apple M6, 1 and 4 threads);
the timing arm closes the SCF state before the gradient workspace opens. `g_total` of O2 has no cached
oracle entry for the Apple M6, so its two Apple M6 cells are QuantumEngine only. The 4-thread `g_total`
time is slower than the 1-thread time on both hosts (Linux 53.81 vs 50.77 ms, Apple M6 16.29 vs 15.25 ms).

#### Linux gate host

| Case | Kernel | Threads | QuantumEngine | Oracle | Oracle build, commit | Speed-up | QE peak RSS | Oracle peak RSS |
|---|---|---|---|---|---|---|---|---|
| benzene | `scf_rhf` | 1 | 1.32 s | 422.22 s | native, 8871d5f | 320.73 | 1645 MiB | — |
| benzene | `scf_rhf` | 4 | 600.07 ms | 112.9 s | native, 8871d5f | 188.15 | 1529 MiB | — |
| O2 (6-31G) | `g_total` | 1 | 50.77 ms | 6.74 s | native, 8871d5f | 132.74 | — | — |
| O2 (6-31G) | `g_total` | 4 | 53.81 ms | 2.06 s | release, 8871d5f | 38.35 | — | — |
| O2 (6-31G) | `scf_uhf` | 1 | 19.59 ms | 4.95 s | native, 8871d5f | 252.67 | 1591 MiB | — |
| O2 (6-31G) | `scf_uhf` | 4 | 11.8 ms | 1.54 s | native, 8871d5f | 130.48 | 1544 MiB | — |
| water | `scf_rhf` | 1 | 7.81 ms | 946.53 ms | native, 8871d5f | 121.24 | 1592 MiB | — |
| water | `scf_rhf` | 4 | 6.18 ms | 317.26 ms | native, 8871d5f | 51.32 | 1559 MiB | — |

Rows with no oracle arm:

| Case | Kernel | Threads | Time | Iterations | Time per iteration | QE peak RSS |
|---|---|---|---|---|---|---|
| [CuCl4]2- | `scf_rohf` | 1 | 57.14 s | 19 | 3.01 s | 1657 MiB |
| [CuCl4]2- | `scf_rohf` | 4 | 18.06 s | 19 | 950.6 ms | 1391 MiB |
| [CuCl4]2- | `scf_uhf` | 1 | 48.52 s | 21 | 2.31 s | 1656 MiB |
| [CuCl4]2- | `scf_uhf` | 4 | 14.19 s | 21 | 675.86 ms | 1641 MiB |
| O2 (6-31G) | `scf_rohf` | 1 | 16.43 ms | 13 | 1.26 ms | 1155 MiB |
| O2 (6-31G) | `scf_rohf` | 4 | 10.39 ms | 13 | 799.38 µs | 1183 MiB |
| O2 (6-31G) | `scf_roks` | 1 | 446.36 ms | 9 | 49.6 ms | 1585 MiB |
| O2 (6-31G) | `scf_roks` | 4 | 173.34 ms | 9 | 19.26 ms | 1655 MiB |
| [ZnCl4]2- | `scf_rhf` | 1 | 9.38 s | 20 | 469.03 ms | 1571 MiB |
| [ZnCl4]2- | `scf_rhf` | 4 | 2.94 s | 20 | 146.76 ms | 1636 MiB |

#### Apple M6

| Case | Kernel | Threads | QuantumEngine | Oracle | Oracle build, commit | Speed-up | QE peak RSS | Oracle peak RSS |
|---|---|---|---|---|---|---|---|---|
| benzene | `scf_rhf` | 1 | 345.12 ms | 174.49 s | release, 8871d5f | 505.61 | 1637 MiB | 11 MiB |
| benzene | `scf_rhf` | 4 | 171.99 ms | 50.78 s | native, 8871d5f | 295.27 | 1648 MiB | 15 MiB |
| O2 (6-31G) | `scf_uhf` | 1 | 5.27 ms | 2.15 s | release, 8871d5f | 408.31 | 1543 MiB | 8 MiB |
| O2 (6-31G) | `scf_uhf` | 4 | 3.6 ms | 732.05 ms | release, 8871d5f | 203.53 | 1546 MiB | 15 MiB |
| water | `scf_rhf` | 1 | 1.96 ms | 388.93 ms | release, 8871d5f | 198.08 | 1571 MiB | 14 MiB |
| water | `scf_rhf` | 4 | 1.8 ms | 146.1 ms | release, 8871d5f | 81.04 | 1536 MiB | 15 MiB |

Rows with no oracle arm:

| Case | Kernel | Threads | Time | Iterations | Time per iteration | QE peak RSS |
|---|---|---|---|---|---|---|
| [CuCl4]2- | `scf_rohf` | 1 | 20.33 s | 19 | 1.07 s | 1850 MiB |
| [CuCl4]2- | `scf_rohf` | 4 | 9.13 s | 19 | 480.56 ms | 1852 MiB |
| [CuCl4]2- | `scf_uhf` | 1 | 17.29 s | 21 | 823.41 ms | 1848 MiB |
| [CuCl4]2- | `scf_uhf` | 4 | 6.72 s | 21 | 319.79 ms | 1851 MiB |
| O2 (6-31G) | `g_total` | 1 | 15.25 ms | — | — | 1543 MiB |
| O2 (6-31G) | `g_total` | 4 | 16.29 ms | — | — | 1530 MiB |
| O2 (6-31G) | `scf_rohf` | 1 | 4.28 ms | 13 | 328.86 µs | 1543 MiB |
| O2 (6-31G) | `scf_rohf` | 4 | 3 ms | 13 | 230.61 µs | 1546 MiB |
| O2 (6-31G) | `scf_roks` | 1 | 158.68 ms | 9 | 17.63 ms | 1658 MiB |
| O2 (6-31G) | `scf_roks` | 4 | 68.44 ms | 9 | 7.6 ms | 1671 MiB |
| [ZnCl4]2- | `scf_rhf` | 1 | 2.84 s | 20 | 142.03 ms | 1839 MiB |
| [ZnCl4]2- | `scf_rhf` | 4 | 1.23 s | 20 | 61.69 ms | 1853 MiB |

### Cells of the step gate: reused and re-timed

A speed gate needs one machine: QuantumEngine faster than the oracle on the Linux gate host is the verdict, and
the Apple M6 is a second microarchitecture only, so the gate adds no Apple M6 cell. A cell is re-timed only when
code it runs changed after its measurement. The gate covers the SCF kernels, the whole-SCF rows and the integral
and Kohn–Sham rows that the SCF runs; the `g_*` rows belong to the gradient gate.

- Kernels `orthogonalizer`, `eigen`, `roothaan_x`, `roothaan`, `density`, `diis`, `level_shift` and `gwh`: measured at QuantumEngine commit 68f9f8af
  (`bench/results/oracle_gate_scf_measure_2026-12-18.json`), the code they run is unchanged at HEAD
  (`orthogonal.jl`, `eigen.jl`, `diis.jl`, `stabilize.jl`, `gwh_guess!`, `density!` and `occupations!` without
  smearing).
- `populations`: measured at 3b86ceff, whose `OracleDDAPC` takes the shared kernel of the electrostatic potential
  (`bench/results/oracle_gate_scf_measure_2026-12-22_populations.json`).
- `scf_rhf` and `scf_uhf`: measured at 06b28388 (`oracle_gate_open_shell_2026-12-19.json`, above); `src/` is
  identical at 06b28388 and at c2f283d9, and later commits change its formatting and one `public` declaration only.
- `scf_rij`, `scf_rijk` and `scf_rik`: measured at c2f283d9 on the Linux gate host, 3 rounds, oracle arms from the
  cache, `bench/results/oracle_gate_scf_measure_2026-12-19_scf_ri.json`. The clock lock read locked at 2000 MHz
  before the run and the check after it read 3995 MHz achieved under load, so the lock after the run is not
  verified; every speed-up is 13.4 or more. `scf_rijk` with `def2-universal-jkfit` takes 7.6 ms on one thread and
  14.1 ms on four, and is 546.6 and 117.8 times faster than the oracle's respective runs.
- The integral kernels `overlap`, `kinetic`, `nuclear_sweep`, `core_hamiltonian`, `h_overlap`, `h_kinetic`,
  `h_nuclear`, `eri_sweep`, `j`, `jk`, `k`, `ri_j`, `ri_j_direct`, `ri_k`, `ri_k_direct`, `ri_2c`, `ri_3c_sweep`,
  `ri_mo`, `mo_oovv` and `mo_ovov` (85 cells on water and benzene, 1 and 4 threads): measured at 28c2dad7, whose
  `src/` equals c2f283d9's apart from formatting and the evaluator's refusal of non-Hartree–Fock inputs
  (`bench/results/oracle_gate_scf_measure_2026-12-19_step03_kernels.json`). The smallest speed-up is 2.54
  (`overlap`, water, 4 threads).
- `scf_dft` on water with `pbe`, `pbe0`, `b3lyp` and `b2plyp` (`def2-svp-jkfit`), 1 and 4 threads: measured at
  28c2dad7 (`bench/results/oracle_gate_scf_measure_2026-12-19_scf_dft_<functional>.json`). The speed-ups are 8.37
  and 6.81 (`pbe`), 11.16 and 8.04 (`pbe0`), 12.56 and 7.02 (`b3lyp`), 8.84 and 7.07 (`b2plyp`).
- `scf_dft` on water with `tpss`, and on benzene and O2 with `pbe`: no stored oracle time; QuantumEngine only.
- The clock was locked at 2000 MHz before each run of this section; no reading was taken after a run.
- The Apple M6 cells of `oracle_gate_scf_mac_2026-12-18.json` stand as tabled above.

| Case | Auxiliary set | Kernel | Threads | QuantumEngine | Oracle | Speed-up |
|---|---|---|---|---|---|---|
| water/6-31G | def2-universal-jkfit | `scf_rij` | 1 | 42.254 ms | 2680.61 ms | 63.44 |
| water/6-31G | def2-universal-jkfit | `scf_rij` | 4 | 20.216 ms | 907.17 ms | 44.87 |
| water/6-31G | def2-svp-jkfit | `scf_rij` | 1 | 27.628 ms | 1361.65 ms | 49.29 |
| water/6-31G | def2-svp-jkfit | `scf_rij` | 4 | 15.319 ms | 459.21 ms | 29.98 |
| water/6-31G | def2-universal-jkfit | `scf_rijk` | 1 | 7.607 ms | 4158.06 ms | 546.62 |
| water/6-31G | def2-universal-jkfit | `scf_rijk` | 4 | 14.123 ms | 1663.95 ms | 117.82 |
| water/6-31G | def2-svp-jkfit | `scf_rijk` | 1 | 7.638 ms | 1023.27 ms | 133.97 |
| water/6-31G | def2-svp-jkfit | `scf_rijk` | 4 | 6.583 ms | 443.99 ms | 67.45 |
| water/6-31G | def2-universal-jkfit | `scf_rik` | 1 | 29.327 ms | 946.53 ms | 32.28 |
| water/6-31G | def2-universal-jkfit | `scf_rik` | 4 | 23.646 ms | 317.26 ms | 13.42 |

### Apple M6

Apple M6, clocks not pinnable, Julia 1.13.5, OpenBLAS 0.3.30, oracle harnesses built on the Mac
with rustc 1.100.0 (`bench/results/oracle_gate_scf_mac_2026-12-18.json`). The rounds started at a
1-minute load average of 2.36 and ended at 3.08. Minimum speed-up of the 52 SCF cells: 1.13 (water
`level_shift`, 4 threads). A call over 2 s is timed once (the oracle's benzene `populations` and
whole SCF runs). The peak resident set size is that of the process running one whole-SCF row: for
QuantumEngine a Julia process, its runtime and compiled code included (`Sys.maxrss`); for the
oracle the harness process (`/usr/bin/time -l`).

| Case | Auxiliary set | Kernel | Threads | QuantumEngine | Oracle | Oracle build, commit | Speed-up | QE peak RSS | Oracle peak RSS |
|---|---|---|---|---|---|---|---|---|---|
| water | — | `orthogonalizer` | 1 | 4 µs | 5.42 µs | native, be9ed6b | 1.35 | — | — |
| water | — | `eigen` | 1 | 3.21 µs | 4.52 µs | release, be9ed6b | 1.41 | — | — |
| water | — | `roothaan_x` | 1 | 4 µs | 5.1 µs | native, be9ed6b | 1.28 | — | — |
| water | — | `roothaan` | 1 | 3.92 µs | 10.42 µs | native, be9ed6b | 2.66 | — | — |
| water | — | `density` | 1 | 84 ns | 167 ns | release, be9ed6b | 1.99 | — | — |
| water | — | `diis` | 1 | 584 ns | 6.5 µs | native, be9ed6b | 11.13 | — | — |
| water | — | `level_shift` | 1 | 4.79 µs | 5.54 µs | release, be9ed6b | 1.16 | — | — |
| water | — | `gwh` | 1 | 4.23 µs | 10.17 µs | release, be9ed6b | 2.4 | — | — |
| water | — | `populations` | 1 | 1.15 ms | 26.88 ms | release, 8871d5f | 23.27 | — | — |
| water | — | `orthogonalizer` | 4 | 3.96 µs | 5.48 µs | native, be9ed6b | 1.38 | — | — |
| water | — | `eigen` | 4 | 3.29 µs | 4.52 µs | native, be9ed6b | 1.37 | — | — |
| water | — | `roothaan_x` | 4 | 3.92 µs | 5.08 µs | native, be9ed6b | 1.3 | — | — |
| water | — | `roothaan` | 4 | 4.56 µs | 10.48 µs | native, be9ed6b | 2.3 | — | — |
| water | — | `density` | 4 | 84 ns | 167 ns | release, be9ed6b | 1.99 | — | — |
| water | — | `diis` | 4 | 583 ns | 6.52 µs | native, be9ed6b | 11.18 | — | — |
| water | — | `level_shift` | 4 | 4.88 µs | 5.5 µs | native, be9ed6b | 1.13 | — | — |
| water | — | `gwh` | 4 | 4.46 µs | 10.58 µs | native, be9ed6b | 2.37 | — | — |
| water | — | `populations` | 4 | 1.1 ms | 26.91 ms | native, 8871d5f | 24.52 | — | — |
| benzene | — | `orthogonalizer` | 1 | 111.46 µs | 196.35 µs | release, be9ed6b | 1.76 | — | — |
| benzene | — | `eigen` | 1 | 97.83 µs | 141.6 µs | release, be9ed6b | 1.45 | — | — |
| benzene | — | `roothaan_x` | 1 | 132.23 µs | 175.46 µs | release, be9ed6b | 1.33 | — | — |
| benzene | — | `roothaan` | 1 | 131.6 µs | 394.15 µs | release, be9ed6b | 2.99 | — | — |
| benzene | — | `density` | 1 | 2.21 µs | 4.92 µs | release, be9ed6b | 2.23 | — | — |
| benzene | — | `diis` | 1 | 8.67 µs | 146.98 µs | release, be9ed6b | 16.96 | — | — |
| benzene | — | `level_shift` | 1 | 165.5 µs | 197.96 µs | native, be9ed6b | 1.2 | — | — |
| benzene | — | `gwh` | 1 | 132.63 µs | 376.83 µs | release, be9ed6b | 2.84 | — | — |
| benzene | — | `populations` | 1 | 82.55 ms | 2.22 s | release, 8871d5f | 26.88 | — | — |
| benzene | — | `orthogonalizer` | 4 | 111.54 µs | 252.69 µs | native, be9ed6b | 2.27 | — | — |
| benzene | — | `eigen` | 4 | 97.1 µs | 207.17 µs | native, be9ed6b | 2.13 | — | — |
| benzene | — | `roothaan_x` | 4 | 130.17 µs | 236.52 µs | native, be9ed6b | 1.82 | — | — |
| benzene | — | `roothaan` | 4 | 130.21 µs | 542.13 µs | native, be9ed6b | 4.16 | — | — |
| benzene | — | `density` | 4 | 2.23 µs | 5.29 µs | release, be9ed6b | 2.37 | — | — |
| benzene | — | `diis` | 4 | 8.73 µs | 155.94 µs | native, be9ed6b | 17.86 | — | — |
| benzene | — | `level_shift` | 4 | 166.79 µs | 278.58 µs | native, be9ed6b | 1.67 | — | — |
| benzene | — | `gwh` | 4 | 133.31 µs | 563.5 µs | native, be9ed6b | 4.23 | — | — |
| benzene | — | `populations` | 4 | 91.93 ms | 2.21 s | native, 8871d5f | 24 | — | — |
| water | — | `scf_rhf` | 1 | 2.15 ms | 388.93 ms | release, 8871d5f | 181.07 | 1124 MiB | 14 MiB |
| water | — | `scf_rhf` | 4 | 2.17 ms | 146.1 ms | release, 8871d5f | 67.36 | 1056 MiB | 15 MiB |
| benzene | — | `scf_rhf` | 1 | 401.33 ms | 174.49 s | release, 8871d5f | 434.79 | 1138 MiB | 11 MiB |
| benzene | — | `scf_rhf` | 4 | 413.85 ms | 50.78 s | native, 8871d5f | 122.71 | 1122 MiB | 15 MiB |
| o2 | — | `scf_uhf` | 1 | 5.88 ms | 2.15 s | release, 8871d5f | 366.08 | 1120 MiB | 8 MiB |
| o2 | — | `scf_uhf` | 4 | 5.83 ms | 732.05 ms | release, 8871d5f | 125.57 | 1054 MiB | 15 MiB |
| water | def2-universal-jkfit | `scf_rij` | 1 | 12.39 ms | 971.81 ms | native, 8871d5f | 78.44 | 1052 MiB | 16 MiB |
| water | def2-universal-jkfit | `scf_rij` | 4 | 9.07 ms | 348.18 ms | release, 8871d5f | 38.41 | 1088 MiB | 17 MiB |
| water | def2-svp-jkfit | `scf_rij` | 1 | 10.21 ms | 522.75 ms | release, 8871d5f | 51.2 | 1055 MiB | 15 MiB |
| water | def2-svp-jkfit | `scf_rij` | 4 | 4.98 ms | 193.58 ms | release, 8871d5f | 38.91 | 1074 MiB | 16 MiB |
| water | def2-universal-jkfit | `scf_rijk` | 1 | 5.49 ms | 1.4 s | release, 8871d5f | 254.28 | 1060 MiB | 16 MiB |
| water | def2-universal-jkfit | `scf_rijk` | 4 | 6.17 ms | 563.45 ms | release, 8871d5f | 91.25 | 1081 MiB | 18 MiB |
| water | def2-svp-jkfit | `scf_rijk` | 1 | 2.16 ms | 355.63 ms | native, 8871d5f | 165 | 1139 MiB | 15 MiB |
| water | def2-svp-jkfit | `scf_rijk` | 4 | 1.92 ms | 156.99 ms | release, 8871d5f | 81.57 | 1054 MiB | 17 MiB |
| water | def2-universal-jkfit | `scf_rik` | 1 | 14.35 ms | 388.93 ms | release, 8871d5f | 27.1 | 1124 MiB | 14 MiB |
| water | def2-universal-jkfit | `scf_rik` | 4 | 11.31 ms | 146.1 ms | release, 8871d5f | 12.91 | 1152 MiB | 15 MiB |

### `jk!` at converged densities

`jk!` takes within 10% of the same time at a converged RHF density as at the densities of the
integral gate (`bench/jk_bench.jl`, Apple M6, medians of 7 rounds, `bench/results/jk_mac_2026-12-18.json` and
`jk_scfdensity_mac_2026-12-18.json`). The converged runs use the geometry of `bench/oracle_cases`;
the captured PBE density of water is on the molden file's own, rotated geometry.

| Case | Workers | Gate density | Converged RHF density | Ratio |
|---|---|---|---|---|
| water/6-31G | 1 | 0.824 ms (captured PBE) | 0.830 ms | 0.99 |
| water/6-31G | 4 | 0.338 ms (captured PBE) | 0.353 ms | 0.96 |
| benzene/6-31G | 1 | 251.9 ms (core guess) | 253.6 ms | 0.99 |
| benzene/6-31G | 4 | 86.2 ms (core guess) | 78.9 ms | 1.09 |

The ratio is the gate density's time over the converged density's.

On the Linux timing host (AMD Ryzen AI 7 350, clock locked at 2000 MHz, medians of 7 rounds,
`bench/results/jk_linux_2026-12-19.json` and `jk_scfdensity_linux_2026-12-19.json`) the two densities
agree within 1%:

| Case | Workers | Gate density | Converged RHF density | Ratio |
|---|---|---|---|---|
| water/6-31G | 1 | 2.226 ms (captured PBE) | 2.206 ms | 1.01 |
| water/6-31G | 4 | 0.716 ms (captured PBE) | 0.714 ms | 1.00 |
| benzene/6-31G | 1 | 682.6 ms (core guess) | 678.6 ms | 1.01 |
| benzene/6-31G | 4 | 173.2 ms (core guess) | 173.9 ms | 1.00 |

## API

```@docs
QuantumEngine.SCF
QuantumEngine.SCF.SCFOptions
QuantumEngine.SCF.FLOOR_MULTIPLE
QuantumEngine.SCF.energy_floor
QuantumEngine.SCF.commutator_floor
QuantumEngine.SCF.density_floor
QuantumEngine.SCF.overlap_tol
QuantumEngine.SCF.AbstractReference
QuantumEngine.SCF.RestrictedReference
QuantumEngine.SCF.UnrestrictedReference
QuantumEngine.SCF.RestrictedOpenReference
QuantumEngine.SCF.nspin
QuantumEngine.SCF.EnergyComponents
QuantumEngine.SCF.total
QuantumEngine.SCF.IterationRecord
QuantumEngine.SCF.SCFResult
QuantumEngine.SCF.SCFSummary
QuantumEngine.SCF.correlation_energy
QuantumEngine.SCF.total_density
QuantumEngine.SCF.alpha_density
QuantumEngine.SCF.beta_density
QuantumEngine.SCF.EigenWorkspace
QuantumEngine.SCF.symmetric_eigen!
QuantumEngine.SCF.lowdin_orthogonalizer!
QuantumEngine.SCF.roothaan!
QuantumEngine.SCF.occupations!
QuantumEngine.SCF.density!
QuantumEngine.SCF.rohf_fock!
QuantumEngine.SCF.rohf_gradient!
QuantumEngine.SCF.energy_weighted_density!
QuantumEngine.SCF.DefaultGuess
QuantumEngine.SCF.GWHGuess
QuantumEngine.SCF.CoreGuess
QuantumEngine.SCF.DensityGuess
QuantumEngine.SCF.StartGuess
QuantumEngine.SCF.SADGuess
QuantumEngine.SCF.ground_state_configuration
QuantumEngine.SCF.gwh_guess!
QuantumEngine.SCF.core_guess!
QuantumEngine.SCF.DIIS
Base.push!(::QuantumEngine.SCF.DIIS, ::Any, ::Any)
QuantumEngine.SCF.extrapolate!
QuantumEngine.SCF.reset!
QuantumEngine.SCF.AbstractJKPath
QuantumEngine.SCF.PackedJK
QuantumEngine.SCF.DirectJK
QuantumEngine.SCF.RIJ
QuantumEngine.SCF.RIJK
QuantumEngine.SCF.RIK
QuantumEngine.SCF.JKPath
QuantumEngine.SCF.AbstractMethod
QuantumEngine.SCF.HartreeFock
QuantumEngine.SCF.AbstractFockBuilder
QuantumEngine.SCF.HFBuilder
QuantumEngine.SCF.WithField
QuantumEngine.SCF.FieldBuilder
QuantumEngine.SCF.WithHubbard
QuantumEngine.SCF.HubbardBuilder
QuantumEngine.SCF.WithSolvation
QuantumEngine.SCF.OnDevice
QuantumEngine.SCF.SolvationOptions
QuantumEngine.SCF.SolvationBuilder
QuantumEngine.SCF.KohnSham
QuantumEngine.SCF.KohnShamWord
QuantumEngine.SCF.KSBuilder
QuantumEngine.SCF.fock_builder
QuantumEngine.SCF.fock!
QuantumEngine.SCF.exact_exchange
QuantumEngine.SCF.on_iteration!
Base.close(::QuantumEngine.SCF.HFBuilder)
Base.close(::QuantumEngine.SCF.KSBuilder)
QuantumEngine.SCF.Stabilizer
QuantumEngine.SCF.stabilize!
QuantumEngine.SCF.mix!
QuantumEngine.SCF.level_shift!
QuantumEngine.SCF.SCFState
QuantumEngine.SCF.scf_step!
QuantumEngine.SCF.resume_scf
QuantumEngine.SCF.run_scf
QuantumEngine.SCF.run_workers
QuantumEngine.SCF.davidson
QuantumEngine.SCF.products!
QuantumEngine.SCF.StabilityReport
QuantumEngine.SCF.StabilityWorkspace
QuantumEngine.SCF.ROHFStabilityWorkspace
QuantumEngine.SCF.orbital_hessian_product!
QuantumEngine.SCF.stability
QuantumEngine.SCF.run_scf_follow
QuantumEngine.SCF.ResponseWorkspace
Base.close(::QuantumEngine.SCF.ResponseWorkspace)
QuantumEngine.SCF.response_apply!
QuantumEngine.SCF.orbital_sum_product!
QuantumEngine.SCF.orbital_difference_product!
QuantumEngine.SCF.solve_response!
QuantumEngine.SCF.response_rhs!
QuantumEngine.SCF.perturbed_density!
QuantumEngine.SCF.energy_weighted_derivative!
Base.close(::QuantumEngine.SCF.SCFState)
QuantumEngine.SCF.spin_contamination
QuantumEngine.SCF.Mulliken
QuantumEngine.SCF.Lowdin
QuantumEngine.SCF.OracleDDAPC
QuantumEngine.SCF.Bloechl
QuantumEngine.SCF.population
QuantumEngine.SCF.CHELPG
QuantumEngine.SCF.MerzKollman
QuantumEngine.SCF.esp_points
QuantumEngine.SCF.esp_charges
QuantumEngine.SCF.ESPFit
QuantumEngine.SCF.dipole_moment
QuantumEngine.SCF.scf_from_input
QuantumEngine.SCF.BasisRecord
QuantumEngine.SCF.write_checkpoint
QuantumEngine.SCF.read_checkpoint
QuantumEngine.SCF.compatible
QuantumEngine.SCF.incompatibility
QuantumEngine.IO.QChkDataset
QuantumEngine.IO.QChkGroup
QuantumEngine.IO.QChkContainer
QuantumEngine.IO.qchk_groups
QuantumEngine.IO.qchk_datasets
QuantumEngine.IO.qchk_attributes
QuantumEngine.IO.read_dataset
QuantumEngine.IO.read_attribute
QuantumEngine.IO.read_qchk
QuantumEngine.IO.write_qchk
```
