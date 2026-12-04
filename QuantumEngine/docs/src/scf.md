# Self-consistent field

`QuantumEngine.SCF` holds the options, references and result types of the self-consistent field,
its symmetric eigensolver, the orthogonalizer, the Roothaan solve, the occupations and the density,
the starting guesses, the DIIS extrapolation and the Fock builders.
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
| `smearing_width` | 0 | `k_B T` or σ, Ha; positive when `smearing` is not `:none` |
| `nworkers` | 1 | workers of every pool a run opens |
| `memory_limit_bytes` | 512 000 000 | limit of each in-memory store |
| `lenient` | `false` | a nearly linearly dependent basis is a warning, not an error |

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

For `Float64` an omitted threshold takes its default above. For `Float32` the thresholds are given
all three or none: with none, `auto_tolerances` is `true`, the stored thresholds are zero, and each
threshold is defined as
[`FLOOR_MULTIPLE`](@ref QuantumEngine.SCF.FLOOR_MULTIPLE)` = 10` times its floor.

The eigenvalue threshold of the overlap matrix is
[`overlap_tol`](@ref QuantumEngine.SCF.overlap_tol)`(T, n, λ_max) = max(1e-10, n eps(T) λ_max)`,
the larger of the oracle's threshold and the backward error of a symmetric eigensolve in `T`.

## References and results

The reference is a typed argument: [`RestrictedReference`](@ref QuantumEngine.SCF.RestrictedReference)
or [`UnrestrictedReference`](@ref QuantumEngine.SCF.UnrestrictedReference), with
[`nspin`](@ref QuantumEngine.SCF.nspin) 1 and 2. The names differ from the `Input.Reference` values
`Restricted` and `Unrestricted`, so both modules can be loaded together.

The result of a converged run is an [`SCFResult`](@ref QuantumEngine.SCF.SCFResult)`{R, N, T}` with
`N = nspin(R())`: a restricted result stores the total density, Fock matrix, orbitals, orbital
energies and occupations once, an unrestricted one stores α and β. Its arrays hold `T` and have 1-based
axes; others are refused with an `ArgumentError`, never converted to another precision. The total density of an
unrestricted result is computed, never stored; [`total_density`](@ref QuantumEngine.SCF.total_density),
[`alpha_density`](@ref QuantumEngine.SCF.alpha_density) and
[`beta_density`](@ref QuantumEngine.SCF.beta_density) return each as a new matrix. The energy terms
are an [`EnergyComponents`](@ref QuantumEngine.SCF.EnergyComponents), summed in field order by
[`total`](@ref QuantumEngine.SCF.total), and `history` holds one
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
in index order, and returns the entropy term, zero for integer occupations.
[`density!`](@ref QuantumEngine.SCF.density!)`(P, C, occ, ws)` forms `Σ_k occ[k] C[:, k] C[:, k]ᵀ`:
each entry of the lower triangle is summed in ascending `k`, in register tiles, and mirrored, so `P`
is exactly symmetric and every occupation and array type takes the same arithmetic.

## Starting guesses

[`DefaultGuess`](@ref QuantumEngine.SCF.DefaultGuess) is the generalized Wolfsberg–Helmholz guess
for a restricted reference and the core guess for an unrestricted one, as in the oracle.
[`GWHGuess`](@ref QuantumEngine.SCF.GWHGuess) and [`CoreGuess`](@ref QuantumEngine.SCF.CoreGuess)
force either; [`DensityGuess`](@ref QuantumEngine.SCF.DensityGuess) starts from given densities,
orbitals and occupations. [`gwh_guess!`](@ref QuantumEngine.SCF.gwh_guess!) solves the matrix with
`H[i, i]` on the diagonal and `1.75 S[i, j] (H[i, i] + H[j, j]) / 2` off it;
[`core_guess!`](@ref QuantumEngine.SCF.core_guess!) solves `H` and multiplies column 1 of the
orbitals by `beta_break` (the oracle scales the first β orbital by 0.99 when the α and β counts
differ).

## DIIS

[`DIIS`](@ref QuantumEngine.SCF.DIIS)`{T}(nao, subspace)` holds up to `subspace` pairs of a Fock
matrix and its error, with the oracle's rules. [`push!`](@ref Base.push!(::QuantumEngine.SCF.DIIS, ::Any, ::Any))`(d, F, e)`
stores a pair, then takes `min_err`, the smallest Frobenius norm of the stored errors, once, and
drops the oldest pair while more than `subspace` are stored, or more than 3 with the oldest error's
norm above `20 min_err`. [`extrapolate!`](@ref QuantumEngine.SCF.extrapolate!)`(F, d)` needs two
pairs; it solves `[B −1; −1ᵀ 0][c; λ] = [0; −1]` with `B_ij = ⟨e_i, e_j⟩_F` and
`max(1e-7, 8 eps(T)) · max(|B_11|, 1e-12)` added to the diagonal (the oracle's `1e-7` in Float64) by
partial-pivot LU, and writes `F = Σ c_i F_i` when `Σ|c_i| ≤ 4`. A larger sum, or an exactly zero
pivot, drops the oldest pair and repeats the solve. The oracle's solver (faer's partial-pivot LU)
has no zero-pivot test; what it returns for an exactly singular matrix has not been checked. The
errors are stored divided by a power of two near their largest entry and `B` is formed in units of
the largest one's scale; the `extrapolate!` docstring lists the scales checked and the one range
(a largest scale above `2^511` with a much smaller oldest error) where the regularization vanishes.
A pushed `F` or `e` with an entry that is not finite in `T` throws a `NumericalError`.
[`reset!`](@ref QuantumEngine.SCF.reset!)`(d, keep)` keeps the newest `keep` pairs.

## Fock builders

[`fock_builder`](@ref QuantumEngine.SCF.fock_builder)`(method, ref, bs, mol, S, H; nworkers, memory_limit_bytes)`
returns the builder of a method; [`HartreeFock`](@ref QuantumEngine.SCF.HartreeFock) takes its J/K
path, [`PackedJK`](@ref QuantumEngine.SCF.PackedJK) (the in-core packed integrals, serial only) or
[`DirectJK`](@ref QuantumEngine.SCF.DirectJK) (integral-direct, serial or on `nworkers` workers).
[`fock!`](@ref QuantumEngine.SCF.fock!)`(F, b, P, C, occ)` takes one density (restricted) or two
(unrestricted) and forms J and K with one `jk!` call. On the lower triangle it writes
`F = (H + J) − (a_x/2) K` for one density and `F_σ = (H + J_α + J_β) − a_x K_σ` for two, with
`a_x` = [`exact_exchange`](@ref QuantumEngine.SCF.exact_exchange)`(b)` (1 for Hartree–Fock), and
mirrors it, so `F` is exactly symmetric. It returns the Coulomb and exchange energies, traces over
the lower triangles (`½ tr(P J)` and `−¼ a_x tr(P K)`, or `½ Σ_σ tr(P_σ J)` and
`−½ a_x Σ_σ tr(P_σ K_σ)`); the caller adds the one-electron and nuclear terms. `close(b)` stops the
builder's worker pool.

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
QuantumEngine.SCF.nspin
QuantumEngine.SCF.EnergyComponents
QuantumEngine.SCF.total
QuantumEngine.SCF.IterationRecord
QuantumEngine.SCF.SCFResult
QuantumEngine.SCF.SCFSummary
QuantumEngine.SCF.total_density
QuantumEngine.SCF.alpha_density
QuantumEngine.SCF.beta_density
QuantumEngine.SCF.EigenWorkspace
QuantumEngine.SCF.symmetric_eigen!
QuantumEngine.SCF.lowdin_orthogonalizer!
QuantumEngine.SCF.roothaan!
QuantumEngine.SCF.occupations!
QuantumEngine.SCF.density!
QuantumEngine.SCF.DefaultGuess
QuantumEngine.SCF.GWHGuess
QuantumEngine.SCF.CoreGuess
QuantumEngine.SCF.DensityGuess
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
QuantumEngine.SCF.AbstractMethod
QuantumEngine.SCF.HartreeFock
QuantumEngine.SCF.AbstractFockBuilder
QuantumEngine.SCF.HFBuilder
QuantumEngine.SCF.fock_builder
QuantumEngine.SCF.fock!
QuantumEngine.SCF.exact_exchange
QuantumEngine.SCF.on_iteration!
Base.close(::QuantumEngine.SCF.HFBuilder)
```
