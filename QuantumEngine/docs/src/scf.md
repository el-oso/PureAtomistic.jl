# Self-consistent field

`QuantumEngine.SCF` holds the options, references and result types of the self-consistent field,
and its symmetric eigensolver.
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
```
