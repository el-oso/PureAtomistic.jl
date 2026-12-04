# Self-consistent field

`QuantumEngine.SCF` runs the self-consistent field. Its `ArgumentError` and `DimensionMismatch`
messages start with `scf:`, and a cancelled run throws `SCFCancelled`, printed as `scf: <msg>`.

## Options

[`SCFOptions`](@ref QuantumEngine.SCF.SCFOptions)`{T}` holds the options of a run in the
floating-point type `T`; `SCFOptions(; kw...)` is `SCFOptions{Float64}(; kw...)`. Every field is
concrete, and the constructor checks each value and throws an `ArgumentError` naming the field.

| Option | Default | Meaning |
|---|---|---|
| `max_iterations` | 50 | the most iterations (≥ 1) |
| `energy_tol` | 1e-6 (Float64) | threshold on `abs(ΔE)`, Ha |
| `commutator_tol` | `min(100 energy_tol, 1e-5)` (Float64) | threshold on `‖FPS − SPF‖` |
| `density_tol` | `min(10 energy_tol, 1e-5)` (Float64) | threshold on `maximum(abs.(ΔP))` |
| `converge_all` | `true` | all three criteria must hold |
| `diis` | `:cdiis` | `:cdiis` or `:none` (`:ediis`, `:adiis` are refused when a run starts) |
| `diis_subspace` | 6 | Fock matrices kept by DIIS (≥ 2) |
| `diis_start` | `(3, 2)` | first DIIS iteration, restricted and unrestricted |
| `damping` | 0 | weight of the previous Fock matrix, in `[0, 1)` |
| `level_shift` | 0 | virtual-orbital shift, Ha (≥ 0) |
| `auto_stabilize` | `true` | the stabilizer |
| `robust` | `false` | the robust start |
| `diis_reset_threshold` | 0.1 | energy rise that resets DIIS (> 0) |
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

A run in `T` cannot resolve a change below the rounding of the quantities it compares. The floors
are evaluated once, from the first iteration, and fixed for the run:

- energy: [`energy_floor`](@ref QuantumEngine.SCF.energy_floor)`(T, E) = 8 eps(T) |E|`;
- commutator: [`commutator_floor`](@ref QuantumEngine.SCF.commutator_floor)`(T, n, ‖F‖_F, ‖P‖_F, ‖S‖_F) = 4n eps(T) ‖F‖_F ‖P‖_F ‖S‖_F`;
- density: [`density_floor`](@ref QuantumEngine.SCF.density_floor)`(T, n, max|P|) = 4n eps(T) max|P|`.

A requested threshold below its floor is refused with an `ArgumentError`. For `Float64` an omitted
threshold takes its default above. For any other `T` the thresholds are given all three or none:
with none, `auto_tolerances` is `true` and each threshold is
[`FLOOR_MULTIPLE`](@ref QuantumEngine.SCF.FLOOR_MULTIPLE)` = 10` times its floor.

The overlap matrix is orthogonalized with the eigenvalue threshold
[`overlap_tol`](@ref QuantumEngine.SCF.overlap_tol)`(T, n, λ_max) = max(1e-10, n eps(T) λ_max)`,
the larger of the oracle's threshold and the backward error of a symmetric eigensolve in `T`.

## References and results

The reference is a typed argument: [`RestrictedReference`](@ref QuantumEngine.SCF.RestrictedReference)
or [`UnrestrictedReference`](@ref QuantumEngine.SCF.UnrestrictedReference), with
[`nspin`](@ref QuantumEngine.SCF.nspin) 1 and 2. The names differ from the `Input.Reference` values
`Restricted` and `Unrestricted`, so both modules can be loaded together.

A converged run returns an [`SCFResult`](@ref QuantumEngine.SCF.SCFResult)`{R, N, T}` with
`N = nspin(R())`: a restricted result stores the total density, Fock matrix, orbitals, orbital
energies and occupations once, an unrestricted one stores α and β. The total density of an
unrestricted result is computed, never stored; [`total_density`](@ref QuantumEngine.SCF.total_density),
[`alpha_density`](@ref QuantumEngine.SCF.alpha_density) and
[`beta_density`](@ref QuantumEngine.SCF.beta_density) return each as a new matrix. The energy terms
are an [`EnergyComponents`](@ref QuantumEngine.SCF.EnergyComponents), summed in field order by
[`total`](@ref QuantumEngine.SCF.total), and `history` holds one
[`IterationRecord`](@ref QuantumEngine.SCF.IterationRecord) per iteration, numbered from 1.
[`SCFSummary`](@ref QuantumEngine.SCF.SCFSummary) holds the scalar outcome of a run.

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
```
