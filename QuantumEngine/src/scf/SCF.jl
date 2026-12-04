"""
    QuantumEngine.SCF

The self-consistent field. It holds the run options `SCFOptions`, with the tolerance floors
`energy_floor`, `commutator_floor` and `density_floor`, their multiple `FLOOR_MULTIPLE` and the
overlap threshold `overlap_tol`; the references `RestrictedReference` and `UnrestrictedReference`
(`AbstractReference`, with `nspin`); and the result types `SCFResult`, with its `EnergyComponents`
(summed by `total`), its `IterationRecord` history and the densities `total_density`,
`alpha_density` and `beta_density`, and `SCFSummary`; and the symmetric eigensolver
`symmetric_eigen!` with its buffers `EigenWorkspace`.
"""
module SCF

using StrictMode: @strict_policy
using ..Errors: @msg, NumericalError

include("options.jl")
include("results.jl")
include("eigen.jl")

export SCFOptions, FLOOR_MULTIPLE, energy_floor, commutator_floor, density_floor, overlap_tol
export AbstractReference, RestrictedReference, UnrestrictedReference, nspin
export EnergyComponents, total, IterationRecord, SCFResult, SCFSummary
export total_density, alpha_density, beta_density
export EigenWorkspace, symmetric_eigen!

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
