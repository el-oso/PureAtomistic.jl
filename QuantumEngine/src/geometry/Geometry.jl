"""
    QuantumEngine.Geometry

Geometry optimization on an evaluator `evaluator(mol) -> (E, G)`, where `G` is the `3 × natom`
gradient in Ha/bohr of the energy `E`. It holds the options, state and result of a minimization
(`OptimizationOptions`, `OptimizationState`, `OptimizationResult`), the convergence test
`converged`, the contract `AbstractOptimizer` that every optimizer satisfies through `step!` and
`converged`, and the oracle's `[OPT]` log line and the trajectory frame (`write_opt_line`,
`write_trajectory_frame`).
"""
module Geometry

using StaticArrays: SVector
using StrictMode: @strict_policy
using TypeContracts: @contract, Self
using ..Errors: @msg
using ..System: Atom, Molecule
using ..IO: fmt_exp, fmt_fixed, fmt_int, write_xyz

include("types.jl")

export OptimizationOptions, OptimizationState, OptimizationResult, AbstractOptimizer
export converged, step!, write_opt_line, write_trajectory_frame

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
