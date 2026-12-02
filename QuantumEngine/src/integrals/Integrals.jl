"""
    QuantumEngine.Integrals

Molecular integrals over Cartesian Gaussian shells. It holds the Boys function `boys!` and `boys`,
evaluated from a table of `F_m(i/16)` by Taylor expansion below `BOYS_T_LARGE` and by upward
recurrence from `½√(π/t)` above it, for orders up to `BOYS_M_MAX`; the Hermite expansion
coefficients `hermite_E!` of a Gaussian product; and the shell-pair data `ShellPairData` of a basis
set, indexed by `pair_index`. The submodule `Special` holds `erf` and `erfc`.
"""
module Integrals

using StaticArrays: SVector
using StrictMode: @strict_function, @strict_policy
using ..Basis: BasisSet, ncart, cartesian_component, primitive_norm, ao_range, shell_pairs

include("boys_table.jl")
include("boys.jl")
include("special.jl")
include("hermite.jl")
include("pairs.jl")

export BOYS_T_LARGE, BOYS_M_MAX, boys!, boys
export hermite_E!, pair_index, ShellPairData
public Special

# A policy checks concrete signatures at load; these are the instantiations of the generic `boys!`
# and `hermite_E!` it checks.
@strict_function signatures = [(Vector{Float64}, Int, Float64), (Vector{Float32}, Int, Float32)] boys!
@strict_function signatures = [
    (Array{Float64, 3}, Int, Int, Float64, Float64, Float64),
    (Array{Float64, 3}, Int, Int, Float64, Float64, Float64, Float64),
    (Array{Float32, 3}, Int, Int, Float32, Float32, Float32),
    (Array{Float32, 3}, Int, Int, Float32, Float32, Float32, Float32),
] hermite_E!

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
