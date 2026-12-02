"""
    QuantumEngine.Integrals

Molecular integrals over Cartesian Gaussian shells. It holds the Boys function `boys!` and `boys`,
evaluated from a table of `F_m(i/16)` by Taylor expansion below `BOYS_T_LARGE` and by upward
recurrence from `½√(π/t)` above it, for orders up to `BOYS_M_MAX`. The submodule `Special` holds
`erf` and `erfc`.
"""
module Integrals

using StrictMode: @strict_function, @strict_policy

include("boys_table.jl")
include("boys.jl")
include("special.jl")

export BOYS_T_LARGE, BOYS_M_MAX, boys!, boys
public Special

# A policy checks concrete signatures at load; these are the instantiations of the generic `boys!`
# it checks.
@strict_function signatures = [(Vector{Float64}, Int, Float64), (Vector{Float32}, Int, Float32)] boys!

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
