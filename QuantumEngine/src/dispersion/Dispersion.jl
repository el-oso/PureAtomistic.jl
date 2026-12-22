"""
    QuantumEngine.Dispersion

The D3 dispersion correction with Becke–Johnson damping, D3(BJ), a function of the molecule alone. It holds the parameters of a
functional, `D3BJ`, looked up by `d3_parameters`, and on a `D3Workspace` the energy `dispersion_energy!`, its nuclear gradient
`dispersion_gradient!` and its Hessian `dispersion_hessian!`; `dispersion_energy` makes its own workspace. The reference data in
`d3_table.jl` are those of the Grimme group's Apache-2.0 release (`NOTICE`).

`Input` exports an enumeration value named `D3BJ` too, so other modules write `Dispersion.D3BJ`.
"""
module Dispersion

using StrictMode: @strict_policy
using StaticArrays: SVector
using PureTaylor: Taylor, variable, value
using ..Errors: @msg
using ..System: Molecule
using ..Units: ANGSTROM_TO_BOHR

include("d3_table.jl")
include("parameters.jl")
include("d3.jl")

export D3BJ, d3_parameters, D3Workspace, dispersion_energy!, dispersion_energy, dispersion_gradient!, dispersion_hessian!
public check_elements

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
