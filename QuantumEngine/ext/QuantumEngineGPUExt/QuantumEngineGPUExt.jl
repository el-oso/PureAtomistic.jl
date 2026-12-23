module QuantumEngineGPUExt

using KernelAbstractions: Backend, CPU
using QuantumEngine.Basis: BasisSet
using QuantumEngine.DFT: DFT, MolecularGrid
using QuantumEngine.Errors: @msg, NotImplemented
using StrictMode: @strict_function, @strict_policy

include("launch.jl")
include("arrays.jl")
include("xc.jl")

# A policy checks concrete signatures at load; these are the instantiations of the generic functions it checks.
@strict_function guarantees = (:typestable, :noboxing) signatures = [(CPU, Bool, Type{Float64}), (CPU, Bool, Type{Float32})] _check_precision
@strict_function guarantees = (:typestable, :noboxing) signatures = [(CPU,)] _has_float64

# Last statement: the policy checks the methods defined above it.
@strict_policy (:typestable, :noboxing)

end
