module QuantumEngineGPUExt

using KernelAbstractions: KernelAbstractions, Backend, CPU
using QuantumEngine.Basis: BasisSet
using QuantumEngine.DFT: DFT, MolecularGrid
using QuantumEngine.Errors: @msg, NotImplemented
using StrictMode: @strict_function, @strict_policy

include("arrays.jl")
include("xc.jl")

# A policy checks concrete signatures at load; these are the instantiations of the generic functions it checks.
@strict_function guarantees = (:typestable, :noboxing) signatures = [(CPU, Type{Float64}), (CPU, Type{Float32})] _check_precision

# Last statement: the policy checks the methods defined above it.
@strict_policy (:typestable, :noboxing)

end
