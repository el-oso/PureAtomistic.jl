module QuantumEngineGPUExt

using KernelAbstractions: Backend, CPU
using QuantumEngine.Basis: BasisSet, cartesian_component, ncart
using QuantumEngine.DFT: AO_LMAX, DFT, MolecularGrid, _component_norm
using QuantumEngine.Errors: @msg, NotImplemented
using QuantumEngine.Integrals: Integrals, DeviceTask, MDEngine, RIContext, boys!
using StrictMode: @strict_function, @strict_policy

include("aos.jl")
include("ri.jl")
include("launch.jl")
include("arrays.jl")
include("xc.jl")

# The arguments of the work per item over the arrays of a `DeviceBasis` on the host.
const _ShellPoint{T} = Tuple{
    Array{T, 3}, Int32, Int, T, T, T, Int32, Int, Int32, Vector{T}, Vector{T}, Vector{T}, Vector{T}, Matrix{Int32}, Vector{T}, Int32, Int,
}

# A policy checks concrete signatures at load; these are the instantiations of the generic functions it checks.
@strict_function guarantees = (:typestable, :noboxing) signatures = [(CPU, Bool, Type{Float64}), (CPU, Bool, Type{Float32})] _check_precision
@strict_function guarantees = (:typestable, :noboxing) signatures = [(CPU,)] _has_float64
@strict_function guarantees = (:typestable, :noboxing) signatures = [(BasisSet{Float64},), (BasisSet{Float32},)] _host_basis
@strict_function guarantees = (:typestable, :noboxing) signatures = [
    (MolecularGrid{Float64}, BasisSet{Float64}, Int), (MolecularGrid{Float32}, BasisSet{Float32}, Int),
] _host_blocks
@strict_function guarantees = (:typestable, :noboxing, :noalloc) signatures = [
    Tuple(_ShellPoint{Float64}.parameters), Tuple(_ShellPoint{Float32}.parameters),
] _shell_point!

@strict_function guarantees = (:typestable, :noboxing) signatures = [
    (CPU, RIContext{Float64, MDEngine{Float64, typeof(boys!)}}), (CPU, RIContext{Float32, MDEngine{Float32, typeof(boys!)}}),
] Integrals.ri_device
@strict_function guarantees = (:typestable, :noboxing, :noalloc) signatures = [
    (Array{Float64, 3}, Array{Float64, 3}, Int, Int, Int), (Array{Float32, 3}, Array{Float32, 3}, Int, Int, Int),
] _reorder_item!

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
