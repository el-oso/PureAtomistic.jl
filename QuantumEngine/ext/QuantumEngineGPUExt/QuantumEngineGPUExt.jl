module QuantumEngineGPUExt

using KernelAbstractions: Backend, CPU
using QuantumEngine.Analysis: Analysis, BLOCK_POINTS, CubeGrid, DensityFields, _DensityJob, _evaluate_block!, _fill_block!, _npoints
using QuantumEngine.Basis: BasisSet, cartesian_component, ncart
using QuantumEngine.DFT: AO_LMAX, DFT, MolecularGrid, _component_norm, _shell_list!
using QuantumEngine.Errors: @msg
using QuantumEngine.Integrals: Integrals, DeviceTask, MDEngine, RIContext, boys!
using StrictMode: @strict_function, @strict_policy

include("aos.jl")
include("ri.jl")
include("xc.jl")
include("density.jl")
include("launch.jl")
include("arrays.jl")

# The arguments of the work per item over the arrays of a `DeviceBasis` on the host.
const _ShellPoint{T} = Tuple{
    Array{T, 3}, Int32, Int, T, T, T, Int32, Int, Int32, Vector{T}, Vector{T}, Vector{T}, Vector{T}, Matrix{Int32}, Vector{T}, Int32, Int,
}
const _GatherArgs{T} = Tuple{Matrix{T}, Int, Int, Matrix{T}, Vector{Int32}, Int, Int}
const _DensityArgs{T} = Tuple{Array{T, 3}, Int, Int, Array{T, 3}, Array{T, 3}, Int, Bool}
const _DensitySumArgs{T} = Tuple{Matrix{T}, Int, Int, Int, Array{T, 3}, Int, Int}
const _BArgs{T} = Tuple{Array{T, 3}, Int, Int, Array{T, 3}, Matrix{T}, Int, Int, Bool}
const _TileArgs{T} = Tuple{Array{T, 3}, Int, Int, Matrix{T}, Matrix{T}, Int, Int, Int}
const _SliceArgs{T} = Tuple{Matrix{T}, Int, Int, Array{T, 3}, Int}
const _ScatterArgs{T} = Tuple{Matrix{T}, Int, Int, Matrix{T}, Vector{Int32}, Int}
const _ZeroRowsArgs{T} = Tuple{Array{T, 3}, Int, Int}
const _FieldsArgs{T} = Tuple{Matrix{T}, Int, Int, Array{T, 3}, Array{T, 3}, Int, Int, Int, Bool}

# A policy checks concrete signatures at load; these are the instantiations of the generic functions it checks.
@strict_function guarantees = (:typestable, :noboxing) signatures = [(CPU, Bool, Type{Float64}), (CPU, Bool, Type{Float32})] _check_precision
@strict_function guarantees = (:typestable, :noboxing) signatures = [(CPU,)] _has_float64
@strict_function guarantees = (:typestable, :noboxing) signatures = [(CPU, Type{Float64}), (CPU, Type{Float32})] Integrals.check_device
@strict_function guarantees = (:typestable, :noboxing) signatures = [(BasisSet{Float64},), (BasisSet{Float32},)] _host_basis
@strict_function guarantees = (:typestable, :noboxing) signatures = [
    (MolecularGrid{Float64}, BasisSet{Float64}, Int), (MolecularGrid{Float32}, BasisSet{Float32}, Int),
] _host_blocks
@strict_function guarantees = (:typestable, :noboxing, :noalloc) signatures = [
    Tuple(_ShellPoint{Float64}.parameters), Tuple(_ShellPoint{Float32}.parameters),
] _shell_point!
@strict_function guarantees = (:typestable, :noboxing) signatures = [
    (CPU, MolecularGrid{Float64}, BasisSet{Float64}, Vector{Matrix{Float64}}), (CPU, MolecularGrid{Float32}, BasisSet{Float32}, Vector{Matrix{Float32}}),
] DFT.xc_device
@strict_function guarantees = (:typestable, :noboxing, :noalloc) signatures = [Tuple(_GatherArgs{Float64}.parameters), Tuple(_GatherArgs{Float32}.parameters)] _gather_item!
@strict_function guarantees = (:typestable, :noboxing, :noalloc) signatures = [Tuple(_DensityArgs{Float64}.parameters), Tuple(_DensityArgs{Float32}.parameters)] _density_item!
@strict_function guarantees = (:typestable, :noboxing, :noalloc) signatures = [Tuple(_DensitySumArgs{Float64}.parameters), Tuple(_DensitySumArgs{Float32}.parameters)] _density_sum_item!
@strict_function guarantees = (:typestable, :noboxing, :noalloc) signatures = [Tuple(_BArgs{Float64}.parameters), Tuple(_BArgs{Float32}.parameters)] _b_item!
@strict_function guarantees = (:typestable, :noboxing, :noalloc) signatures = [Tuple(_TileArgs{Float64}.parameters), Tuple(_TileArgs{Float32}.parameters)] _tile_item!
@strict_function guarantees = (:typestable, :noboxing, :noalloc) signatures = [Tuple(_SliceArgs{Float64}.parameters), Tuple(_SliceArgs{Float32}.parameters)] _slice_item!
@strict_function guarantees = (:typestable, :noboxing, :noalloc) signatures = [Tuple(_ScatterArgs{Float64}.parameters), Tuple(_ScatterArgs{Float32}.parameters)] _scatter_item!
@strict_function guarantees = (:typestable, :noboxing, :noalloc) signatures = [Tuple(_ZeroRowsArgs{Float64}.parameters), Tuple(_ZeroRowsArgs{Float32}.parameters)] _zero_rows!
@strict_function guarantees = (:typestable, :noboxing, :noalloc) signatures = [Tuple(_FieldsArgs{Float64}.parameters), Tuple(_FieldsArgs{Float32}.parameters)] _fields_item!
@strict_function guarantees = (:typestable, :noboxing, :noalloc) signatures = [
    (DensityFields{Float64, 1}, Int, Matrix{Float64}, UnitRange{Int}, Vector{Int}, Int, Int, Bool),
    (DensityFields{Float32, 1}, Int, Matrix{Float32}, UnitRange{Int}, Vector{Int}, Int, Int, Bool),
] _store_points!
@strict_function guarantees = (:typestable, :noboxing) signatures = [(CPU, _GridJob{Float64}, Int), (CPU, _GridJob{Float32}, Int)] Analysis.density_on_device
@strict_function guarantees = (:typestable, :noboxing) signatures = [(_GridJob{Float64}, UnitRange{Int}), (_GridJob{Float32}, UnitRange{Int})] _pass_grid
@strict_function guarantees = (:typestable, :noboxing) signatures = [
    (_GridJob{Float64}, UnitRange{Int}, MolecularGrid{Float64}, Vector{Int}, Matrix{Float64}),
    (_GridJob{Float32}, UnitRange{Int}, MolecularGrid{Float32}, Vector{Int}, Matrix{Float32}),
] _store_pass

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
