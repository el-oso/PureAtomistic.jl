"""
The functions that touch a device: they launch kernels, multiply, fill or copy device arrays, or ask a backend what it
can do. Only a task calls them, never a function of another module: the caller would take over what StrictMode finds below them.

The module declares `:typestable` alone. That scan reads the body of each function here, not what it calls in
KernelAbstractions or in the package of the backend. So this module is not proven free of boxing, in anything it calls,
Base included: it holds no lookup by name, no strings and no error messages, and its helpers are named functions. The
generated body of a kernel cannot be judged at all, since it calls functions that exist only for the device compiler; so a
kernel here only forms the arguments of its item from the indices, and the work per item stands in functions of the
extension, which are proven with host arrays.
"""
module Launch

using KernelAbstractions: Backend, CPU, @Const, @index, @kernel, allocate, get_backend, supports_float64, synchronize
using LinearAlgebra: mul!
using QuantumEngine.Analysis: _DensityJob, _nblocks
using QuantumEngine.Basis: BasisSet
using QuantumEngine.DFT: DFT, MolecularGrid, device_density, device_potential
using QuantumEngine.Integrals: Integrals, DeviceTask, MDEngine, RIContext, _RI_COULOMB, _coulomb_fit!, _ri_device_host, _ri_orbitals, _unpack_column!, boys!
using StrictMode: @strict_function, @strict_policy
import ..QuantumEngineGPUExt: DeviceBasis, DeviceBlocks
using ..QuantumEngineGPUExt: BlockArrays, DENSITY_SLICE, DeviceXC, SLICES, TILE, _b_item!, _buffer_lengths, _density_item!, _density_sum_item!, _gather_item!, _orbital_length, _rows, _scatter_item!, _slice_item!, _tile_item!, _zero_rows!
using ..QuantumEngineGPUExt: _GridJob, _density_layout, _density_lengths, _fields_item!, _pass_grid, _store_pass
using ..QuantumEngineGPUExt: _HostBasis, _HostBlocks, _host_basis, _host_blocks, _reorder_item!, _shell_point!

has_float64(backend::Backend) = supports_float64(backend)::Bool

# A copy of `A` in the memory of `backend`. A backend may return from `copyto!` before it has read the host array
# (AMDGPU does), so the copy is waited for while `A` is alive.
function upload(backend::Backend, A::Array{T}) where {T}
    D = allocate(backend, T, size(A))
    GC.@preserve A begin
        copyto!(D, A)
        synchronize(backend)
    end
    return D
end

# Uninitialized memory for `n` entries, which `front` shapes into arrays. On the CPU backend it is a `Memory`, so that a
# front is an `Array` there, as it is an array of the device type elsewhere.
buffer(::CPU, ::Type{T}, n::Int) where {T} = Memory{T}(undef, n)
buffer(backend::Backend, ::Type{T}, n::Int) where {T} = allocate(backend, T, n)

# The first `prod(dims)` entries of the buffer `A` as a contiguous array of size `dims`, for a kernel or `mul!`. Fronts
# of one buffer share its memory.
front(A::Memory, dims::Dims) = Base.wrap(Array, memoryref(A), dims)
front(A::AbstractVector, dims::Dims) = reshape(view(A, 1:prod(dims)), dims)

# Launches `kernel` with `args` over `ndrange` and does not wait for it; an empty range launches nothing. The number of
# arguments is a type parameter, since Julia does not specialize on a plain `args...` that is only passed on.
function launch(kernel::K, backend::Backend, ndrange::Dims, args::Vararg{Any, N}) where {K, N}
    prod(ndrange) > 0 && kernel(backend)(args...; ndrange)
    return nothing
end

include("launch_aos.jl")
include("launch_xc.jl")
include("launch_density.jl")
include("launch_ri.jl")

@strict_function guarantees = (:typestable,) signatures = [(CPU,)] has_float64
@strict_function guarantees = (:typestable,) signatures = [(CPU, Matrix{Float64}), (CPU, Matrix{Float32}), (CPU, Vector{Int32})] upload
@strict_function guarantees = (:typestable,) signatures = [
    (CPU, _HostBasis{Float64}), (CPU, _HostBasis{Float32}), (CPU, _HostBlocks),
] upload
@strict_function guarantees = (:typestable,) signatures = [
    (_HostBasis{Float64}, Memory{Float64}, _HostBlocks, Int, Matrix{Float64}, Int), (_HostBasis{Float32}, Memory{Float32}, _HostBlocks, Int, Matrix{Float32}, Int),
] device_aos
@strict_function guarantees = (:typestable,) signatures = [(CPU, Type{Float64}, Int), (CPU, Type{Float32}, Int)] buffer
@strict_function guarantees = (:typestable,) signatures = [(Memory{Float64}, Dims{2}), (Memory{Float32}, Dims{3})] front

# A `DeviceXC` on the host, the front of one of its buffers, and the declarations of the exchange-correlation term.
const _HostXC{T} = DeviceXC{T, CPU, _HostBasis{T}, _HostBlocks, Matrix{T}, Memory{T}, BlockArrays{Array{T, 3}, Matrix{T}}}
const _FRONT64, _FRONT32 = typeof(front(Memory{Float64}(undef, 0), (0, 0))), typeof(front(Memory{Float32}(undef, 0), (0, 0)))
@strict_function guarantees = (:typestable,) signatures = [
    (CPU, _HostBasis{Float64}, _HostBlocks, Matrix{Float64}, Int, Bool, Int), (CPU, _HostBasis{Float32}, _HostBlocks, Matrix{Float32}, Int, Bool, Int),
] device_xc
@strict_function guarantees = (:typestable,) signatures = [(_HostXC{Float64}, Int), (_HostXC{Float32}, Int)] block_orbitals
@strict_function guarantees = (:typestable,) signatures = [
    (Memory{Float64}, Memory{Float64}, Memory{Float64}, Memory{Float64}, Memory{Float64}, Int, Int, Int),
    (Memory{Float32}, Memory{Float32}, Memory{Float32}, Memory{Float32}, Memory{Float32}, Int, Int, Int),
] block_arrays
@strict_function guarantees = (:typestable,) signatures = [
    (CPU, _HostBasis{Float64}, _HostBlocks, Matrix{Float64}, Int, Vector{Matrix{Float64}}, Bool, Int),
    (CPU, _HostBasis{Float32}, _HostBlocks, Matrix{Float32}, Int, Vector{Matrix{Float32}}, Bool, Int),
] start_xc
@strict_function guarantees = (:typestable,) signatures = [
    (CPU, _FRONT64, Memory{Float64}, _FRONT64, _FRONT64), (CPU, _FRONT32, Memory{Float32}, _FRONT32, _FRONT32),
] tile_product
@strict_function guarantees = (:typestable,) signatures = [
    (CPU, _FRONT64, Memory{Float64}, Int, Int, Int, Int, Bool, Array{Float64, 3}, Array{Float64, 3}),
    (CPU, _FRONT32, Memory{Float32}, Int, Int, Int, Int, Bool, Array{Float32, 3}, Array{Float32, 3}),
] point_density
@strict_function guarantees = (:typestable,) signatures = [(Int,)] spin_rows
@strict_function guarantees = (:typestable,) signatures = [(Int,)] spin_offset
@strict_function guarantees = (:typestable,) signatures = [(_HostXC{Float64}, Matrix{Float64}, Int, Bool), (_HostXC{Float32}, Matrix{Float32}, Int, Bool)] DFT.device_density
@strict_function guarantees = (:typestable,) signatures = [(_HostXC{Float64}, Matrix{Float64}, Int, Bool), (_HostXC{Float32}, Matrix{Float32}, Int, Bool)] DFT.device_potential
@strict_function guarantees = (:typestable,) signatures = [
    (_HostXC{Float64}, Vector{Matrix{Float64}}, Int), (_HostXC{Float32}, Vector{Matrix{Float32}}, Int),
] Integrals.device_work
@strict_function guarantees = (:typestable,) signatures = [
    (CPU, _HostBasis{Float64}, _GridJob{Float64}, Int, Int, Int), (CPU, _HostBasis{Float32}, _GridJob{Float32}, Int, Int, Int),
] density_passes
@strict_function guarantees = (:typestable,) signatures = [
    (CPU, _HostBasis{Float64}, _GridJob{Float64}, Int, Int), (CPU, _HostBasis{Float32}, _GridJob{Float32}, Int, Int),
] density_arrays
@strict_function guarantees = (:typestable,) signatures = [
    (CPU, Memory{Float64}, Matrix{Float64}), (CPU, Memory{Float32}, Matrix{Float32}), (CPU, Memory{Int32}, Vector{Int32}),
] refill
@strict_function guarantees = (:typestable,) signatures = [
    (CPU, _FRONT64, _GridJob{Float64}, _HostBasis{Float64}, _HostBlocks, Matrix{Float64}, Tuple{Matrix{Float64}}, Memory{Float64}, Memory{Float64}, Memory{Float64}),
    (CPU, _FRONT32, _GridJob{Float32}, _HostBasis{Float32}, _HostBlocks, Matrix{Float32}, Tuple{Matrix{Float32}}, Memory{Float32}, Memory{Float32}, Memory{Float32}),
] density_pass

# Last statement: the policy checks the methods defined above it.
@strict_policy (:typestable,)

end
