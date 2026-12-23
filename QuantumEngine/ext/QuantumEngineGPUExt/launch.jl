"""
The functions that touch a device: they launch kernels, multiply, fill or copy device arrays, or ask a backend what it
can do. Only a task calls them, never a function of another module: the caller would take over what StrictMode finds below them.

The module declares `:typestable` alone. That scan reads the body of each function here, not what it calls in
KernelAbstractions or in the package of the backend. So this module is not proven free of boxing, in anything it calls,
Base included: it holds no lookup by name, no strings, no numerical work and no error messages, and its helpers are
named functions. The generated body of a kernel cannot be judged at all, since it calls functions that exist only for
the device compiler; the work per item stands in functions of the extension, which are proven with host arrays.
"""
module Launch

using KernelAbstractions: Backend, CPU, allocate, supports_float64, synchronize
using StrictMode: @strict_function, @strict_policy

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

@strict_function guarantees = (:typestable,) signatures = [(CPU,)] has_float64
@strict_function guarantees = (:typestable,) signatures = [(CPU, Matrix{Float64}), (CPU, Matrix{Float32}), (CPU, Vector{Int32})] upload
@strict_function guarantees = (:typestable,) signatures = [(CPU, Type{Float64}, Int), (CPU, Type{Float32}, Int)] buffer
@strict_function guarantees = (:typestable,) signatures = [(Memory{Float64}, Dims{2}), (Memory{Float32}, Dims{3})] front

# Last statement: the policy checks the methods defined above it.
@strict_policy (:typestable,)

end
