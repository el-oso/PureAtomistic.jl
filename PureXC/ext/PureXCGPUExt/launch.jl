"""
The functions that touch a device: they launch kernels, allocate or copy device arrays, or ask a backend what it can do.

The module declares `:typestable` alone: that scan reads the body of each function here, not what it calls in
KernelAbstractions or in the package of the backend. The generated body of a kernel cannot be judged at all, since it calls
functions that exist only for the device compiler; so the kernel here only forms the arguments of its item, and the work per
item, `_evaluate_item!`, stands in the extension, which is proven with host arrays.
"""
module Launch

using KernelAbstractions: Backend, CPU, @index, @kernel, allocate, supports_float64, synchronize
using PureXC: PureXC, AbstractFunctional, MathMix, _check_axes, _check_no_overlap, _check_out, _check_views_in_bounds, _fields, _loop_functional, _math_semilocal, _point_type, _points, pbe_x
using StrictMode: @strict_function, @strict_policy
using ..PureXCGPUExt: _check_precision, _evaluate_item!, _host_points

has_float64(backend::Backend) = supports_float64(backend)::Bool

@kernel function evaluate_kernel!(out, marks, r, f, fe, k, x)
    j = @index(Global, Linear)
    _evaluate_item!(out, marks, r, f, fe, k, x, j)
end

"""
    xc_evaluate!(backend, out, f, Val(k), ρ[, σ[, τ]])

`xc_evaluate!` on the device of the KernelAbstractions `backend`, in whose memory all arrays lie. Outputs and errors are
those of the CPU up to rounding: the points that the device marks are evaluated again on the host, which throws at the
first invalid one. Returns `out` when the device has finished.
"""
function PureXC.xc_evaluate!(backend::Backend, out::NamedTuple, f::AbstractFunctional, k::Val, x::Vararg{AbstractArray, N}) where {N}
    Base.require_one_based_indexing(x...)
    _check_axes(x...)
    R = _point_type(f, k, x...)
    _check_out(out, R, first(x))
    _check_views_in_bounds(out, x...)
    _check_no_overlap(_fields(out), x)
    T, fe = _loop_functional(f, k, x...)
    _check_precision(has_float64(backend), T, f, k)
    n = length(_points(first(x)))
    iszero(n) && return out
    marks = allocate(backend, UInt8, n)
    evaluate_kernel!(backend)(out, marks, Val(T), f, fe, k, x; ndrange = n)
    synchronize(backend)
    idx = findall(!iszero, Array(marks))
    isempty(idx) || evaluate_on_host(out, f, k, idx, x)
    return out
end

PureXC.xc_evaluate!(backend::Backend, out::NamedTuple, f::MathMix, k::Val, x::Vararg{AbstractArray, N}) where {N} =
    PureXC.xc_evaluate!(backend, out, _math_semilocal(f), k, x...)

# The points `idx` of `out` evaluated by the CPU.
function evaluate_on_host(out::NamedTuple, f, k::Val, idx::Vector{Int}, x::Tuple)
    host = map(a -> _host_points(a, idx), out)
    PureXC.xc_evaluate!(host, f, k, map(a -> _host_points(a, idx), x)...)
    foreach((a, h) -> (a[:, idx] = h; nothing), values(out), values(host))
    return nothing
end

const _OUT = NamedTuple{(:e, :vrho, :vsigma), NTuple{3, Matrix{Float64}}}
@strict_function guarantees = (:typestable,) signatures = [(CPU,)] has_float64
@strict_function guarantees = (:typestable,) signatures = [(_OUT, typeof(pbe_x(Float64)), Val{1}, Vector{Int}, NTuple{2, Vector{Float64}})] evaluate_on_host

# Last statement: the policy checks the methods defined above it.
@strict_policy (:typestable,)

end
