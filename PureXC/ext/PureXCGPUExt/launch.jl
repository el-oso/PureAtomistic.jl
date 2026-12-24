"""
The functions that touch a device: they launch kernels, allocate or copy device arrays, or ask a backend what it can do.

The module declares `:typestable` alone: that scan reads the body of each function here, not what it calls in
KernelAbstractions or in the package of the backend. The generated body of a kernel cannot be judged at all, since it calls
functions that exist only for the device compiler; so a kernel here only forms the arguments of its item, and the work per
item, `_evaluate_item!` and `_potential_item!`, stands in the extension, which is proven with host arrays.
"""
module Launch

using KernelAbstractions: Backend, CPU, Kernel, @index, @kernel, allocate, supports_float64, synchronize
using PureXC: PureXC, AbstractFunctional, MathMix, MathPotential, _all_inputs_ok, _check_axes, _check_field, _check_no_overlap, _check_out,
    _check_views_in_bounds, _fields, _inputs, _loop_functional, _math_semilocal, _number_type, _point_type, _points, _potential_type, _throw_input, _throw_invalid,
    math_functional, pbe_x, xc_evaluate!, xc_potential
using StrictMode: @strict_function, @strict_policy
using ..PureXCGPUExt: _Float64Inside, _check_potential_arrays, _check_precision, _evaluable, _evaluate_item!, _potential_item!

# A backend with the status word of its calls, zero between two calls, and the host's copy of it.
struct XCDevice{B <: Backend, S <: AbstractVector{UInt32}}
    backend::B
    status::S
    host::Vector{UInt32}
end

function PureXC.xc_device(backend::Backend)
    status = allocate(backend, UInt32, 1)
    fill!(status, zero(UInt32))
    synchronize(backend)
    return XCDevice(backend, status, zeros(UInt32, 1))
end

has_float64(backend::Backend) = supports_float64(backend)::Bool

# Waits for the device and returns whether an item has set the status word, which is then zero again.
function read_status!(dev::XCDevice)
    synchronize(dev.backend)
    copyto!(dev.host, dev.status)
    synchronize(dev.backend)
    marked = !iszero(first(dev.host))
    marked && fill!(dev.status, zero(UInt32))
    return marked
end

# The options with which the compiler of a backend rounds every operation as the CPU does. CUDA fuses a product and a sum into one
# operation unless told not to. A difference of two equal terms, which is zero on the CPU, is then a rounding error, and a large
# second derivative of the factor beside it brings that error into the output. The backend is known by its name, because PureXC does
# not depend on CUDA.
@inline exact_options(::Val) = (;)
@inline exact_options(::Val{:CUDABackend}) = (; fma_contraction = false)
@inline with_exact_options(kernel::Kernel{B, WS, ND, F}) where {B, WS, ND, F} =
    Kernel{B, WS, ND, F}(kernel.backend, kernel.f, (; kernel.options..., exact_options(Val(nameof(B)))...))

@kernel function evaluate_kernel!(out, status, r, f, fe, k, x)
    j = @index(Global, Linear)
    _evaluate_item!(out, status, r, f, fe, k, x, j)
end

@kernel function potential_kernel!(v, status, e, f, x)
    j = @index(Global, Linear)
    _potential_item!(v, status, e, f, x, j)
end

"""
    xc_evaluate!(device, out, f, Val(k), ρ[, σ[, τ]])
    xc_evaluate!(device, out, f, Val(k), ρ, σ, lapl, τ)

`xc_evaluate!` on a device ([`xc_device`](@ref PureXC.xc_device)), in whose memory all arrays lie. Outputs and errors are
those of the CPU, to the last bit except where a formula calls a function that the device
brings itself, such as `exp`. The device reports in one number whether it met a point that is not valid or at which the
functional could throw; the host then copies the inputs, throws the error of the CPU at the first invalid point, and evaluates
the others itself. Returns `out` when the device has finished.
"""
function PureXC.xc_evaluate!(dev::XCDevice, out::NamedTuple, f::AbstractFunctional, k::Val, x::Vararg{AbstractArray, N}) where {N}
    Base.require_one_based_indexing(x...)
    _check_axes(x...)
    R = _point_type(f, k, x...)
    _check_out(out, R, first(x))
    _check_views_in_bounds(out, x...)
    _check_no_overlap(_fields(out), x)
    T, fe = _loop_functional(f, k, x...)
    _check_precision(has_float64(dev.backend), T, f, k)
    n = length(_points(first(x)))
    iszero(n) && return out
    with_exact_options(evaluate_kernel!(dev.backend))(out, dev.status, Val(T), f, fe, k, x; ndrange = n)
    read_status!(dev) && evaluate_on_host(out, f, fe, k, map(Array, x))
    return out
end

PureXC.xc_evaluate!(dev::XCDevice, out::NamedTuple, f::MathMix, k::Val, x::Vararg{AbstractArray, N}) where {N} =
    xc_evaluate!(dev, out, _math_semilocal(f), k, x...)

# The points at which `fe` could throw, evaluated by the CPU from the inputs `x` in host memory and written to `out`; the error
# of the CPU where a point is not valid.
function evaluate_on_host(out::NamedTuple, f, fe, k::Val, x::Tuple)
    _all_inputs_ok(f, k, x...) || _throw_invalid(f, k, x...)
    idx = findall(j -> !_evaluable(fe, _inputs(x..., j)...), _points(first(x)))
    host = map(a -> Matrix{eltype(a)}(undef, size(a, 1), length(idx)), out)
    xc_evaluate!(host, f, k, map(a -> columns(a, idx), x)...)
    foreach((a, h) -> (a[:, idx] = h; nothing), values(out), values(host))
    return nothing
end
columns(a::Vector, idx::Vector{Int}) = a[idx]
columns(a::Matrix, idx::Vector{Int}) = a[:, idx]

function PureXC.xc_potential!(dev::XCDevice, v::AbstractMatrix, f::MathPotential, x::Vararg{AbstractArray, N}) where {N}
    _check_potential_arrays(f, N)
    Base.require_one_based_indexing(v, x...)
    _check_axes(x...)
    ρ = first(x)
    R = promote_type(_number_type(f), map(eltype, x)...)
    _check_field(:v, v, ρ isa AbstractVector ? R : NTuple{2, R}, ρ, _points(ρ))
    _check_views_in_bounds(v, x...)
    _check_no_overlap((v,), x)
    E = R === Float32 ? _potential_type(f) : R
    has_float64(dev.backend) || !(E === Float64 || f isa _Float64Inside) || _throw_input("xc: this device has no Float64, in which the potential is evaluated")
    n = length(_points(ρ))
    iszero(n) && return v
    with_exact_options(potential_kernel!(dev.backend))(v, dev.status, Val(E), f, x; ndrange = n)
    read_status!(dev) || return v
    check_points(f, map(Array, x))
    return throw(ErrorException("xc: the device rejects a point that xc_potential accepts"))
end

# Throws the error of `xc_potential` at the first point it does not accept.
function check_points(f::MathPotential, x::Tuple)
    for j in _points(first(x))
        xc_potential(f, _inputs(x..., j)...)
    end
    return nothing
end

const _OUT = NamedTuple{(:e, :vrho, :vsigma), NTuple{3, Matrix{Float64}}}
const _F = typeof(pbe_x(Float64))
@strict_function guarantees = (:typestable,) signatures = [(CPU,)] has_float64
@strict_function guarantees = (:typestable,) signatures = [(typeof(evaluate_kernel!(CPU())),)] with_exact_options
@strict_function guarantees = (:typestable,) signatures = [(Val{:CPU},), (Val{:CUDABackend},)] exact_options
@strict_function guarantees = (:typestable,) signatures = [(XCDevice{CPU, Vector{UInt32}},)] read_status!
@strict_function guarantees = (:typestable,) signatures = [(_OUT, _F, _F, Val{1}, NTuple{2, Vector{Float64}})] evaluate_on_host
@strict_function guarantees = (:typestable,) signatures = [(typeof(math_functional(Val(:tih_xc), Float64)), Tuple{Vector{Float64}})] check_points

# Last statement: the policy checks the methods defined above it.
@strict_policy (:typestable,)

end
