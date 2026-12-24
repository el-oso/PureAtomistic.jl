module PureXCGPUExt

using PureXC: XC, _evaluation_type, _inputs, _inputs_ok, _outputs_in, _store_all!, _throw_input, _xc_derivatives_unchecked, pbe_c, pbe_x, tpss_x
using StrictMode: @strict_function, @strict_policy

# Whether the outputs of `f` in the type `R` at the order of `k` need Float64 arithmetic: `f` itself, or a term of a
# sum, is evaluated in it (`PureXC._evaluation_type`).
_needs_float64(::Type{Float64}, f, k::Val) = true
_needs_float64(::Type{R}, f, k::Val) where {R} = _evaluation_type(f, R, k) === Float64
_needs_float64(::Type{Float64}, f::XC, k::Val) = true
_needs_float64(::Type{R}, f::XC, k::Val) where {R} =
    _evaluation_type(f, R, k) === Float64 || _any_float64(R, map(last, f.terms), k)
_any_float64(::Type, ::Tuple{}, ::Val) = false
_any_float64(::Type{R}, fs::Tuple, k::Val) where {R} = _needs_float64(R, first(fs), k) || _any_float64(R, Base.tail(fs), k)

_check_precision(has_float64::Bool, ::Type{R}, f, k::Val{K}) where {R, K} =
    has_float64 || !_needs_float64(R, f, k) || _throw_input(lazy"xc: this device has no Float64, in which the functional is evaluated at order $K")

# The work of one item: the outputs at point j, and in `marks` whether the host has to evaluate the point again, because
# its input is not valid there. `f` tests the inputs and `fe`, the functional in its evaluation type, is evaluated.
@inline function _evaluate_item!(out::NamedTuple, marks::AbstractVector{UInt8}, ::Val{R}, f, fe, k::Val, x::Tuple, j) where {R}
    p = _inputs(x..., j)
    marks[j] = !_inputs_ok(f, k, p...)
    _store_all!(out, _outputs_in(R, _xc_derivatives_unchecked(fe, k, p...)), j)
    return nothing
end

# The points of an input or output at the indices `idx`, as an array of the host.
_host_points(a::AbstractVector, idx::Vector{Int}) = Array(a[idx])
_host_points(a::AbstractMatrix, idx::Vector{Int}) = Array(a[:, idx])

include("launch.jl")

const _GGA_OUT{T} = NamedTuple{(:e, :vrho, :vsigma), NTuple{3, Matrix{T}}}
const _MGGA_OUT{T} = NamedTuple{(:e, :vrho, :vsigma, :vtau), NTuple{4, Matrix{T}}}
const _ITEM_SIGNATURES = Any[]
for T in (Float64, Float32), A in (Vector{T}, Matrix{T})
    for F in (typeof(pbe_x(T)), typeof(pbe_c(T)))
        push!(_ITEM_SIGNATURES, (_GGA_OUT{T}, Vector{UInt8}, Val{T}, F, F, Val{1}, Tuple{A, A}, Int))
    end
    # tpss_x is evaluated in Float64 at order 1 also for Float32.
    push!(_ITEM_SIGNATURES, (_MGGA_OUT{T}, Vector{UInt8}, Val{T}, typeof(tpss_x(T)), typeof(tpss_x(Float64)), Val{1}, Tuple{A, A, A}, Int))
end

# A policy checks concrete signatures at load; these are the instantiations of the generic functions it checks.
@strict_function guarantees = (:typestable, :noboxing, :noalloc) signatures = _ITEM_SIGNATURES _evaluate_item!
@strict_function guarantees = (:typestable, :noboxing) signatures = [
    (Type{Float32}, typeof(pbe_c(Float32)), Val{1}), (Type{Float32}, typeof(pbe_c(Float32)), Val{2}), (Type{Float64}, typeof(pbe_c(Float64)), Val{2}),
] _needs_float64
@strict_function guarantees = (:typestable, :noboxing) signatures = [
    (Bool, Type{Float32}, typeof(pbe_c(Float32)), Val{2}), (Bool, Type{Float64}, typeof(pbe_c(Float64)), Val{2}),
] _check_precision
@strict_function guarantees = (:typestable, :noboxing) signatures = [
    (Vector{Float64}, Vector{Int}), (Matrix{Float64}, Vector{Int}), (Vector{Float32}, Vector{Int}), (Matrix{Float32}, Vector{Int}),
] _host_points

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
