module PureXCGPUExt

using PureXC: PureXC, MPW91Exchange, TPSSCorrelation, MathGGA, MathLDA, MathLaplacian, MathPotential, XC, _evaluation_type, _input_in, _inputs,
    _inputs_excess, _inputs_key, _inputs_key_limit, _inputs_ok, _laplacian_ok, _math_potential_at, _nonnegative_ok, _outputs_in, _sigma_ab_bounded, _store!, _store_all!, _throw_input,
    _xc_derivatives_unchecked, math_functional, pbe_c, pbe_x, tpss_x
using StrictMode: @strict_function, @strict_policy

# The functionals whose formula takes a step in Float64 also where it is evaluated in Float32.
const _Float64Inside = Union{
    MPW91Exchange, TPSSCorrelation, MathLDA{:ksdt_xc}, MathGGA{:wpbeh_x},
    MathLaplacian{:prhg07_2d_x}, MathPotential{:prhg07_prp10_2d_x},
}

# Whether the outputs of `f` in the type `R` at the order of `k` need Float64 arithmetic: `f` itself, or a term of a
# sum, is evaluated in it (`PureXC._evaluation_type`) or has such a step.
_needs_float64(::Type{R}, f, k::Val) where {R} = f isa _Float64Inside || _evaluation_type(f, R, k) === Float64
_needs_float64(::Type{R}, f::XC, k::Val) where {R} =
    _evaluation_type(f, R, k) === Float64 || _any_float64(R, map(last, f.terms), k)
_any_float64(::Type, ::Tuple{}, ::Val) = false
_any_float64(::Type{R}, fs::Tuple, k::Val) where {R} = _needs_float64(R, first(fs), k) || _any_float64(R, Base.tail(fs), k)

# The functionals with an integral that has a form for a device in Float64 only: the general rule, which serves Float32, does not
# compile for a device. They are evaluated in Float32 only where their parameters are Float32 numbers.
const _IntegralInFloat64 = Union{MathLDA{:soft_1d_x}, MathLDA{:exponential_1d_x}, MathGGA{:fd_lb94_x}}
_general_integral(::Type{R}, f, k::Val) where {R} = f isa _IntegralInFloat64 && _evaluation_type(f, R, k) === Float32
_general_integral(::Type{R}, f::XC, k::Val) where {R} = _any_general_integral(R, map(last, f.terms), k)
_any_general_integral(::Type, ::Tuple{}, ::Val) = false
_any_general_integral(::Type{R}, fs::Tuple, k::Val) where {R} = _general_integral(R, first(fs), k) || _any_general_integral(R, Base.tail(fs), k)

function _check_precision(has_float64::Bool, ::Type{R}, f, k::Val{K}) where {R, K}
    _general_integral(R, f, k) &&
        _throw_input("xc: the integral of this functional does not compile for a device in Float32; it needs parameters in Float64 and a device with Float64")
    has_float64 || !_needs_float64(R, f, k) || _throw_input(lazy"xc: this device has no Float64, in which the functional is evaluated at order $K")
    return nothing
end

# Whether the comparisons of the CPU's loop, which form no root for most functionals, already show that a point is valid.
# Where they do not, `_inputs_ok` decides: they fail at −0.0 and close below a limit.
@inline function _inputs_sure(f, k::Val, p::Vararg{Any, N}) where {N}
    a, b = _inputs_key(f, k, p...)
    la, lb = _inputs_key_limit(f, k, p...)
    return (_inputs_excess(f, k, p...) <= 0) & (a <= la) & (b <= lb)
end

# The work of one item: the outputs at point j, or a 1 in the status word where the input is not valid: a device cannot throw the
# error of the CPU. The functional is not evaluated at such a point, and the outputs there keep what they held. Several items may
# write the word at once; all write the same number. `f` tests the inputs, and `fe`, the functional in its evaluation type, is
# evaluated; none throws at a valid input.
@inline function _evaluate_item!(out::NamedTuple, status::AbstractVector{UInt32}, ::Val{R}, f, fe, k::Val, x::Tuple, j) where {R}
    p = _inputs(x..., j)
    if _inputs_sure(f, k, p...) || _inputs_ok(f, k, p...)
        _store_all!(out, _outputs_in(R, _xc_derivatives_unchecked(fe, k, p...)), j)
    else
        status[1] = one(UInt32)
    end
    return nothing
end

# The same for a potential without an energy, evaluated in E and stored in R. No potential throws at a valid input.
@inline function _potential_item!(v::AbstractMatrix{R}, status::AbstractVector{UInt32}, ::Val{E}, f::MathPotential, x::Tuple, j) where {R, E}
    p = _inputs(x..., j)
    if _potential_ok(p...)
        q = map(a -> _input_in(E, a), p)
        _store!(v, _input_in(R, _math_potential_at(f, _four(q...)...)), j)
    else
        status[1] = one(UInt32)
    end
    return nothing
end
@inline _four(ρ) = (ρ, nothing, nothing, nothing)
@inline _four(ρ, σ) = (ρ, σ, nothing, nothing)
@inline _four(ρ, σ, l, τ) = (ρ, σ, l, τ)

# Whether `xc_potential` accepts the inputs that the potential takes.
@inline _potential_ok(ρ) = _nonnegative_ok(ρ)
@inline _potential_ok(ρ::Tuple) = _nonnegative_ok(ρ[1]) & _nonnegative_ok(ρ[2])
@inline _potential_ok(ρ, σ) = _potential_ok(ρ) & _nonnegative_ok(σ)
@inline _potential_ok(ρ, σ::Tuple) = _potential_ok(ρ) & _nonnegative_ok(σ[1]) & isfinite(σ[2]) & _nonnegative_ok(σ[3]) && _sigma_ab_bounded(σ)
@inline _potential_ok(ρ, σ, l, τ) = _potential_ok(ρ, σ) & _laplacian_ok(l) & _potential_ok(τ)

include("launch.jl")

const _GGA_OUT{T} = NamedTuple{(:e, :vrho, :vsigma), NTuple{3, Matrix{T}}}
const _MGGA_OUT{T} = NamedTuple{(:e, :vrho, :vsigma, :vtau), NTuple{4, Matrix{T}}}
const _LDA_OUT{T} = NamedTuple{(:e, :vrho), NTuple{2, Matrix{T}}}
const _ITEM_SIGNATURES, _POTENTIAL_SIGNATURES = Any[], Any[]
for T in (Float64, Float32), A in (Vector{T}, Matrix{T})
    for F in (typeof(pbe_x(T)), typeof(pbe_c(T)))
        push!(_ITEM_SIGNATURES, (_GGA_OUT{T}, Vector{UInt32}, Val{T}, F, F, Val{1}, Tuple{A, A}, Int))
    end
    # tpss_x is evaluated in Float64 at order 1 also for Float32, and so is a generated functional.
    push!(_ITEM_SIGNATURES, (_MGGA_OUT{T}, Vector{UInt32}, Val{T}, typeof(tpss_x(T)), typeof(tpss_x(Float64)), Val{1}, Tuple{A, A, A}, Int))
    push!(_ITEM_SIGNATURES, (_LDA_OUT{T}, Vector{UInt32}, Val{T}, typeof(math_functional(Val(:soft_1d_x), T)), typeof(math_functional(Val(:soft_1d_x), Float64)), Val{1}, Tuple{A}, Int))
    for (name, n) in ((:tih_xc, 1), (:lb_x, 2), (:bj06_x, 4), (:prhg07_prp10_2d_x, 4))
        push!(_POTENTIAL_SIGNATURES, (Matrix{T}, Vector{UInt32}, Val{Float64}, typeof(math_functional(Val(name), T)), NTuple{n, A}, Int))
    end
end

# A policy checks concrete signatures at load; these are the instantiations of the generic functions it checks.
@strict_function guarantees = (:typestable, :noboxing, :noalloc) signatures = _ITEM_SIGNATURES _evaluate_item!
@strict_function guarantees = (:typestable, :noboxing, :noalloc) signatures = _POTENTIAL_SIGNATURES _potential_item!
@strict_function guarantees = (:typestable, :noboxing) signatures = [
    (Type{Float32}, typeof(pbe_c(Float32)), Val{1}), (Type{Float32}, typeof(pbe_c(Float32)), Val{2}), (Type{Float64}, typeof(pbe_c(Float64)), Val{2}),
] _needs_float64
@strict_function guarantees = (:typestable, :noboxing) signatures = [
    (Bool, Type{Float32}, typeof(pbe_c(Float32)), Val{2}), (Bool, Type{Float64}, typeof(pbe_c(Float64)), Val{2}),
] _check_precision

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
