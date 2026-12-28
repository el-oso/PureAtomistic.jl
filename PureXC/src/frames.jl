# The functionals generated from the math files of `math/` by `gen/convert.jl`: their types, the threshold
# rules, spin handling, seeds and drivers of the frames of `math/FORMAT.md`, and the functions that the
# generated formulas call. `src/generated/` holds the formulas alone, as methods of the functions declared
# here; `gen/DESIGN.md` describes the division.

# --- types --------------------------------------------------------------------------------------------

"""
    AbstractLaplacianMGGA{T}

A functional of the density, σ, the Laplacian ∇²ρ and τ. It is evaluated at (ρ, σ, lapl, τ), restricted as
four numbers, polarized with lapl = (∇²ρα, ∇²ρβ); its output fields are those of a meta-GGA with `lapl`
between `sigma` and `tau` (`vlapl`, `v2rholapl`, `v2lapltau`). It cannot be a term of an `XC`.
"""
abstract type AbstractLaplacianMGGA{T} <: AbstractFunctional{T} end
family(::AbstractLaplacianMGGA) = :mgga

"""
    MathLDA{name, T, P}, MathGGA{name, T, P}, MathMGGA{name, T, P}, MathLaplacian{name, T, P}

The functional of the math file `name` (a `Symbol`) in the number type `T`, as an LDA, a GGA, a meta-GGA or a
functional that also takes the Laplacian: `params` holds the parameters of the file and the values derived
from them, `components` the functionals the formula refers to, both `NamedTuple`s of numbers in `P`: `T`, but
Float64 for a `T` of Float32 unless Float32 is asked for ([`math_functional`](@ref)). The variants of a file
differ in `params` alone and share the compiled code. Built by [`math_functional`](@ref).
"""
struct MathLDA{name, T, P, Q <: NamedTuple, C <: NamedTuple} <: AbstractLDA{T}
    params::Q
    components::C
    thresholds::Thresholds{T}
end
struct MathGGA{name, T, P, Q <: NamedTuple, C <: NamedTuple} <: AbstractGGA{T}
    params::Q
    components::C
    thresholds::Thresholds{T}
end
struct MathMGGA{name, T, P, Q <: NamedTuple, C <: NamedTuple} <: AbstractMGGA{T}
    params::Q
    components::C
    thresholds::Thresholds{T}
    tau_threshold::T
end
struct MathLaplacian{name, T, P, Q <: NamedTuple, C <: NamedTuple} <: AbstractLaplacianMGGA{T}
    params::Q
    components::C
    thresholds::Thresholds{T}
    tau_threshold::T
end

"""
    MathPotential{name, T, P}

A potential without an energy, of the math file `name`: it is evaluated by [`xc_potential`](@ref) only and
is not an `AbstractFunctional`. Built by [`math_functional`](@ref).
"""
struct MathPotential{name, T, P, Q <: NamedTuple, C <: NamedTuple}
    params::Q
    components::C
    thresholds::Thresholds{T}
    tau_threshold::T
end

const _MathFunctional = Union{MathLDA, MathGGA, MathMGGA, MathLaplacian}

# The τ threshold, `nothing` for a functional without τ.
@inline _math_tau_threshold(f::Union{MathLDA, MathGGA}) = nothing
@inline _math_tau_threshold(f::Union{MathMGGA, MathLaplacian, MathPotential}) = f.tau_threshold

# The number type P of the parameters and constants, and with it of the evaluation, of a functional in T: T itself, and
# for Float32 the type Float64, in which every order of a Float32 call is then evaluated. A caller may ask for Float32
# instead; every order is then evaluated in Float32, with tables rounded once from the decimals.
@inline _parameter_type(::Type{T}) where {T} = T
@inline _parameter_type(::Type{Float32}) = Float64
# P of a functional converted to the number type S from one whose own P is given.
@inline _parameter_type(::Type{S}, ::Type) where {S} = _parameter_type(S)
@inline _parameter_type(::Type{Float32}, ::Type{Float32}) = Float32
_float32_max_order(::Type{<:_MathFunctional}) = -1
for F in (:MathLDA, :MathGGA, :MathMGGA, :MathLaplacian)
    @eval _float32_max_order(::Type{<:$F{name, T, Float32}}) where {name, T} = typemax(Int)
end

# --- the functions with a method per math file or variant ----------------------------------------------

# `_math_file(Val(variant))`: the `Val` of the file. `_math_defaults(Val(variant), P)`: the parameters and
# arrays as a `NamedTuple` in P. `_math_external(Val(variant))`: the names a caller may set.
# `_math_construct(Val(file), T, P, q, n)`: the functional of the parameters q, given in P, with the density threshold n.
# `_math_constants(Val(file), R)`: the constants of the formulas in R.
function _math_file end
function _math_defaults end
function _math_external end
function _math_construct end
function _math_constants end

# `_math_channel(f, s)`: the energy per volume of the spin channel s, `energy` (`nothing` where the
# formula has none), and the values of [spin] that `_math_total` uses, as a `NamedTuple`.
# `_math_total(f, p, a, b)`: the energy per volume at the point p that is not a sum over the channels, with
# the results a and b of `_math_channel`. `_math_value(f, args...)`: the result of a short frame at given
# inputs. `_math_potential(f, s)` and `_math_potential(f, p)`: a potential. `_math_shape(f)`: see below.
# `_math_uses_tau(f)`: of a functional of the Laplacian, `Val(true)` where the formula takes τ, itself or
# through a component that receives the τ of the caller, else `Val(false)`.
function _math_channel end
function _math_total end
function _math_value end
function _math_potential end
function _math_shape end
function _math_uses_tau end

# The generated tables are given in Float64 and Float32, each rounded once from the decimals, and in BigFloat; every
# other type converts those.
@inline _math_defaults(v::Val, ::Type{P}) where {P} = _math_in(P, _math_defaults(v, BigFloat))
@inline _math_constants(v::Val, ::Type{R}) where {R} = _math_in(R, _math_constants(v, BigFloat))

# How an energy is composed. `_ChannelSum`: a sum over the two spin channels. `_ReducedTotal`: a function of
# n_α, n_β, σ = |∇n|² and τ_α + τ_β. `_JointTotal`: `_math_total` alone, of all inputs. `_DensityTotal`: `_math_total` alone, of
# n = n_α + n_β. `_ChannelsAndTotal`: both.
struct _ChannelSum end
struct _ReducedTotal end
struct _JointTotal end
struct _DensityTotal end
struct _ChannelsAndTotal end

# --- construction --------------------------------------------------------------------------------------

# x, a tuple of numbers, a `NamedTuple` or a component with its numbers in P. An `Int` is an exponent and
# stays one.
@inline _math_in(::Type{P}, x::Real) where {P} = convert(P, x)
@inline _math_in(::Type{P}, x::Int) where {P} = x
# An array of the file, and one of rows; the rows have their own function, so that inference meets no recursion.
@inline _math_in(::Type{P}, x::NTuple{N, Real}) where {P, N} = _math_row_in(P, x)
@inline _math_in(::Type{P}, x::NTuple{N, Tuple}) where {P, N} = ntuple(i -> _math_row_in(P, x[i]), Val(N))
@inline _math_in(::Type, ::Tuple{}) = ()
@inline _math_row_in(::Type{P}, x::NTuple{N, Real}) where {P, N} = ntuple(i -> convert(P, x[i]), Val(N))
@inline _math_row_in(::Type{P}, x::NTuple{N, Int}) where {P, N} = x
@generated function _math_in(::Type{P}, x::NamedTuple{names}) where {P, names}
    return CodeGen._math_in(names)
end
@inline _math_in(::Type{P}, f::AbstractFunctional) where {P} = _number_type(f) === P ? f : _with_number_type(f, P)

# The components of a formula with the thresholds t. A hand-written one with a density threshold of its own above 1e-15 takes
# that of the formula: both must hold the same density in an empty channel.
@inline _math_under(t::Thresholds, components::NamedTuple) = map(c -> _math_under(t, c), components)
@inline _math_under(t::Thresholds, c) = c
@inline _math_under(t::Thresholds, c::PBECorrelation{P}) where {P} = PBECorrelation{P}(c.β, c.γ, c.B, c.pw, _math_floor(t, c.thresholds))
@inline _math_under(t::Thresholds, c::LYPCorrelation{P}) where {P} = LYPCorrelation{P}(c.a, c.b, c.c, c.d, _math_floor(t, c.thresholds))
@inline _math_floor(t::Thresholds, o::Thresholds{V}) where {V} = Thresholds{V}(t.density, t.sigma, o.zeta, t.sigma_floor)

for F in (:MathLDA, :MathGGA)
    @eval @inline $F{name, T, P}(params::Q, components::C, thresholds) where {name, T, P, Q, C} =
        $F{name, T, P, Q, C}(params, _math_under(thresholds, components), thresholds)
    @eval function _with_number_type(f::$F{name, T, P0}, ::Type{S}) where {name, T, P0, S}
        P = _parameter_type(S, P0)
        return $F{name, S, P}(_math_in(P, f.params), _math_in(P, f.components), _thresholds_in(S, f.thresholds))
    end
end
for F in (:MathMGGA, :MathLaplacian, :MathPotential)
    @eval @inline $F{name, T, P}(params::Q, components::C, thresholds, tau_threshold) where {name, T, P, Q, C} =
        $F{name, T, P, Q, C}(params, _math_under(thresholds, components), thresholds, tau_threshold)
end
for F in (:MathMGGA, :MathLaplacian)
    @eval function _with_number_type(f::$F{name, T, P0}, ::Type{S}) where {name, T, P0, S}
        P = _parameter_type(S, P0)
        return $F{name, S, P}(_math_in(P, f.params), _math_in(P, f.components), _thresholds_in(S, f.thresholds), convert(S, f.tau_threshold))
    end
end

# The thresholds of a generated functional: its n_thr, the σ floor (n_thr^(4/3))², ε_ζ = eps(Float64) and τ_thr = 1e-20, as in
# the hand-written functionals. `_math_density(Val(name))` is n_thr, 1e-15 unless `gen/density_thresholds.txt` has another one.
_math_density(::Val) = 1.0e-15
_math_thresholds(::Type{T}, n::Float64) where {T} = default_thresholds(T, n, n^(4 / 3), 2.220446049250313e-16)
_math_tau_default(::Type{T}) where {T} = convert(T, 1.0e-20)

@noinline _throw_math_name(::Val{name}) where {name} = throw(ArgumentError(lazy"xc: no math file or variant has the name $name"))
_math_file(v::Val) = _throw_math_name(v)
@noinline _throw_math_parameter(names, known) = throw(ArgumentError(lazy"xc: the functional has no settable parameter among $names; it has $known"))
@noinline _throw_math_finite(q) = throw(ArgumentError(lazy"xc: the parameters of a functional must be finite, got $q"))
@noinline _throw_math_types(T, P) = throw(ArgumentError(lazy"xc: the parameters of a functional in $T are held in $T or $(_parameter_type(T)), got $P"))
@noinline _throw_math_taylor(T) = throw(ArgumentError(lazy"xc: a generated functional needs a number type that is not a Taylor, got $T"))

# The parameters `d` with those of `o`, a `NamedTuple` whose names are all among `d`'s, in P.
@inline function _math_merge(::Type{P}, d::NamedTuple, o::NamedTuple) where {P}
    all(k -> haskey(d, k), keys(o)) || _throw_math_parameter(keys(o), keys(d))
    all(isfinite, values(o)) || _throw_math_finite(o)
    return merge(d, _math_in(P, map(float, o)))
end

# The functional `name` in T, its numbers in P, with the parameters `o` in the place of its own; a component may have
# any parameter of its file changed, a caller only the external ones (`math_functional`).
@inline _math_build(v::Val, ::Type{T}, ::Type{P}, o::NamedTuple = (;)) where {T, P} =
    _math_construct(_math_file(v), T, P, _math_merge(P, _math_defaults(v, P), o), _math_density(v))

"""
    math_functional(Val(name), T = Float64; parameters...)
    math_functional(Val(name), T, P; parameters...)

The functional of the math file or variant `name` (a `Symbol`, for example `Val(:rpbe_x)`) in the number type
`T`, generated from `PureXC/math/` by `PureXC/gen/convert.jl`. The keywords are the external parameters of the
file, such as `omega`; any other name throws an `ArgumentError`. A weighted sum of functionals is a
[`MathMix`](@ref) where its terms allow an [`XC`](@ref).

The field `status` of the functional in [`MATH_FUNCTIONALS`](@ref) says what has been checked: `:values_checked` and
`:formula_checked` mean that its values are checked; `:speed_checked` that its speed is checked too; `:values_off`
that its values differ from those of Libxc for a reason not known.

A functional that takes the Laplacian is evaluated at (ρ, σ, lapl, τ). Where its formula has no τ (`inputs` is
`:laplacian` in [`MATH_FUNCTIONALS`](@ref)), the τ given is ignored completely: it is not checked, σ is not bounded
by 8nτ, and every derivative with respect to τ is zero.

`P` is the number type of the parameters and constants: `T`, except Float64 for Float32, where every order of a
Float32 call is evaluated in Float64 and rounded once. `P = Float32` with `T = Float32` evaluates every order in
Float32. That is less accurate, and below a spin density of about 1e-10 the potential can be NaN or Inf (seen in `rpbe_x` and `r2scan_x`),
so the tail of a molecule needs the default. The page "Graphics processors" of the manual has the errors.
"""
@inline math_functional(v::Val, ::Type{T} = Float64; kw...) where {T} = _math_functional(v, T, _parameter_type(T), values(kw))
@inline math_functional(v::Val, ::Type{T}, ::Type{P}; kw...) where {T, P} = _math_functional(v, T, P, values(kw))
@inline function _math_functional(v::Val, ::Type{T}, ::Type{P}, o::NamedTuple) where {T, P}
    T <: Taylor && _throw_math_taylor(T)
    P === T || P === _parameter_type(T) || _throw_math_types(T, P)
    _math_file(v)
    all(k -> k in _math_external(v), keys(o)) || _throw_math_parameter(keys(o), _math_external(v))
    return _math_build(v, T, P, o)
end

# --- exact exchange -----------------------------------------------------------------------------------

"""
    AttenuatedExchange{kind, T}(alpha, beta, omega)

A term of the exact exchange that a caller adds: the operator [alpha + beta·a(omega·r)]/r, with the
short-range function a of `kind`: `:erf`, erfc(ωr); `:erfgau`, erfc(ωr) + (2ωr/√π)·exp(−ω²r²/3); `:yukawa`,
exp(−ωr).
"""
struct AttenuatedExchange{kind, T}
    alpha::T
    beta::T
    omega::T
end

"""
    exact_exchange_terms(f)

The exact exchange that a caller adds to the functional `f`, as a tuple of [`AttenuatedExchange`](@ref) terms whose
operators add up. A functional outside `math/` gives its [`exact_exchange`](@ref) as one term of kind `:erf`.
"""
function exact_exchange_terms(f::AbstractFunctional{T}) where {T}
    x = exact_exchange(f)
    return (AttenuatedExchange{:erf, T}(x.long_range, x.short_range - x.long_range, x.omega),)
end
exact_exchange_terms(f::_MathFunctional) = _math_exchange_terms(f)
# A generated functional without exact exchange has no term.
_math_exchange_terms(::_MathFunctional) = ()

@noinline _throw_exchange_kind() = throw(ArgumentError("xc: exact_exchange: the operator is not of the form [α + β·erfc(ωr)]/r; use exact_exchange_terms"))
@noinline _throw_exchange_fraction() = throw(ArgumentError("xc: exx_fraction: the functional is range-separated; use exact_exchange"))

_operator(::Tuple{}, ::Type{T}) where {T} = ExactExchange{T}(zero(T), zero(T), zero(T))
_operator(t::Tuple{AttenuatedExchange{:erf}}, ::Type{T}) where {T} = ExactExchange{T}(t[1].omega, t[1].alpha + t[1].beta, t[1].alpha)
_operator(::Tuple, ::Type) = _throw_exchange_kind()
_fraction(::Tuple{}, ::Type{T}) where {T} = zero(T)
_fraction(t::Tuple, ::Type{T}) where {T} = (all(x -> iszero(x.beta), t) || _throw_exchange_fraction(); convert(T, sum(x -> x.alpha, t)))

exact_exchange(f::Union{MathLDA{name, T}, MathGGA{name, T}, MathMGGA{name, T}, MathLaplacian{name, T}}) where {name, T} = _operator(exact_exchange_terms(f), T)
exx_fraction(f::Union{MathLDA{name, T}, MathGGA{name, T}, MathMGGA{name, T}, MathLaplacian{name, T}}) where {name, T} = _fraction(exact_exchange_terms(f), T)

"""
    MathMix(semilocal, terms, nlc)

A functional of the frame `mix`: the weighted sum `semilocal` of its components, the exact exchange `terms`
([`exact_exchange_terms`](@ref)) and the nonlocal correlation `nlc` (or `nothing`) that a caller adds. Both are
those of the mix alone: the exact exchange and the nonlocal term of a component are not inherited, whatever its
type. The evaluation functions act on `semilocal`, so no output includes them. It cannot be a term of an `XC`.
"""
struct MathMix{T, F <: AbstractFunctional{T}, X <: Tuple, N} <: AbstractFunctional{T}
    semilocal::F
    terms::X
    nlc::N
    MathMix(semilocal::AbstractFunctional{T}, terms::Tuple, nlc) where {T} =
        new{T, typeof(semilocal), typeof(terms), typeof(nlc)}(semilocal, terms, nlc)
end
family(f::MathMix) = family(f.semilocal)
kind(f::MathMix) = kind(f.semilocal)
exact_exchange_terms(f::MathMix) = f.terms
exact_exchange(f::MathMix{T}) where {T} = _operator(f.terms, T)
exx_fraction(f::MathMix{T}) where {T} = _fraction(f.terms, T)
nonlocal_term(f::MathMix) = f.nlc
_with_number_type(f::MathMix, ::Type{S}) where {S} =
    MathMix(_with_number_type(f.semilocal, S), map(t -> _exchange_in(S, t), f.terms), _nlc_in_number_type(f.nlc, S))
_exchange_in(::Type{S}, t::AttenuatedExchange{kind}) where {S, kind} = AttenuatedExchange{kind, S}(t.alpha, t.beta, t.omega)
_float32_max_order(::Type{<:MathMix{T, F}}) where {T, F} = _float32_max_order(F)
xc_derivatives(f::MathMix, k::Val, x::Vararg{Any, N}) where {N} = xc_derivatives(f.semilocal, k, x...)
xc_outputs(f::MathMix, k::Val, ρ::AbstractArray, x::Vararg{AbstractArray, N}) where {N} = xc_outputs(f.semilocal, k, ρ, x...)
xc_evaluate!(out::NamedTuple, f::MathMix, k::Val, ρ::AbstractArray, x::Vararg{AbstractArray, N}) where {N} =
    xc_evaluate!(out, f.semilocal, k, ρ, x...)

nlc_parameters(f::MathMix{T}) where {T} = _math_nlc(f.nlc, T)
nlc_parameters(f::Union{MathLDA{name, T}, MathGGA{name, T}, MathMGGA{name, T}, MathLaplacian{name, T}}) where {name, T} = _math_nlc(nonlocal_term(f), T)
_math_nlc(::Nothing, ::Type{T}) where {T} = (zero(T), zero(T))
_math_nlc(t::NonlocalCorrelation, ::Type) = nlc_parameters(t)

# The functional that a weighted sum takes as its term.
@inline _math_semilocal(f::AbstractFunctional) = f
@inline _math_semilocal(f::MathMix) = f.semilocal

@noinline _throw_no_rvv10() = throw(ArgumentError("xc: nonlocal_term: PureXC has no rVV10 kernel; the semilocal part of the functional is complete"))

# --- inputs after the threshold rules ------------------------------------------------------------------

# One spin channel: n, σ_σσ, ∇²n_σ and τ_σ after the threshold rules, `nothing` where the functional does not take
# the input, and whether the channel is at or below n_thr, where it contributes nothing.
struct MathChannel{N, S, L, U}
    n::N
    sigma::S
    lapl::L
    tau::U
    cut::Bool
end

# ζ, 1 + ζ and 1 − ζ formed without cancellation (`_zeta_parts`), and the last two with a value below ε_ζ
# (`threshold`) replaced by the constant ε_ζ, for non-integer powers and logarithms.
struct MathZeta{Z, P, M, PF, MF, R}
    zeta::Z
    up::P
    um::M
    upf::PF
    umf::MF
    threshold::R
end
# ζ = 0 exactly.
struct MathUnpolarized{R}
    threshold::R
end

# A point: the channels, the total density, ζ, σ = |∇n|², σ_αβ, ∇²n and τ.
struct MathPoint{A, B, N, Z, S, D, L, U}
    a::A
    b::B
    n::N
    z::Z
    sigma::S
    sigma_ab::D
    lapl::L
    tau::U
end
const _MathRestricted = MathPoint{A, B, N, <:MathUnpolarized} where {A, B, N}

@inline _math_scaled(x, d::Int) = x / d
@inline _math_scaled(::Nothing, ::Int) = nothing
@inline _math_plus(x, y) = x + y
@inline _math_plus(::Nothing, ::Nothing) = nothing
@inline _math_entry(x::Tuple, ::Val{i}) where {i} = x[i]
@inline _math_entry(::Nothing, ::Val) = nothing

# σ raised to its floor and τ to τ_thr, then σ lowered to 8nτ (rules 3 and 4 of `mgga/mgga_rules.jl`).
@inline _math_floors(t::Thresholds, tt, n, ::Nothing, ::Nothing) = (nothing, nothing)
@inline _math_floors(t::Thresholds, tt, n, σ, ::Nothing) = (_raise(σ, t.sigma_floor), nothing)
@inline function _math_floors(t::Thresholds, tt, n, σ, τ)
    u = _raise(τ, tt)
    return _mgga_cap(_raise(σ, t.sigma_floor), value(n), value(u)), u
end

@inline _math_epsilon(t::Thresholds, n) = convert(typeof(value(n)), t.zeta)

# The restricted point: each channel holds half the density, half of ∇²n and τ and a quarter of σ.
@inline function _math_restricted(t::Thresholds, tt, ρ, σ, l, τ)
    n = _raise(ρ, t.density)
    g, u = _math_floors(t, tt, n, σ, τ)
    q = _math_scaled(g, 4)
    s = MathChannel(n / 2, q, _math_scaled(l, 2), _math_scaled(u, 2), value(ρ) / 2 <= t.density)
    return MathPoint(s, s, n, MathUnpolarized(_math_epsilon(t, n)), g, q, l, u)
end

@inline function _math_one_channel(t::Thresholds, tt, ρ, σ, l, τ)
    n = _raise(ρ, t.density)
    g, u = _math_floors(t, tt, n, σ, τ)
    return MathChannel(n, g, l, u, value(ρ) <= t.density)
end

# σ_αβ after the cap has shortened ∇n_α and ∇n_β (`_mgga_sigma_ab`).
@inline _math_sigma_ab(t::Thresholds, ::Nothing, a, b, τ) = nothing
@inline _math_sigma_ab(t::Thresholds, σ::Tuple, a, b, ::Nothing) = σ[2]
@inline function _math_sigma_ab(t::Thresholds, σ::Tuple, a, b, τ)
    fl = t.sigma_floor
    return _mgga_sigma_ab(σ[2], a.sigma, value(_raise(σ[1], fl)), b.sigma, value(_raise(σ[3], fl)))
end

@inline function _math_polarized(t::Thresholds, tt, ρ, σ, l, τ)
    a = _math_one_channel(t, tt, ρ[1], _math_entry(σ, Val(1)), _math_entry(l, Val(1)), _math_entry(τ, Val(1)))
    b = _math_one_channel(t, tt, ρ[2], _math_entry(σ, Val(3)), _math_entry(l, Val(2)), _math_entry(τ, Val(2)))
    return _math_point(t, a, b, _math_sigma_ab(t, σ, a, b, τ))
end

@inline _math_sigma_total(t::Thresholds, ::Nothing, ::Nothing, ::Nothing) = nothing
@inline _math_sigma_total(t::Thresholds, a, ab, b) = _raise(_sigma_total(a, ab, b), t.sigma_floor)

# The point of two channels and σ_αβ.
@inline function _math_point(t::Thresholds, a::MathChannel, b::MathChannel, ab)
    n = a.n + b.n
    return MathPoint(
        a, b, n, _math_zeta(a.n, b.n, _math_epsilon(t, n)), _math_sigma_total(t, a.sigma, ab, b.sigma), ab,
        _math_plus(a.lapl, b.lapl), _math_plus(a.tau, b.tau),
    )
end

# The point of n_α, n_β, σ, τ and ∇²n alone (`_ReducedTotal`): the channels hold their densities only.
@inline function _math_reduced(t::Thresholds, na, nb, σ, τ, l = nothing)
    n = na + nb
    a, b = MathChannel(na, nothing, nothing, nothing, false), MathChannel(nb, nothing, nothing, nothing, false)
    return MathPoint(a, b, n, _math_zeta(na, nb, _math_epsilon(t, n)), σ, nothing, l, τ)
end

# The constant ε where the value of y is below it, else y.
@inline _math_zeta_floor(y, ε) = _math_select(value(y) < ε, zero(y) + ε, y)
# a/b with the value rounded once, so that 2n_α/n is exactly 1 for equal channels.
@inline _math_ratio(a, b) = _series_with_value(fast_div(a, b), value(a) / value(b))
@inline function _math_zeta(a, b, ε)
    ζ, up, um = _zeta_parts(a, b, _math_ratio)
    p, m = _zeta_factors(ζ, value(up), value(um))
    return MathZeta(ζ, p, m, _math_zeta_floor(p, ε), _math_zeta_floor(m, ε), ε)
end
# At order 1 the series of 2n_α/n and ζ is (1 − ζ)·δn_α/n − (1 + ζ)·δn_β/n, and that of 2n_β/n its negative: two products in
# place of two quotients of series, and no difference of nearly equal terms at full polarization.
@inline function _math_zeta(a::Taylor{N, 1}, b::Taylor{N, 1}, ε) where {N}
    va, vb = value(a), value(b)
    n = va + vb
    up, um, r = 2 * va / n, 2 * vb / n, inv(n)
    d = (um * r) * a - (up * r) * b
    p, m = _series_with_value(d, up), _series_with_value(-d, um)
    ζ = _series_with_value(d, ifelse(va >= vb, 1 - um, up - 1))
    return MathZeta(ζ, p, m, _math_zeta_floor(p, ε), _math_zeta_floor(m, ε), ε)
end
# ζ given as a number or series x.
@inline function _math_zeta(x, ε)
    p, m = 1 + x, 1 - x
    return MathZeta(x, p, m, _math_zeta_floor(p, ε), _math_zeta_floor(m, ε), ε)
end

# The gas that holds the channel s alone: ζ = 1, the other channel at its floors and cut.
@inline function _math_single(t::Thresholds, tt, s::MathChannel, ε = _math_epsilon(t, s.n))
    R = typeof(value(s.n))
    e = MathChannel(convert(R, t.density), _like(s.sigma, R, t.sigma_floor), _like(s.lapl, R, 0), _like(s.tau, R, tt), true)
    z = MathZeta(one(R), 2 * one(R), zero(R), 2 * one(R), ε, ε)
    return MathPoint(s, e, s.n, z, s.sigma, _like(s.sigma, R, 0), s.lapl, s.tau)
end
@inline _like(::Nothing, ::Type, x) = nothing
@inline _like(::Any, ::Type{R}, x) where {R} = convert(R, x)
# A component without τ has no threshold of τ and none in its point.
@inline _like(::Any, ::Type, ::Nothing) = nothing
@inline _like(::Nothing, ::Type, ::Nothing) = nothing

# The point p with the inputs of a component replaced: every input is given, in the restricted case those of
# one channel.
@inline _math_replaced(p::MathPoint, na, nb, sa, sab, sb, la, lb, ta, tb) =
    _math_point_of(p.z.threshold, MathChannel(na, sa, la, ta, p.a.cut), MathChannel(nb, sb, lb, tb, p.b.cut), sab)
@inline function _math_replaced(p::_MathRestricted, na, sa, sab, la, ta)
    s = MathChannel(na, sa, la, ta, p.a.cut)
    return MathPoint(s, s, 2 * na, p.z, _twice(_math_plus(sa, sab)), sab, _twice(la), _twice(ta))
end
@inline _twice(::Nothing) = nothing
@inline _twice(x) = 2 * x
@inline function _math_point_of(ε, a::MathChannel, b::MathChannel, ab)
    n = a.n + b.n
    return MathPoint(
        a, b, n, _math_zeta(a.n, b.n, ε), _math_sigma_sum(a.sigma, ab, b.sigma), ab,
        _math_plus(a.lapl, b.lapl), _math_plus(a.tau, b.tau),
    )
end
@inline _math_sigma_sum(::Nothing, ::Nothing, ::Nothing) = nothing
@inline _math_sigma_sum(a, ab, b) = _sigma_total(a, ab, b)

# --- energies ------------------------------------------------------------------------------------------

@inline _math_uncut(e, cut::Bool) = ifelse(cut, zero(e), e)
@inline _math_uncut(::Nothing, ::Bool) = nothing
# The energy e_α + e_β + t, where a formula without a sum over the channels has `nothing` for e_α and e_β.
@inline _math_with_channels(::Nothing, ::Nothing, t) = t
@inline _math_with_channels(a, b, t) = (a + b) + t

# The energy per volume of the generated functional f at the point p.
@inline _math_energy(f::_MathFunctional, p::MathPoint) = _math_energy_of(_math_form(f, p), p)
@inline _math_energy_of(f, p) = _math_energy(_math_shape(f), f, p)
# The form of f evaluated at p. The hints of the TPSS-like correlations keep the digits of the derivatives where one channel is nearly empty.
# A restricted point has two equal channels, and at order 2 their formula without the hints is as accurate there and faster; at order 1 it is
# faster on Apple M-series and slower on x86-64 (AVX-512).
const _PLAIN_FORM_FROM = Sys.ARCH === :aarch64 ? 1 : 2
@inline _math_form(f, p) = f
@inline _math_plain_form(f, p::_MathRestricted) = _PLAIN_FORM_FROM <= _math_order(p.n) <= 2 ? f.components.plain : f
@inline function _math_energy(::_ChannelSum, f, p::MathPoint)
    a, b = _math_channel(f, p.a), _math_channel(f, p.b)
    return _math_uncut(a.energy, p.a.cut) + _math_uncut(b.energy, p.b.cut)
end
@inline _math_energy(::_ChannelSum, f, p::_MathRestricted) = 2 * _math_uncut(_math_channel(f, p.a).energy, p.a.cut)
@inline _math_energy(::Union{_ReducedTotal, _JointTotal, _DensityTotal}, f, p::MathPoint) = _math_total(f, p, nothing, nothing)
@inline function _math_energy(::_ChannelsAndTotal, f, p::MathPoint)
    a, b = _math_channel(f, p.a), _math_channel(f, p.b)
    return _math_with_channels(_math_uncut(a.energy, p.a.cut), _math_uncut(b.energy, p.b.cut), _math_pair_energy(f, p, _math_total(f, p, a, b)))
end
@inline function _math_energy(::_ChannelsAndTotal, f, p::_MathRestricted)
    a = _math_channel(f, p.a)
    e = _math_uncut(a.energy, p.a.cut)
    return _math_with_channels(e, e, _math_pair_energy(f, p, _math_total(f, p, a, a)))
end

# The energy e of the pairs of opposite spin in the `op_*_c` functionals: zero where one channel is cut and there are no pairs.
# The formula falls off only as the cube root of the density of the smaller channel, so at n_thr it still holds 1e-6 Hartree.
# `op_pw91_c` keeps this value, as in Libxc.
@inline _math_pair_energy(f, p, e) = e
@inline _math_pair_energy(f::Union{MathLDA{name}, MathGGA{name}}, p, e) where {name} =
    name in (:op_b88_c, :op_g96_c, :op_pbe_c, :op_xalpha_c) ? _math_uncut(e, p.a.cut | p.b.cut) : e

# The energy per volume at the caller's inputs. Polarized, an energy that is not a sum over the channels is
# that per particle at the raised channels times the caller's density, as in the hand-written functionals
# (`_wb97_caller_density`).
@inline _math_energy_at(f, ρ, σ, l, τ) = _math_energy(f, _math_restricted(f.thresholds, _math_tau_threshold(f), ρ, σ, l, τ))
@inline function _math_energy_at(f, ρ::Tuple, σ, l, τ)
    p = _math_polarized(f.thresholds, _math_tau_threshold(f), ρ, σ, l, τ)
    return _math_caller(_math_shape(f), _math_energy(f, p), value(ρ[1]) + value(ρ[2]), value(p.n))
end
@inline _math_caller(::_ChannelSum, e, n, nr) = e
@inline _math_caller(::Any, e, n, nr) = _wb97_caller_density(e, n, nr)

@inline _energy_density(f::MathLDA, ρ) = _math_energy_at(f, ρ, nothing, nothing, nothing)
@inline _energy_density(f::MathLDA, ρ::Tuple) = _math_energy_at(f, ρ, nothing, nothing, nothing)
@inline _energy_density(f::MathGGA, ρ, σ) = _math_energy_at(f, ρ, σ, nothing, nothing)
@inline _energy_density(f::MathGGA, ρ::Tuple, σ::Tuple) = _math_energy_at(f, ρ, σ, nothing, nothing)
@inline _energy_density(f::MathMGGA, ρ, σ, τ) = _math_energy_at(f, ρ, σ, nothing, τ)
@inline _energy_density(f::MathMGGA, ρ::Tuple, σ::Tuple, τ::Tuple) = _math_energy_at(f, ρ, σ, nothing, τ)
@inline _energy_density(f::MathLaplacian, ρ, σ, l, τ) = _math_energy_at(f, ρ, σ, l, _math_formula_tau(f, τ))
@inline _energy_density(f::MathLaplacian, ρ::Tuple, σ::Tuple, l::Tuple, τ::Tuple) = _math_energy_at(f, ρ, σ, l, _math_formula_tau(f, τ))
# The τ of the formula: `nothing`, and with it no cap σ ≤ 8nτ, where the formula has none.
@inline _math_formula_tau(f::MathLaplacian, τ) = _math_formula_tau(_math_uses_tau(f), τ)
@inline _math_formula_tau(::Val{true}, τ) = τ
@inline _math_formula_tau(::Val{false}, τ) = nothing
# The τ that is checked and seeded: zero where the formula has none, whatever the caller gave.
@inline _given_tau(::AbstractLaplacianMGGA, τ) = τ
@inline _given_tau(f::MathLaplacian, τ) = _given_tau(_math_uses_tau(f), τ)
@inline _given_tau(::Val{true}, τ) = τ
@inline _given_tau(::Val{false}, τ::Real) = zero(τ)
@inline _given_tau(::Val{false}, τ::Tuple) = map(zero, τ)

# Zero below n_thr: the total density (strict), or for a sum over the channels a restricted channel at n_thr.
@inline _math_cutoff(f, ρ::Real) = _math_cutoff(_math_shape(f), f.thresholds.density, ρ)
@inline _math_cutoff(f, ρ::Tuple) = _sum_below(ρ[1], ρ[2], f.thresholds.density)
@inline _math_cutoff(::_ChannelSum, t, ρ::Real) = ρ / 2 <= t
@inline _math_cutoff(::Any, t, ρ::Real) = ρ < t
@inline _cutoff(f::MathLDA, ρ::Real) = _math_cutoff(f, ρ)
@inline _cutoff(f::MathLDA, ρ::Tuple) = _math_cutoff(f, ρ)
@inline _cutoff(f::MathGGA, ρ::Real, σ::Real) = _math_cutoff(f, ρ)
@inline _cutoff(f::MathGGA, ρ::Tuple, σ::Tuple) = _math_cutoff(f, ρ)
@inline _cutoff(f::MathMGGA, ρ::Real, σ::Real, τ::Real) = _math_cutoff(f, ρ)
@inline _cutoff(f::MathMGGA, ρ::Tuple, σ::Tuple, τ::Tuple) = _math_cutoff(f, ρ)
@inline _cutoff(f::MathLaplacian, ρ::Real, σ::Real, l::Real, τ::Real) = _math_cutoff(f, ρ)
@inline _cutoff(f::MathLaplacian, ρ::Tuple, σ::Tuple, l::Tuple, τ::Tuple) = _math_cutoff(f, ρ)

# --- components -----------------------------------------------------------------------------------------

# A hand-written kernel takes series for all its inputs: a plain number beside a series becomes a constant
# series.
@inline _math_like(x::Taylor, z) = x
@inline _math_like(x::Real, z) = z + x
@inline _math_pair(a, b) = (_math_like(a, zero(b)), _math_like(b, zero(a)))
@inline _math_sigmas(p::MathPoint) = (_math_like(p.a.sigma, zero(p.sigma)), _math_like(p.sigma_ab, zero(p.sigma)), _math_like(p.b.sigma, zero(p.sigma)))

# The energy per volume of the component c at the point p.
@inline _component_energy(c::_ZetaLDA, p::MathPoint) = p.n * _component_per_particle(c, p)
@inline _component_energy(c::AbstractLDA, p::_MathRestricted) = _energy_density(c, p.n)
@inline _component_energy(c::AbstractLDA, p::MathPoint) = _energy_density(c, _math_pair(p.a.n, p.b.n))
@inline _component_energy(c::AbstractGGA, p::_MathRestricted) = _energy_density(c, p.n, p.sigma)
@inline _component_energy(c::AbstractGGA, p::MathPoint) = _energy_density(c, _math_pair(p.a.n, p.b.n), _math_sigmas(p))
# LYP without the scaling of exp(−c·n^(−1/3)) below the smallest numbers (`_lyp_exponential`): in Float64 its term is
# there below 1e-250 of the rest of the energy.
@inline _component_energy(c::LYPCorrelation, p::_MathRestricted) = _lyp_restricted(c, p.n, p.sigma, Val(false))
@inline _component_energy(c::LYPCorrelation, p::MathPoint) = _lyp_polarized(c, _math_pair(p.a.n, p.b.n), _math_sigmas(p), Val(true), false, Val(false))[1]
@inline _component_energy(c::AbstractMGGA, p::_MathRestricted) = _energy_density(c, p.n, p.sigma, p.tau)
@inline _component_energy(c::AbstractMGGA, p::MathPoint) = _energy_density(c, _math_pair(p.a.n, p.b.n), _math_sigmas(p), _math_pair(p.a.tau, p.b.tau))
# A generated functional is evaluated at the point itself. The methods name each type and both kinds of
# point, so that none is ambiguous with those of the supertypes above.
for F in (:MathLDA, :MathGGA, :MathMGGA, :MathLaplacian), P in (:MathPoint, :_MathRestricted)
    @eval @inline _component_energy(c::$F, p::$P) = _math_energy(c, p)
end
@inline _component_energy(c::_ZetaLDA, p::_MathRestricted) = p.n * _component_per_particle(c, p)
@inline _component_energy(c::XC, p::MathPoint) = _component_sum(c.terms, p)
@inline _component_sum(t::Tuple{Any}, p) = t[1][1] * _component_energy(t[1][2], p)
@inline _component_sum(t::Tuple, p) = _component_sum((t[1],), p) + _component_sum(Base.tail(t), p)
@inline _component_energy(c::MathMix, p::MathPoint) = _component_energy(c.semilocal, p)

# The energy per particle of the component c at the point p.
@inline _component_per_particle(c, p::MathPoint) = _component_energy(c, p) / p.n
@inline _component_per_particle(c::_ZetaLDA, p::MathPoint) = _component_value(c, _seitz_radius(p.n), p.z)

# The result of a component at given inputs: r_s and ζ for a correlation of the uniform gas.
@inline _component_value(c::_MathFunctional, x::Vararg{Any, N}) where {N} = _math_value(c, x...)
@inline _component_value(c::_ZetaLDA, rs, z::MathZeta) = _eps_c(c, rs, z.zeta, value(z.up), value(z.um), z.threshold)
@inline _component_value(c::_ZetaLDA, rs, z::MathUnpolarized) = _eps_c(c, rs)

# The energy per volume of the component c in the gas that holds the channel s alone, zero for a cut channel. There
# is no method for a hand-written GGA or meta-GGA: it would raise the empty channel to n_thr, so that ζ is not 1.
@inline _component_channel(c, s::MathChannel) = _math_uncut(_component_single(c, s), s.cut)
# The same with (1 - ζ)^(2//3) exact to rounding: the fourth power of the floor ε of 1 - ζ adds less than 1e-17 to φ(1) = 2^(-1//3), ε itself 2e-11.
# Formed with `abs2`: with `^4` orders 1 and 2 of the TPSS-like correlations take twice the time at restricted points (Apple M6).
@inline _component_alone(c, s::MathChannel) =
    _math_uncut(_math_energy(c, _math_single(c.thresholds, _math_tau_threshold(c), s, abs2(abs2(_math_epsilon(c.thresholds, s.n))))), s.cut)
# x/e_σ with that energy: zero where the channel is cut, whose energy is zero.
@inline _component_over_channel(x, c, s::MathChannel) = _math_uncut(x / _component_single(c, s), s.cut)
@inline _component_single(c::PW92Correlation, s::MathChannel) = _ueg_same(c, s.n)
# At ζ = 1, where f(ζ) = ζ⁴ = 1, the interpolation of VWN is its fit of the fully polarized gas.
@inline _component_single(c::VWNCorrelation, s::MathChannel) = s.n * _vwn_G(fast_sqrt(_seitz_radius(s.n)), c.sets[2])
@inline _component_single(c::_ZetaLDA, s::MathChannel) = _component_energy(c, _math_single(c.thresholds, nothing, MathChannel(s.n, nothing, nothing, nothing, s.cut)))
@inline _component_single(c::AbstractLDA, s::MathChannel) = _energy_density(c, (s.n, zero(s.n)))
for F in (:MathLDA, :MathGGA, :MathMGGA, :MathLaplacian)
    @eval @inline _component_single(c::$F, s::MathChannel) = _math_single_energy(_math_shape(c), c, s)
end
@inline _component_single(c::MathMix, s::MathChannel) = _component_single(c.semilocal, s)
@inline _component_single(c::XC, s::MathChannel) = _component_single_sum(c.terms, s)
@inline _component_single_sum(t::Tuple{Any}, s) = t[1][1] * _component_single(t[1][2], s)
@inline _component_single_sum(t::Tuple, s) = _component_single_sum((t[1],), s) + _component_single_sum(Base.tail(t), s)
@inline _math_single_energy(::_ChannelSum, c, s::MathChannel) = _math_channel(c, s).energy
@inline _math_single_energy(::Any, c, s::MathChannel) = _math_energy(c, _math_single(c.thresholds, _math_tau_threshold(c), s))

# The energy per particle of PW92 or VWN in the fully polarized gas of density n, and the energy per volume of the channel s
# from it, zero for a cut channel. A generated file forms the first once per channel, for its channel energy and
# for `_component_opposite`.
const _OppositeLDA = Union{PW92Correlation, VWNCorrelation}
@inline _component_same(c::_OppositeLDA, n) = _ueg_g1(c, n)
@inline _component_channel_of(s::MathChannel, g) = _math_uncut(s.n * g, s.cut)

# n·ε_c − e_α − e_β of PW92 or VWN, the opposite-spin part, from the energies per particle `ga` and `gb` of the two channels
# (`_component_same`, also where a channel is cut). It is formed without that difference (`_ueg_opposite`), which cancels
# near full polarization; a cut channel, whose channel energy is zero, has its own energy added back.
@inline function _component_opposite(c::_OppositeLDA, p::MathPoint, ga, gb)
    e = _ueg_opposite(c, p.a.n, p.b.n, p.z.threshold, ga, gb)
    z = zero(e)
    return e + (ifelse(p.a.cut, z + p.a.n * ga, z) + ifelse(p.b.cut, z + p.b.n * gb, z))
end
# At ζ = 0 (`_ueg_restricted`).
@inline function _component_opposite(c::_OppositeLDA, p::_MathRestricted, ga, gb)
    e = p.n * (_component_per_particle(c, p) - ga)
    return e + ifelse(p.a.cut, p.n * ga, zero(e))
end

# ε_c of PW92 less the energy per particle of the larger channel alone, formed without that difference
# (`_pw92_major_difference_given`), from `ga` and `gb` as above.
@inline function _component_major_difference(c::PW92Correlation, p::MathPoint, ga, gb)
    z = zero(p.a.n + p.b.n)
    a, b = p.a.n + z, p.b.n + z
    alarger = value(a) >= value(b)
    nm, no, gm = ifelse(alarger, a, b), ifelse(alarger, b, a), ifelse(alarger, ga + z, gb + z)
    return _pw92_major_difference_given(c, nm, no, nm + no, convert(typeof(value(z)), p.z.threshold), gm)[1]
end
# At ζ = 0.
@inline _component_major_difference(c::PW92Correlation, p::_MathRestricted, ga, gb) = _component_per_particle(c, p) - ga

# --- seeds ----------------------------------------------------------------------------------------------

# The seeds of one channel's n, σ, ∇²n and τ: the power of two at or below the larger of the input's size and its natural
# size at the channel's density, the σ at which s is about 1, about τ of the uniform gas and the ∇²n at which q is of order
# 1. A seed only has to be of the size of its input; as a power of two it has an exact reciprocal, and neither takes a
# division or a cube root.
@inline _math_scale(x::Real) = x
@inline _math_scale(x::Float64) = reinterpret(Float64, reinterpret(UInt64, min(x, 0x1p1022)) & 0x7ff0000000000000)
@inline _math_scale_inverse(s::Real) = inv(s)
@inline _math_scale_inverse(s::Float64) = reinterpret(Float64, 0x7fe0000000000000 - reinterpret(UInt64, s))
@inline _inverse_scales(::_MathFunctional, s::Tuple) = map(_math_scale_inverse, s)
# A density of an LDA is its own seed: the powers of n are formed with its reciprocal in any case.
@inline _math_density_scale(::_MathFunctional, x) = _math_scale(x)
@inline _math_density_scale(::MathLDA, x) = x
@inline _inverse_scales(::MathLDA, s::Tuple) = map(inv, s)
# The natural sizes 4(6π²)^(2/3)·n^(8/3), about 2⁶·n^(8/3), and `_tau_size`, about 2·n^(5/3), of a positive normal n; in
# Float64 as powers of two, with 5/3 = 1 + 1/2 + 1/8 + 1/32 + 1/128 + … in shifts of the exponent of n.
@inline _math_sigma_size(n::R) where {R} = _pbe_x_c6(R) * _pow8(fast_cbrt(n))
@inline _math_sigma_size(n::Float64) = _math_power_of_two(_math_exponent(n) + _math_five_thirds(_math_exponent(n)) + 6)
@inline _math_tau_size(n) = _tau_size(n)
@inline _math_tau_size(n::Float64) = _math_power_of_two(_math_five_thirds(_math_exponent(n)) + 1)
@inline _math_exponent(n::Float64) = reinterpret(Int64, n) >> 52 - 1023
@inline _math_five_thirds(e::Int64) = e + e >> 1 + e >> 3 + e >> 5 + e >> 7
@inline _math_power_of_two(e::Int64) = reinterpret(Float64, (clamp(e, -1022, 1022) + 1023) << 52)
@inline _math_sigma_seed(::Nothing, n::R, m::R) where {R} = nothing
@inline _math_sigma_seed(σ, n::R, m::R) where {R} = _math_scale(max(abs(σ), _math_sigma_size(n), m))
@inline _math_tau_seed(::Nothing, n::R, m::R) where {R} = nothing
@inline _math_tau_seed(τ, n::R, m::R) where {R} = _math_scale(max(abs(τ), _math_tau_size(n), m))
@inline _math_lapl_seed(::Nothing, n::R, m::R) where {R} = nothing
@inline _math_lapl_seed(l, n::R, m::R) where {R} = _math_scale(max(abs(l), _math_tau_size(n), m))
@inline function _math_channel_seeds(f, n::R, σ, l, τ) where {R}
    m = _seed_minimum(R)
    nr = max(n, convert(R, f.thresholds.density), m)
    return (_density_seed_of(f, n, m), _math_sigma_seed(σ, nr, m), _math_lapl_seed(l, nr, m), _math_tau_seed(τ, nr, m))
end
@inline _density_seed_of(f, n::R, m::R) where {R} = _math_density_scale(f, max(abs(n), convert(R, f.thresholds.density), m))

# The seeds of n_α and n_β of an energy of n and ζ: the larger channel at the total density, the smaller at its
# share of it, at least ε_ζ (as the ζ-LDAs, `_seed_scales`).
@inline function _math_density_seeds(f, ρ::NTuple{2, R}) where {R}
    t = convert(R, f.thresholds.density)
    a, b = max(ρ[1], t), max(ρ[2], t)
    m = _seed_minimum(R)
    s = _math_density_scale(f, max(a + b, m))
    small = _math_density_scale(f, max(min(2 * min(a, b), s), s * convert(R, f.thresholds.zeta), m))
    return a >= b ? (s, small, s) : (small, s, s)
end

# All seeds in input order: restricted (n, σ, ∇²n, τ), polarized the components of ρ, σ, ∇²n and τ in turn, without
# those of absent inputs.
@inline _math_seeds(f, ρ::Real, σ, l, τ) = _math_present(_math_channel_seeds(f, ρ, σ, l, τ))
# Linear in σ and ∇²n, with coefficients of the size of n^(-5/3): its series stay far inside the range of a Float64 without scales.
@inline _math_seeds(::MathLaplacian{:lp90_xc}, ρ::Real, σ, l, τ) = map(one, _math_present((ρ, σ, l, τ)))
@inline _math_seeds(f, ρ::Tuple, σ, l, τ) = _math_seeds(_math_shape(f), f, ρ, σ, l, τ)
@inline function _math_seeds(::_ChannelSum, f, ρ::NTuple{2, R}, σ, l, τ) where {R}
    a = _math_channel_seeds(f, ρ[1], _math_entry(σ, Val(1)), _math_entry(l, Val(1)), _math_entry(τ, Val(1)))
    b = _math_channel_seeds(f, ρ[2], _math_entry(σ, Val(3)), _math_entry(l, Val(2)), _math_entry(τ, Val(2)))
    ab = _math_cross_seed(σ, _seed_minimum(R))
    return _math_present((a[1], b[1], a[2], ab, b[2], a[3], b[3], a[4], b[4]))
end
@inline _math_cross_seed(::Nothing, m) = nothing
@inline _math_cross_seed(σ::Tuple, m) = _math_scale(max(abs(σ[2]), m))
@inline function _math_seeds(::Any, f, ρ::NTuple{2, R}, σ, l, τ) where {R}
    m = _seed_minimum(R)
    sa, sb, n = _math_density_seeds(f, ρ)
    @inline g(i::Val) = _math_sigma_seed(_math_entry(σ, i), n, m)
    t = _math_tau_seed(_math_plus(_math_entry(τ, Val(1)), _math_entry(τ, Val(2))), n, m)
    return _math_present((sa, sb, g(Val(1)), g(Val(2)), g(Val(3)), _math_lapl_seed(_math_entry(l, Val(1)), n, m), _math_lapl_seed(_math_entry(l, Val(2)), n, m), t, t))
end
# The seeds at order K: 1 up to order 1, where every coefficient is a first derivative of an intermediate quantity, far inside
# the range of a Float64.
@inline _math_seeds_at(::Val{K}, s::Tuple) where {K} = K <= 1 ? map(one, s) : s
# The entries of a tuple that are not `nothing`.
@inline _math_present(::Tuple{}) = ()
@inline _math_present(t::Tuple{Nothing, Vararg}) = _math_present(Base.tail(t))
@inline _math_present(t::Tuple) = (t[1], _math_present(Base.tail(t))...)

@inline _seed_scales(f::MathLDA, ::Val{K}, ρ::Real) where {K} = _math_seeds_at(Val(K), _math_seeds(f, ρ, nothing, nothing, nothing))
@inline _seed_scales(f::MathLDA, ::Val{K}, ρ::NTuple{2, R}) where {K, R} = _math_seeds_at(Val(K), _math_seeds(f, ρ, nothing, nothing, nothing))
@inline _seed_scales(f::MathGGA, ::Val{K}, ρ::R, σ::R) where {K, R} = _math_seeds_at(Val(K), _math_seeds(f, ρ, σ, nothing, nothing))
@inline _seed_scales(f::MathGGA, ::Val{K}, ρ::NTuple{2, R}, σ::NTuple{3, R}) where {K, R} = _math_seeds_at(Val(K), _math_seeds(f, ρ, σ, nothing, nothing))
@inline _seed_scales(f::MathMGGA, ::Val{K}, ρ::R, σ::R, τ::R) where {K, R} = _math_seeds_at(Val(K), _math_seeds(f, ρ, σ, nothing, τ))
@inline _seed_scales(f::MathMGGA, ::Val{K}, ρ::NTuple{2, R}, σ::NTuple{3, R}, τ::NTuple{2, R}) where {K, R} = _math_seeds_at(Val(K), _math_seeds(f, ρ, σ, nothing, τ))

# --- derivatives ----------------------------------------------------------------------------------------

# Every derivative zero where `cut` holds.
@inline _math_cut_all(d::NTuple{N}, cut::Bool) where {N} = ntuple(i -> ifelse(cut, zero(d[i]), d[i]), Val(N))
# The derivatives of the channel term of the inputs x (without absent ones) at the seeds s.
@inline function _math_channel_derivatives(f, ::Val{K}, x::NTuple{N}, s::NTuple{N}) where {K, N}
    v = _seed(Val(K), x, s)
    c = _math_one_channel(f.thresholds, _math_tau_threshold(f), _math_inputs(f, v)...)
    return derivatives(_math_uncut(_math_channel(f, c).energy, c.cut), _inverse_scales(f, s))
end
# The variables v of one channel as (n, σ, ∇²n, τ), `nothing` for an absent one.
@inline _math_inputs(::MathLDA, v) = (v[1], nothing, nothing, nothing)
@inline _math_inputs(::MathGGA, v) = (v[1], v[2], nothing, nothing)
@inline _math_inputs(::MathMGGA, v) = (v[1], v[2], nothing, v[3])
@inline _math_inputs(::MathLaplacian, v::NTuple{4, Any}) = v
@inline _math_inputs(::MathLaplacian, v::NTuple{3, Any}) = (v[1], v[2], v[3], nothing)

# An energy of n alone: its derivatives in the one variable n = n_α + n_β, at the raised density nr, those of order j for each of the
# j + 1 choices of channels.
@inline _derivatives_at(f::MathLDA, k::Val, ρ::NTuple{2, Real}) = _math_derivatives(_math_shape(f), f, k, ρ)
@inline _math_derivatives(::Any, f::MathLDA, k::Val, ρ) = @invoke _derivatives_at(f::AbstractLDA, k::Val, ρ::NTuple{2, Real})
@inline function _math_derivatives(::_DensityTotal, f::MathLDA, ::Val{K}, ρ) where {K}
    R = _result_type(f, ρ)
    a, b, t = convert(R, ρ[1]), convert(R, ρ[2]), convert(R, f.thresholds.density)
    n, nr = a + b, max(a, t) + max(b, t)
    s = _math_seeds_at(Val(K), (nr,))
    e = _math_caller(_DensityTotal(), _math_density_energy(f, _raise(_seed(Val(K), (n,), s)[1], nr)), n, nr)
    d = _math_each_choice(derivatives(e, _inverse_scales(f, s)))
    return _outputs(Val(K), Val(2), Val(0), _math_cut_all(d, _math_cutoff(f, (a, b))))
end
# The formula takes nothing from the point but n.
@inline _math_density_energy(f, n) = _math_total(f, MathPoint(nothing, nothing, n, MathUnpolarized(_math_epsilon(f.thresholds, n)), nothing, nothing, nothing, nothing), nothing, nothing)
@inline _math_each_choice(d::Tuple{Any}) = d
@inline _math_each_choice(d::NTuple{N, Any}) where {N} = (_math_each_choice(Base.front(d))..., ntuple(_ -> d[N], Val(N))...)

# Polarized: a sum over the channels is differentiated channel by channel and the derivatives merged (as
# `pbe_x` and `tpss_x`), a function of the total σ and τ in those variables (as `p86_c` and `scan_c`), any
# other energy in all inputs, whose masks keep each channel's terms in its own variables.
@inline _derivatives_at(f::MathGGA, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) = _math_derivatives(_math_shape(f), f, k, ρ, σ)
@inline function _math_derivatives(::Any, f::MathGGA, ::Val{K}, ρ, σ) where {K}
    r, g = _math_gga_point(f, ρ, σ)
    return _derive(f, Val(K), Val(2), Val(3), (r..., g...), _seed_scales(f, Val(K), r, g))
end
@inline function _math_gga_point(f, ρ, σ)
    R = _result_type(f, ρ, σ)
    return (convert(R, ρ[1]), convert(R, ρ[2])), (convert(R, σ[1]), convert(R, σ[2]), convert(R, σ[3]))
end
@inline function _math_derivatives(::_ChannelSum, f::MathGGA, ::Val{K}, ρ, σ) where {K}
    r, g = _math_gga_point(f, ρ, σ)
    s = _seed_scales(f, Val(K), r, g)
    a = _math_channel_derivatives(f, Val(K), (r[1], g[1]), (s[1], s[3]))
    b = _math_channel_derivatives(f, Val(K), (r[2], g[3]), (s[2], s[5]))
    return _outputs(Val(K), Val(2), Val(3), _math_cut_all(_pbe_x_merge(Val(K), a, b), _math_cutoff(f, r)))
end
@inline function _math_derivatives(::_ReducedTotal, f::MathGGA, ::Val{K}, ρ, σ) where {K}
    r, g = _math_gga_point(f, ρ, σ)
    p = _math_polarized(f.thresholds, nothing, r, g, nothing, nothing)
    sa, sb, n = _math_density_seeds(f, r)
    s = _math_seeds_at(Val(K), (sa, sb, _math_sigma_seed(p.sigma, n, _seed_minimum(typeof(n)))))
    v = _seed(Val(K), (p.a.n, p.b.n, p.sigma), s)
    e = _math_total(f, _math_reduced(f.thresholds, v[1], v[2], v[3], nothing), nothing, nothing)
    d = _p86_expand(Val(K), derivatives(_wb97_caller_density(e, r[1] + r[2], p.n), _inverse_scales(f, s)))
    return _outputs(Val(K), Val(2), Val(3), _math_cut_all(d, _math_cutoff(f, r)))
end

@inline _derivatives_at(f::MathMGGA, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, τ::NTuple{2, Real}) = _math_derivatives(_math_shape(f), f, k, ρ, σ, τ)
@inline function _math_derivatives(::Any, f::MathMGGA, ::Val{K}, ρ, σ, τ) where {K}
    r, g, t = _mgga_point(_result_type(f, ρ, σ, τ), ρ, σ, τ)
    return _derive(f, Val(K), Val(2), Val(3), Val(2), (r..., g..., t...), _seed_scales(f, Val(K), r, g, t))
end
@inline function _math_derivatives(::_ChannelSum, f::MathMGGA, ::Val{K}, ρ, σ, τ) where {K}
    r, g, t = _mgga_point(_result_type(f, ρ, σ, τ), ρ, σ, τ)
    s = _seed_scales(f, Val(K), r, g, t)
    a = _math_channel_derivatives(f, Val(K), (r[1], g[1], t[1]), (s[1], s[3], s[6]))
    b = _math_channel_derivatives(f, Val(K), (r[2], g[3], t[2]), (s[2], s[5], s[7]))
    return _outputs(Val(K), Val(2), Val(3), Val(2), _math_cut_all(_tpss_x_merge(Val(K), a, b), _math_cutoff(f, r)))
end
@inline function _math_derivatives(::_ReducedTotal, f::MathMGGA, ::Val{K}, ρ, σ, τ) where {K}
    r, g, t = _mgga_point(_result_type(f, ρ, σ, τ), ρ, σ, τ)
    p = _math_polarized(f.thresholds, f.tau_threshold, r, g, nothing, t)
    sa, sb, n = _math_density_seeds(f, r)
    m = _seed_minimum(typeof(n))
    s = _math_seeds_at(Val(K), (sa, sb, _math_sigma_seed(p.sigma, n, m), _math_tau_seed(p.tau, n, m)))
    v = _seed(Val(K), (p.a.n, p.b.n, p.sigma, p.tau), s)
    e = _math_total(f, _math_reduced(f.thresholds, v...), nothing, nothing)
    d = _scan_c_merge(Val(K), derivatives(_wb97_caller_density(e, r[1] + r[2], p.n), _inverse_scales(f, s)))
    return _outputs(Val(K), Val(2), Val(3), Val(2), _math_cut_all(d, _math_cutoff(f, r)))
end

# The polarized outputs of a functional that is a sum over the channels hold runs of exact zeros, the derivatives that
# mix the channels or belong to σ_αβ (`_store_all_dense!`).
_round_robin_stores(f::_MathFunctional) = _math_channel_zeros(_math_shape(f))
_round_robin_in_xc(f::_MathFunctional) = _math_channel_zeros(_math_shape(f))
_math_channel_zeros(::Union{_ChannelSum, _ChannelsAndTotal}) = true
_math_channel_zeros(::Union{_ReducedTotal, _JointTotal, _DensityTotal}) = false
# So do those of a joint meta-GGA that does not take σ_αβ, four in v2sigmatau, and of a functional with Laplacian inputs whose
# formula does not depend on τ, both components of vtau.
_round_robin_stores(f::MathMGGA) = _math_shape(f) !== _ReducedTotal()
_round_robin_stores(f::MathLaplacian) = _math_uses_tau(f) === Val(false) || _math_shape(f) !== _ReducedTotal()

# Short formulas run faster with eight chains than with four at orders 0 and 1, others with two at order 2 (Apple M-series, from 20 to
# 10^5 points); most longer ones lose with either.
_narrow_interleave(::Union{MathLDA{:lp96_c}, MathLDA{:lp96_k}, MathLDA{:rae_x}, MathLDA{:zlp_lda_xc}, MathGGA{:wi_c}, MathGGA{:wl_c}}, ::Union{Val{0}, Val{1}}) = Val(8)
_narrow_interleave(::Union{MathLaplacian{:br89_explicit_x}, MathLaplacian{:lp90_xc}, MathLDA{:pk09_c}}, ::Val{0}) = Val(8)
# The short form of `ksdt_xc`: the restricted cells of orders 0 and 1 are 7 to 14 % faster than with four, order 2 1 to 3 % faster than as emitted.
_narrow_interleave(::MathLDA{:ksdt_short}, ::Val) = Val(8)
_interleave_count(bits::Integer, f::MathLDA{:rel_x}, k::Union{Val{0}, Val{1}}, ::Vector) = bits <= 128 ? Val(8) : _wide_interleave(f, k, Val(1))
_narrow_interleave(::Union{MathLDA{:ehwlrg_1_1d_xc}, MathLDA{:lp96_k}, MathLDA{:zlp_lda_xc}, MathGGA{:w94_c}}, ::Val{2}) = Val(2)

# On wider vectors these polarized loops, most of formulas with the Laplacian, are faster as the vectorizer emits them, by 6
# to 28 % (AVX-512, 10^5 points); most others gain from the general count.
_wide_interleave(::Union{MathLaplacian{:prhg07_2d_x}, MathLaplacian{:rlda_x}, MathLaplacian{:mk00_x}, MathGGA{:wl_c}}, ::Val{0}, ::Val{2}) = Val(1)
_wide_interleave(::MathLaplacian{:b98_xc}, ::Val{1}, ::Val{2}) = Val(1)
const _WIDE_FLOAT32_LOOPS = Union{
    MathLaplacian{:b00_x}, MathLaplacian{:b94_c}, MathLaplacian{:br89_x}, MathLaplacian{:cc06_xc}, MathLaplacian{:r2scanl_x},
    MathLaplacian{:revscanl_x}, MathLaplacian{:scanl_x},
}
_interleave_count(f::_WIDE_FLOAT32_LOOPS, k::Val{0}, ::Matrix{Float32}) = _VECTOR_BITS <= 128 ? _narrow_interleave(f, k) : Val(1)
# Two chains make the VWN forms up to 7 % faster at order 0 (AVX-512), but the restricted loop over Float64 10 % slower.
const _VWN_FORMS = Union{MathLDA{:vwn_1_c}, MathLDA{:vwn_2_c}, MathLDA{:vwn_3_c}, MathLDA{:vwn_4_c}}
_interleave_count(f::_VWN_FORMS, k::Val{0}, ::Union{Vector{Float32}, Matrix{Float32}, Matrix{Float64}}) = _VECTOR_BITS <= 128 ? _narrow_interleave(f, k) : Val(2)

# A generated meta-GGA raises no seed: the loop at the default seeds evaluates `_derivatives_at`.
@inline _derivatives_default(f::MathMGGA, k::Val, ρ::Real, σ::Real, τ::Real) = (_derivatives_at(f, k, ρ, σ, τ), false)
@inline _derivatives_default(f::MathMGGA, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, τ::NTuple{2, Real}) = (_derivatives_at(f, k, ρ, σ, τ), false)

# --- the Laplacian: point layer and array layer -----------------------------------------------------------

@generated function _outputs_laplacian(::Val{K}, ::Val{nρ}, ::Val{nσ}, ::Val{nl}, ::Val{nτ}, d::NTuple{L}) where {K, nρ, nσ, nl, nτ, L}
    return CodeGen._outputs_laplacian(K, nρ, nσ, nl, nτ, L)
end
@generated function _laplacian_merge(::Val{K}, a::Tuple, b::Tuple) where {K}
    return CodeGen._laplacian_merge(K)
end

# The derivatives d in the M variables of a series in those of all inputs (`CodeGen._expanded`).
@generated function _math_expanded(::Val{K}, ::Val{sources}, ::Val{M}, d::NTuple{L}) where {K, sources, M, L}
    return CodeGen._expanded(K, sources, M, L)
end
# On 128-bit vectors the restricted loop leaves out, from order 2 on, the derivatives by a τ that the formula does not have, which are
# zero: `_stored_outputs` are the others, `_zero_outputs` these. The polarized loops and those of order 1 are not faster without them,
# and with AVX-512 the restricted ones are up to 6 % slower.
@generated _without_tau(r::NamedTuple{names}) where {names} = CodeGen._without_tau(names)
@generated _only_tau(r::NamedTuple{names}) where {names} = CodeGen._only_tau(names)
@inline _stored_outputs(f, ::Val{K}, ρ, r::NamedTuple) where {K} = _fills_tau(f, Val(K), ρ) ? _without_tau(r) : r
_zero_outputs(f, k::Val, ρ, r::NamedTuple) = _fills_tau(f, k, ρ) ? _only_tau(r) : (;)
_fills_tau(f, k::Val, ρ) = false
_fills_tau(f::MathLaplacian, ::Val{K}, ::Vector) where {K} = _VECTOR_BITS <= 128 && K >= 2 && _math_uses_tau(f) === Val(false)
# A τ that the formula does not take is no variable of the series: at order 2 that leaves 10 of 15 coefficients restricted
# and 36 of 55 polarized. Its derivatives are zero.
@inline _math_with_tau(::Val{true}, ::Val, d) = d
@inline _math_with_tau(::Val{false}, k::Val, d) = _math_expanded(k, Val(((1, 1), (2, 1), (3, 1), (0, 1))), Val(3), d)
@inline _math_with_taus(::Val{true}, ::Val, d) = d
@inline _math_with_taus(::Val{false}, k::Val, d) = _math_expanded(k, Val(((1, 1), (2, 1), (3, 1), (4, 1), (5, 1), (6, 1), (7, 1), (0, 1), (0, 1))), Val(7), d)
@inline _math_tau_entries(::Val{true}, v) = (v[8], v[9])
@inline _math_tau_entries(::Val{false}, v) = nothing

@inline function _derivatives_at(f::MathLaplacian, ::Val{K}, ρ::Real, σ::Real, l::Real, τ::Real) where {K}
    R = _result_type(f, ρ, σ, l, τ)
    x = map(v -> convert(R, v), _math_present((ρ, σ, l, _math_formula_tau(f, τ))))
    s = _math_seeds_at(Val(K), _math_seeds(f, _math_inputs(f, x)...))
    d = derivatives(_energy_density(f, _math_inputs(f, _seed(Val(K), x, s))...), _inverse_scales(f, s))
    return _outputs_laplacian(Val(K), Val(1), Val(1), Val(1), Val(1), _math_cut_all(_math_with_tau(_math_uses_tau(f), Val(K), d), _math_cutoff(f, x[1])))
end
@inline function _derivatives_at(f::MathLaplacian, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, l::NTuple{2, Real}, τ::NTuple{2, Real})
    R = _result_type(f, ρ, σ, l, τ)
    r, g, t = _mgga_point(R, ρ, σ, _given_tau(f, τ))
    return _math_derivatives(_math_shape(f), f, k, r, g, (convert(R, l[1]), convert(R, l[2])), t)
end
@inline function _math_derivatives(::_ChannelSum, f::MathLaplacian, ::Val{K}, r, g, l, t) where {K}
    u = _math_formula_tau(f, t)
    s = _math_seeds_at(Val(K), _math_seeds(f, r, g, l, u))
    ta, tb = _math_uses_tau(f) === Val(true) ? ((s[8],), (s[9],)) : ((), ())
    a = _math_channel_derivatives(f, Val(K), _math_present((r[1], g[1], l[1], _math_entry(u, Val(1)))), (s[1], s[3], s[6], ta...))
    b = _math_channel_derivatives(f, Val(K), _math_present((r[2], g[3], l[2], _math_entry(u, Val(2)))), (s[2], s[5], s[7], tb...))
    a, b = _math_with_tau(_math_uses_tau(f), Val(K), a), _math_with_tau(_math_uses_tau(f), Val(K), b)
    return _outputs_laplacian(Val(K), Val(2), Val(3), Val(2), Val(2), _math_cut_all(_laplacian_merge(Val(K), a, b), _math_cutoff(f, r)))
end
@inline function _math_derivatives(::Any, f::MathLaplacian, ::Val{K}, r, g, l, t) where {K}
    u = _math_formula_tau(f, t)
    s = _math_seeds_at(Val(K), _math_seeds(f, r, g, l, u))
    v = _seed(Val(K), (r..., g..., l..., (isnothing(u) ? () : u)...), s)
    e = _energy_density(f, (v[1], v[2]), (v[3], v[4], v[5]), (v[6], v[7]), _math_tau_entries(_math_uses_tau(f), v))
    d = _math_with_taus(_math_uses_tau(f), Val(K), derivatives(e, _inverse_scales(f, s)))
    return _outputs_laplacian(Val(K), Val(2), Val(3), Val(2), Val(2), _math_cut_all(d, _math_cutoff(f, r)))
end
# A function of n_α, n_β, the total σ and the total ∇²n, without τ.
@inline function _math_derivatives(::_ReducedTotal, f::MathLaplacian, ::Val{K}, r, g, l, t) where {K}
    p = _math_polarized(f.thresholds, f.tau_threshold, r, g, l, nothing)
    sa, sb, n = _math_density_seeds(f, r)
    m = _seed_minimum(typeof(n))
    s = _math_seeds_at(Val(K), (sa, sb, _math_sigma_seed(p.sigma, n, m), _math_lapl_seed(p.lapl, n, m)))
    v = _seed(Val(K), (p.a.n, p.b.n, p.sigma, p.lapl), s)
    e = _math_total(f, _math_reduced(f.thresholds, v[1], v[2], v[3], nothing, v[4]), nothing, nothing)
    c = derivatives(_wb97_caller_density(e, r[1] + r[2], p.n), _inverse_scales(f, s))
    d = _math_expanded(Val(K), Val(((1, 1), (2, 1), (3, 1), (3, 2), (3, 1), (4, 1), (4, 1), (0, 1), (0, 1))), Val(4), c)
    return _outputs_laplacian(Val(K), Val(2), Val(3), Val(2), Val(2), _math_cut_all(d, _math_cutoff(f, r)))
end

# Two sums over the channels whose loops are faster without two operations that change nothing there: the cut by the total density,
# below n_thr only where both channels are cut, and the rule for equal channels, which are evaluated by the same operations and give
# equal bits. Most others are slower without the cut (Apple M-series).
const _CHANNELS_ALONE = Union{MathLaplacian{:rlda_x}, MathLaplacian{:mk00_x}}
@inline _math_cutoff(::_CHANNELS_ALONE, ::Tuple) = false
@inline function _evaluate_unrounded(f::_CHANNELS_ALONE, k::Val, x::Vararg{Tuple, N}) where {N}
    R = _result_type(f, x...)
    return _derivatives_at(_functional_in(f, R, _evaluation_type(f, R, k)), k, x...)
end
@inline _mirror_ties(r::NamedTuple, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, l::NTuple{2, Real}, τ::NTuple{2, Real}) =
    _mirror_entries(r, isequal(ρ[1], ρ[2]) & isequal(σ[1], σ[3]) & isequal(l[1], l[2]) & isequal(τ[1], τ[2]))

# The input checks of a meta-GGA, and a finite Laplacian; τ is checked where the formula has it (`_given_tau`).
@inline _laplacian_ok(l::Real) = isfinite(l)
@inline _laplacian_ok(l::Tuple) = isfinite(l[1]) & isfinite(l[2])
function _check_inputs(f::AbstractLaplacianMGGA, ::Val{K}, ρ::Real, σ::Real, l::Real, τ::Real) where {K}
    _check_nonnegative(ρ, :ρ)
    _check_nonnegative(σ, :σ)
    _check_finite(l, :lapl)
    _check_nonnegative(_given_tau(f, τ), :τ)
    return _check_laplacian_density(Val(K), convert(_domain_type(f, (ρ, σ, l, τ)), ρ))
end
function _check_inputs(f::AbstractLaplacianMGGA, ::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, l::NTuple{2, Real}, τ::NTuple{2, Real}) where {K}
    _check_nonnegative(ρ[1], :ρα)
    _check_nonnegative(ρ[2], :ρβ)
    _check_nonnegative(σ[1], :σαα)
    _check_finite(σ[2], :σαβ)
    _check_nonnegative(σ[3], :σββ)
    _check_finite(l[1], :lα)
    _check_finite(l[2], :lβ)
    t = _given_tau(f, τ)
    _check_nonnegative(t[1], :τα)
    _check_nonnegative(t[2], :τβ)
    _check_sigma_ab(σ)
    return _check_laplacian_density(Val(K), _total_density(_domain_type(f, (ρ..., σ..., l..., τ...)), ρ))
end
_check_inputs(::AbstractLaplacianMGGA, ::Val, x::Vararg{Any, N}) where {N} = _throw_input("xc: this functional takes (ρ, σ, lapl, τ)")
function _check_sigma_ab(σ::NTuple{3, Real})
    _sigma_ab_bounded(σ) || _throw_input(lazy"xc: σαβ = $(σ[2]) exceeds √(σαα·σββ) for σαα = $(σ[1]), σββ = $(σ[3])")
    return nothing
end
# The bound of `_check_inputs` on a polarized σαβ.
@inline function _sigma_ab_bounded(σ::NTuple{3, Real})
    S = float(promote_type(typeof(σ[1]), typeof(σ[2]), typeof(σ[3])))
    aa, ab, bb = convert(S, σ[1]), convert(S, σ[2]), convert(S, σ[3])
    return !(abs(ab) > sqrt(abs(aa)) * sqrt(abs(bb)) * (1 + 8 * eps(S)))
end
function _check_laplacian_density(::Val{K}, n::R) where {K, R}
    m = _gga_density_max(R, Val(K))
    n > m && _throw_input(lazy"xc: total density n = $n exceeds $m, the largest a meta-GGA accepts at order $K in $R")
    return nothing
end
@inline function _inputs_ok(f::AbstractLaplacianMGGA, ::Val{K}, ρ::Real, σ::Real, l::Real, τ::Real) where {K}
    R = _domain_type(f, (ρ, σ, l, τ))
    return _nonnegative_ok(ρ) & _nonnegative_ok(σ) & _laplacian_ok(l) & _nonnegative_ok(_given_tau(f, τ)) & !(convert(R, ρ) > _gga_density_max(R, Val(K)))
end
@inline function _inputs_ok(f::AbstractLaplacianMGGA, ::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, l::NTuple{2, Real}, τ::NTuple{2, Real}) where {K}
    R = _domain_type(f, (ρ..., σ..., l..., τ...))
    t = _given_tau(f, τ)
    signs = _nonnegative_ok(ρ[1]) & _nonnegative_ok(ρ[2]) & _nonnegative_ok(σ[1]) & isfinite(σ[2]) & _nonnegative_ok(σ[3]) &
        _laplacian_ok(l) & _nonnegative_ok(t[1]) & _nonnegative_ok(t[2])
    return signs & _sigma_ab_bounded(σ) & !(_total_density(R, ρ) > _gga_density_max(R, Val(K)))
end

# The keys of a meta-GGA, the first with the limit of `_gga_density_max`; the excess decides τ, the Laplacian and the bound on a
# polarized σαβ (`_sigma_ab_sure`). Where `_laplacian_in_key` holds the second key decides τ and the absolute value of the
# Laplacian, which floatmax(R) limits like σ: that takes fewer comparisons, and is faster for these formulas at orders 0 and 1 (Apple
# M-series and AVX-512) and slower for some others.
_laplacian_in_key(::AbstractLaplacianMGGA, ::Val) = false
_laplacian_in_key(::Union{MathLaplacian{:rlda_x}, MathLaplacian{:mk00_x}, MathLaplacian{:cs_c}}, ::Union{Val{0}, Val{1}}) = true
# The functionals whose loop at order 2 tests σαβ by `_sigma_ab_in_range`.
_sigma_ab_by_range(::Union{MathGGA{:pbeint_x}, MathGGA{:lgap_k}, MathGGA{:dk_k}, MathGGA{:ernzerhof_k}}, ::Val{2}) = true
@inline function _inputs_excess(f::AbstractLaplacianMGGA, k::Val, ρ::Base.IEEEFloat, σ::Base.IEEEFloat, l::Base.IEEEFloat, τ::Base.IEEEFloat)
    R = _domain_type(f, (ρ, σ, l, τ))
    return _excess(_laplacian_in_key(f, k) || _laplacian_ok(convert(R, l)) & _nonnegative_ok(_given_tau(f, convert(R, τ))))
end
@inline function _inputs_excess(
        f::AbstractLaplacianMGGA, k::Val, ρ::NTuple{2, Base.IEEEFloat}, σ::NTuple{3, Base.IEEEFloat}, l::NTuple{2, Base.IEEEFloat}, τ::NTuple{2, Base.IEEEFloat}
    )
    R = _domain_type(f, (ρ..., σ..., l..., τ...))
    S = float(promote_type(typeof(σ[1]), typeof(σ[2]), typeof(σ[3])))
    aa, ab, bb = convert(S, σ[1]), convert(S, σ[2]), convert(S, σ[3])
    t = _given_tau(f, (convert(R, τ[1]), convert(R, τ[2])))
    given = _laplacian_in_key(f, k) || _laplacian_ok((convert(R, l[1]), convert(R, l[2]))) & _nonnegative_ok(t[1]) & _nonnegative_ok(t[2])
    return _excess(_sigma_ab_sure(_evaluation_type(f, S, k), aa, ab, bb) & given)
end
@inline function _inputs_key(f::AbstractLaplacianMGGA, k::Val, ρ::Base.IEEEFloat, σ::Base.IEEEFloat, l::Base.IEEEFloat, τ::Base.IEEEFloat)
    R = _domain_type(f, (ρ, σ, l, τ))
    key = _ubits(convert(R, σ))
    _laplacian_in_key(f, k) || return (_ubits(convert(R, ρ)), key)
    return (_ubits(convert(R, ρ)), max(key, _ubits(abs(convert(R, l))), _ubits(_given_tau(f, convert(R, τ)))))
end
@inline function _inputs_key(
        f::AbstractLaplacianMGGA, k::Val, ρ::NTuple{2, Base.IEEEFloat}, σ::NTuple{3, Base.IEEEFloat}, l::NTuple{2, Base.IEEEFloat}, τ::NTuple{2, Base.IEEEFloat}
    )
    R = _domain_type(f, (ρ..., σ..., l..., τ...))
    a, b = convert(R, ρ[1]), convert(R, ρ[2])
    aa, ab, bb = convert(R, σ[1]), convert(R, σ[2]), convert(R, σ[3])
    density, key = max(_ubits(a), _ubits(b), _ubits(a + b)), max(_ubits(aa), _ubits(abs(ab)), _ubits(bb))
    _laplacian_in_key(f, k) || return (density, key)
    t = _given_tau(f, (convert(R, τ[1]), convert(R, τ[2])))
    return (density, max(key, _ubits(abs(convert(R, l[1]))), _ubits(abs(convert(R, l[2]))), _ubits(t[1]), _ubits(t[2])))
end
@inline _inputs_key_limit(f::AbstractLaplacianMGGA, ::Val{K}, ρ::Base.IEEEFloat, σ::Base.IEEEFloat, l::Base.IEEEFloat, τ::Base.IEEEFloat) where {K} =
    (R = _domain_type(f, (ρ, σ, l, τ)); (_ubits(_gga_density_max(R, Val(K))), _ubits(floatmax(R))))
@inline _inputs_key_limit(
    f::AbstractLaplacianMGGA, ::Val{K}, ρ::NTuple{2, Base.IEEEFloat}, σ::NTuple{3, Base.IEEEFloat}, l::NTuple{2, Base.IEEEFloat}, τ::NTuple{2, Base.IEEEFloat}
) where {K} = (R = _domain_type(f, (ρ..., σ..., l..., τ...)); (_ubits(_gga_density_max(R, Val(K))), _ubits(floatmax(R))))

"""
    xc_derivatives(f::AbstractLaplacianMGGA, Val(k), ρ, σ, lapl, τ)

The energy per volume `e` of a functional that takes the Laplacian and all its partial derivatives up to order
`k`, as a `NamedTuple` whose fields are those of a meta-GGA with `lapl` between `sigma` and `tau`. Polarized,
lapl = (∇²ρα, ∇²ρβ). Invalid inputs throw an `ArgumentError`.
"""
function xc_derivatives(f::AbstractLaplacianMGGA, k::Val, x::Vararg{Any, N}) where {N}
    _check_inputs(f, k, x...)
    return _xc_derivatives_unchecked(f, k, x...)
end
@inline _xc_derivatives_unchecked(f::AbstractLaplacianMGGA, k::Val, x::Vararg{Any, N}) where {N} = _evaluate(f, k, x...)

@inline _inputs(ρ::AbstractVector, σ::AbstractVector, l::AbstractVector, τ::AbstractVector, j) = (ρ[j], σ[j], l[j], τ[j])
@inline _inputs(ρ::AbstractMatrix, σ::AbstractMatrix, l::AbstractMatrix, τ::AbstractMatrix, j) =
    (_point(ρ, j, Val(2)), _point(σ, j, Val(3)), _point(l, j, Val(2)), _point(τ, j, Val(2)))
_point_input_types(ρ, σ, l, τ) = (_point_input_types(ρ, σ)..., _point_input_type(l, Val(2)), _point_input_type(τ, Val(2)))
function _check_axes(ρ::AbstractVector, σ::AbstractVector, l::AbstractVector, τ::AbstractVector)
    _check_axes(ρ, σ, τ)
    axes(ρ) == axes(l) || _throw_axes(lazy"xc: ρ and lapl must have the same axes: $(axes(ρ)) vs $(axes(l))")
    return nothing
end
function _check_axes(ρ::AbstractMatrix, σ::AbstractMatrix, l::AbstractMatrix, τ::AbstractMatrix)
    _check_axes(ρ, σ, τ)
    size(l, 1) == 2 || _throw_axes(lazy"xc: a polarized lapl has two rows (α, β), got $(size(l, 1))")
    axes(ρ, 2) == axes(l, 2) || _throw_axes(lazy"xc: ρ and lapl must have the same points: $(axes(ρ, 2)) vs $(axes(l, 2))")
    return nothing
end
_check_axes(ρ::AbstractArray, σ::AbstractArray, l::AbstractArray, τ::AbstractArray) =
    _throw_axes("xc: ρ, σ, lapl and τ must all be vectors (restricted) or all be matrices (polarized)")

"""
    xc_evaluate!(out, f::AbstractLaplacianMGGA, Val(k), ρ, σ, lapl, τ)

`xc_evaluate!` of a functional that takes the Laplacian: lapl has the shape of τ. Outputs, axes and errors are
those of the other functionals; the arrays are read and written one point at a time.
"""
function xc_evaluate!(out::NamedTuple, f::AbstractLaplacianMGGA, k::Val, ρ::AbstractArray, σ::AbstractArray, l::AbstractArray, τ::AbstractArray)
    _check_axes(ρ, σ, l, τ)
    _check_out(out, _point_type(f, k, ρ, σ, l, τ), ρ)
    _check_views_in_bounds(out, ρ, σ, l, τ)
    _check_no_overlap(_fields(out), (ρ, σ, l, τ))
    _inputs_pass(_laplacian_points!(out, f, k, ρ, σ, l, τ)) || _all_inputs_ok(f, k, ρ, σ, l, τ) || _throw_invalid(f, k, ρ, σ, l, τ)
    return out
end
# Returns the input test of all points and its limit, as `_evaluate_points!`. Here a point that fails is evaluated at ones.
@noinline function _laplacian_points!(out::NamedTuple, f, k::Val, ρ::AbstractArray, σ::AbstractArray, l::AbstractArray, τ::AbstractArray)
    R, fe = _loop_functional(f, k, ρ, σ, l, τ)
    ok = true
    for j in _points(ρ)
        x = _inputs(ρ, σ, l, τ, j)
        okj = _inputs_ok(f, k, x...)
        _store_all!(out, _outputs_in(R, _xc_derivatives_unchecked(fe, k, _valid_inputs(okj, x)...)), j)
        ok &= okj
    end
    return UInt32(!ok), UInt32(0)
end

# The same for arrays, through raw pointers and with the merged test, so that the loop vectorizes (`_point_loop_dense!`). The arrays
# of `_zero_outputs` are filled, and the loop stores the others.
@noinline function _laplacian_points!(
        all::NamedTuple{names, <:Tuple{Vararg{Matrix{<:Base.IEEEFloat}}}}, f, k::Val, ρ::Array{<:Base.IEEEFloat},
        σ::Array{<:Base.IEEEFloat}, l::Array{<:Base.IEEEFloat}, τ::Array{<:Base.IEEEFloat}
    ) where {names}
    x = (ρ, σ, l, τ)
    out = _stored_outputs(f, k, ρ, all)
    foreach(a -> fill!(a, 0), _zero_outputs(f, k, ρ, all))
    R, fe = _loop_functional(f, k, x...)
    z = _zero_inputs(x)
    U = _merged_type(_inputs_excess(f, k, z...), _inputs_key(f, k, z...))
    limits = _merged_limits(U, _inputs_key_limit(f, k, z...))
    test = zero(U)
    GC.@preserve out ρ σ l τ begin
        po = _pointers(_fields(out))
        px = map(pointer, x)
        if ρ isa Vector && length(out) > _direct_outputs(f) && length(ρ) >= _BUFFER_FROM && _same_page_offset(po)
            test = _buffered_points!(po, px, x, R, f, fe, k, size(ρ, 1), limits, Val(length(out)))
        else
            @interleave _interleave_count(fe, k, ρ) @simd ivdep for j in Base.OneTo(size(ρ, ndims(ρ)))
                xj = _dense_inputs(px, x, j)
                _store_all_dense!(fe, po, _stored_outputs(f, k, ρ, _outputs_in(R, _xc_derivatives_unchecked(fe, k, xj...))), j)
                test = max(test, _merged_test(_inputs_excess(f, k, xj...), _inputs_key(f, k, xj...), limits))
            end
        end
    end
    return test, limits[1]
end

# Large arrays all start at the same offset in a memory page, and storing one point to many of them is slow: measured, the 15
# outputs of a short formula at order 2 take 15.8 ns per point there and 7.9 ns in arrays that start at different offsets, while
# up to 10 outputs lose at most 1.5 % (Apple M-series), those of lp90_xc 13 %. So where more outputs share the offset, the points are evaluated into a buffer
# on the stack, 128 at a time, where the outputs lie one behind the other, and each output is copied to its array in one run. Below
# 1024 points the direct loop is as fast or faster; the buffer, about 100 ns per call, stays out of its frame.
_direct_outputs(f) = 10
_direct_outputs(::MathLaplacian{:lp90_xc}) = 9
const _BUFFER_FROM = 1024
const _BUFFERED_POINTS = 128
@inline _same_page_offset(po::Tuple) = all(p -> iszero((UInt(p) ⊻ UInt(po[1])) & 0x0fff), po)
@noinline function _buffered_points!(po::NTuple{L, Ptr}, px::Tuple, x::Tuple, ::Type{R}, f, fe, k::Val, n::Int, limits::NTuple{2, Unsigned}, ::Val{L}) where {R, L}
    return _buffered_points!(po, px, x, R, f, fe, k, n, limits, Ref{NTuple{L * _BUFFERED_POINTS, R}}())
end
@inline function _buffered_points!(po::NTuple{L, Ptr}, px::Tuple, x::Tuple, ::Type{R}, f, fe, k::Val, n::Int, limits::NTuple{2, U}, buffer::Ref) where {R, L, U <: Unsigned}
    test = zero(U)
    GC.@preserve buffer begin
        p = Ptr{R}(Base.unsafe_convert(Ptr{eltype(buffer)}, buffer))
        pb = ntuple(c -> p + (c - 1) * _BUFFERED_POINTS * sizeof(R), Val(L))
        for a in 0:_BUFFERED_POINTS:(n - 1)
            l = min(_BUFFERED_POINTS, n - a)
            @interleave _interleave_count(fe, k, x[1]) @simd ivdep for i in Base.OneTo(l)
                xj = _dense_inputs(px, x, a + i)
                _store_all_dense!(fe, pb, _stored_outputs(f, k, x[1], _outputs_in(R, _xc_derivatives_unchecked(fe, k, xj...))), i)
                test = max(test, _merged_test(_inputs_excess(f, k, xj...), _inputs_key(f, k, xj...), limits))
            end
            foreach((d, s) -> _copy_points!(d, s, a, l), po, pb)
        end
    end
    return test
end
@inline function _copy_points!(d::Ptr, s::Ptr, a::Int, l::Int)
    @simd ivdep for i in Base.OneTo(l)
        unsafe_store!(d, unsafe_load(s, i), a + i)
    end
    return nothing
end

# --- potentials without an energy ---------------------------------------------------------------------------

"""
    xc_potential(f::MathPotential, ρ[, σ[, lapl, τ]])

The potential v = "∂E/∂n" of a functional that is defined by its potential: restricted a number, polarized the
tuple (v_α, v_β). The inputs are those of `xc_derivatives` as far as the formula takes them; a missing one
or an invalid one throws an `ArgumentError`. The potential is zero below the density threshold. No energy and no derivative of the
potential is given.
"""
function xc_potential(f::MathPotential, ρ::Union{Real, NTuple{2, Real}}, σ = nothing, l = nothing, τ = nothing)
    _check_potential_inputs(_math_potential_inputs(f), σ, l, τ)
    foreach(x -> _check_nonnegative(x, :ρ), ρ)
    needs = _math_potential_inputs(f)
    needs[1] && _check_potential_sigma(σ)
    needs[2] && foreach(x -> _check_finite(x, :lapl), l)
    needs[3] && foreach(x -> _check_nonnegative(x, :τ), τ)
    x = _potential_used(needs, (ρ, σ, l, τ))
    return _potential_value(f, promote_type(_number_type(f), map(_input_type, x)...), x...)
end

"""
    xc_potential!(v, f::MathPotential, ρ[, σ[, lapl, τ]]) -> v

[`xc_potential`](@ref) at every point of arrays, into `v`, with the axes of `vrho` in [`xc_evaluate!`](@ref): `v` is a matrix with a
column for each point, of one row, or of two (α, β) for a polarized `ρ`. The inputs are exactly those that the potential takes, laid
out as those of `xc_evaluate!`. For `Array`s of IEEE floats nothing is allocated and the points are evaluated in vector registers.

Axes that do not match throw a `DimensionMismatch`; an invalid input, another number of inputs and an output that shares memory with
an input throw an `ArgumentError`, and `v` is then unspecified.
"""
function xc_potential!(v::AbstractMatrix, f::MathPotential, ρ::AbstractArray, x::Vararg{AbstractArray, M}) where {M}
    _check_potential_arrays(f, M + 1)
    _check_axes(ρ, x...)
    _check_field(:v, v, ρ isa AbstractVector ? eltype(v) : NTuple{2, eltype(v)}, ρ, _points(ρ))
    _check_views_in_bounds(v, ρ, x...)
    _check_no_overlap((v,), (ρ, x...))
    _potential_points!(v, f, ρ, x...) || _potential_points_checked!(v, f, ρ, x...)
    return v
end
# The number of arrays of (ρ, σ, lapl, τ) that a potential takes.
_potential_arrays(f::MathPotential) = (needs = _math_potential_inputs(f); needs[2] | needs[3] ? 4 : needs[1] ? 2 : 1)
_check_potential_arrays(f::MathPotential, n::Int) =
    n == _potential_arrays(f) || _throw_input(lazy"xc: xc_potential!: the potential takes the first $(_potential_arrays(f)) of ρ, σ, lapl, τ; got $n arrays")
# One point after the other, by the call that throws at an invalid point.
@noinline function _potential_points_checked!(v::AbstractMatrix, f, x::Vararg{AbstractArray, N}) where {N}
    for j in _points(x[1])
        _store!(v, xc_potential(f, _inputs(x..., j)...), j)
    end
    return nothing
end
# The vectorized loop, through raw pointers as `_point_loop_dense!`. Returns whether every point is valid; where one is not, or
# holds a negative zero, the caller goes over the points again.
@inline _potential_points!(v::AbstractMatrix, f, x::Vararg{AbstractArray, N}) where {N} = false
@noinline function _potential_points!(v::Matrix{<:Base.IEEEFloat}, f, x::Vararg{Array{<:Base.IEEEFloat}, N}) where {N}
    R = promote_type(_number_type(f), map(eltype, x)...)
    D = promote_type(map(eltype, x)...)
    limit = _ubits(floatmax(D))
    test = zero(limit)
    GC.@preserve v x begin
        p, px = pointer(v), map(pointer, x)
        @interleave _interleave_count(f, Val(0), x[1]) @simd ivdep for j in Base.OneTo(size(x[1], ndims(x[1])))
            xj = _dense_inputs(px, x, j)
            _store_dense!(p, _potential_value(f, R, xj...), j)
            test = max(test, _potential_key(D, xj...))
        end
    end
    return test <= limit
end
# The inputs of a point as unsigned integers, the largest of them: at most that of floatmax(D) where all are valid, larger for a
# negative number, an infinity and a NaN.
@inline _potential_key(::Type{D}, ρ) where {D} = _largest_bits(_input_in(D, ρ))
@inline _potential_key(::Type{D}, ρ, σ) where {D} = max(_potential_key(D, ρ), _sigma_bits(_input_in(D, σ)))
@inline _potential_key(::Type{D}, ρ, σ, l, τ) where {D} = max(_potential_key(D, ρ, σ), _largest_bits(map(abs, _input_in(D, l))), _largest_bits(_input_in(D, τ)))
@inline _largest_bits(x::Real) = _ubits(x)
@inline _largest_bits(x::NTuple{2, Real}) = max(_ubits(x[1]), _ubits(x[2]))
@inline _sigma_bits(σ::Real) = _ubits(σ)
@inline function _sigma_bits(σ::NTuple{3, Real})
    b = max(_ubits(σ[1]), _ubits(abs(σ[2])), _ubits(σ[3]))
    return ifelse(_sigma_ab_sure(σ...), b, typemax(b))
end

# The value at one point in R, evaluated in the number type of the parameters where that is the wider one (`_parameter_type`).
@inline function _potential_value(f, ::Type{R}, x::Vararg{Any, N}) where {R, N}
    E = R === Float32 ? _potential_type(f) : R
    return _input_in(R, _math_potential_at(f, map(y -> _input_in(E, y), x)..., ntuple(_ -> nothing, Val(4 - N))...))
end
# The inputs the formula takes, of those given.
@inline _potential_used(needs::NTuple{3, Bool}, x::Tuple) = needs[2] | needs[3] ? x : needs[1] ? (x[1], x[2]) : (x[1],)
@inline _number_type(::MathPotential{name, T}) where {name, T} = T
@inline _potential_type(::MathPotential{name, T, P}) where {name, T, P} = P
@inline _input_in(::Type{R}, x::Real) where {R} = convert(R, x)
@inline _input_in(::Type{R}, x::Tuple) where {R} = map(v -> convert(R, v), x)
# Whether the potential takes σ, the Laplacian and τ: one method per math file.
function _math_potential_inputs end
function _check_potential_inputs(needs::NTuple{3, Bool}, σ, l, τ)
    (needs[1] & isnothing(σ)) | (needs[2] & isnothing(l)) | (needs[3] & isnothing(τ)) && _throw_potential_inputs()
    return nothing
end
@noinline _throw_potential_inputs() = _throw_input("xc: xc_potential: the potential takes more inputs (ρ, σ, lapl, τ)")
_check_potential_sigma(σ::Real) = _check_nonnegative(σ, :σ)
function _check_potential_sigma(σ::NTuple{3, Real})
    _check_nonnegative(σ[1], :σαα)
    _check_finite(σ[2], :σαβ)
    _check_nonnegative(σ[3], :σββ)
    return _check_sigma_ab(σ)
end
@inline function _math_potential_at(f, ρ::Real, σ, l, τ)
    p = _math_restricted(f.thresholds, f.tau_threshold, ρ, σ, l, τ)
    return _math_uncut(_math_potential_of(f, p, p.a), p.a.cut)
end
@inline function _math_potential_at(f, ρ::Tuple, σ, l, τ)
    p = _math_polarized(f.thresholds, f.tau_threshold, ρ, σ, l, τ)
    return (_math_uncut(_math_potential_of(f, p, p.a), p.a.cut), _math_uncut(_math_potential_of(f, p, p.b), p.b.cut))
end
# A potential of the channel's inputs has a method of `_math_potential` for a channel; one of the total inputs,
# the same for both spins, has a method of `_math_potential_of`.
@inline _math_potential_of(f, p, s) = _math_potential(f, s)

# --- the functions of the format ------------------------------------------------------------------------------

# The number type in which a function with the argument x is evaluated.
@inline _math_type(x) = typeof(value(x))
# x^(p/q) of a parameter.
@inline _math_low_power(x::R, p::Int, q::Int) where {R} = x^(convert(R, p) / q)

@inline _math_lt(a, b) = value(a) < value(b)
@inline _math_le(a, b) = value(a) <= value(b)
@inline _math_eq(a, b) = value(a) == value(b)
# f() where c holds, else g(), of which one is evaluated: `z` is a zero that gives both the same type.
@inline function _math_branch(c::Bool, f::F, g::G, z) where {F, G}
    return c ? f() + z : g() + z
end
# a where c holds, else b, in the common type of both: both are evaluated.
@inline function _math_select(c::Bool, a, b)
    x, y = promote(a, b)
    return ifelse(c, x, y)
end
@inline _math_max(a, b) = _math_select(value(a) >= value(b), a, b)
# A limit of a formula that its derivatives need only from order M on (`from` of a hint): below that order the comparison is false
# and the variable is not held, so that the expansion is not evaluated.
@inline _math_order(::Real) = 0
@inline _math_order(::Taylor{N, K}) where {N, K} = K
@inline _math_lt_from(::Val{M}, a, b) where {M} = _math_order(a) >= M && _math_lt(a, b)
@inline _math_max_from(::Val{M}, a, b) where {M} = _math_order(a) >= M ? _math_max(a, b) : a
@inline _math_min(a, b) = _math_select(value(a) <= value(b), a, b)
# A series at a constant bound up to rounding keeps its derivatives: τ_W/τ is 1 up to rounding in every density of one
# electron, and the bound would otherwise set the derivatives to zero at some of these points.
@inline _math_min(a::Taylor, b::AbstractFloat) =
    _math_select(value(a) <= b + 8 * eps(typeof(b)) * abs(b), _series_with_value(a, min(value(a), b)), b)
@inline _math_min(a::Taylor, b::Integer) = _math_min(a, convert(typeof(value(a)), b))
@inline _math_abs(a) = ifelse(value(a) < 0, -a, a)

# exp and expm1 on every argument: the fast functions inside their domain |x| ≤ D, 0 and −1 with every derivative
# zero below it, and the value at D, above 1e304 in Float64, beyond it.
@inline function _math_exp(x)
    D = _seed_exp_bound(typeof(value(x)))
    y = fast_exp(_series_with_value(x, clamp(value(x), -D, D)))
    return ifelse(value(x) < -D, zero(y), y)
end
@inline function _math_expm1(x)
    D = _seed_exp_bound(typeof(value(x)))
    y = fast_expm1(_series_with_value(x, clamp(value(x), -D, D)))
    return ifelse(value(x) < -D, zero(y) - 1, y)
end

# log, log1p, tanh and cbrt on every finite argument without a call, which would keep a loop over points from
# vectorizing: Base's value at the end of the domain (−∞) and at 0, NaN beyond it, where Base throws. The series
# take their value from the numbers, and their coefficients are those of Base's, not finite where those are not.
@inline function _math_log(x::R) where {R <: Real}
    small = x < floatmin(R)
    y = fast_log(ifelse(small, x * convert(R, 2)^54, x)) - ifelse(small, 54 * log(convert(R, 2)), zero(R))
    return ifelse(x > 0, y, ifelse(iszero(x), convert(R, -Inf), convert(R, NaN)))
end
@inline _math_log(x::Taylor) = _series_with_value(fast_log(x), _math_log(value(x)))
@inline _math_log1p(x::R) where {R <: Real} = ifelse(x > -1, fast_log1p(x), ifelse(x == -1, convert(R, -Inf), convert(R, NaN)))
@inline _math_log1p(x::Taylor) = _series_with_value(fast_log1p(x), _math_log1p(value(x)))

# --- erf and erfc without a loop ----------------------------------------------------------------------------------

# c[1] + Σ c[k + 1]·T_k(t) by Clenshaw's scheme: b_k = c_k + 2t·b_{k+1} − b_{k+2}, and the sum is
# c_0 + t·b_1 − b_2. Unrolled over the tuple, with no loop. The tuple has at most 32 entries: beyond that `Base.tail`
# is not inferred. The sums take `_fma`, one rounding in every form of the code: `muladd` leaves it to the compiler whether to fuse, and a loop
# over points and a call at one point then round differently.
@inline _math_chebyshev_tail(y, c::Tuple{}) = (zero(y), zero(y))
@inline function _math_chebyshev_tail(y, c::Tuple)
    b1, b2 = _math_chebyshev_tail(y, Base.tail(c))
    return (PureTaylor._fma(y, b1, c[1] - b2), b1)
end
@inline function _math_chebyshev_sum(t, c::NTuple{N, Any}) where {N}
    b1, b2 = _math_chebyshev_tail(2 * t, Base.tail(c))
    return PureTaylor._fma(t, b1, c[1] - b2)
end
# The same at a series t, a function of one variable: the scheme runs on the coefficients in y = 2t about the value of y, where a
# term costs one product per order, and the result is composed into the variables of t once.
@inline function _math_chebyshev_sum(t::Taylor{N, K, M, T}, c::NTuple{L, T}) where {N, K, M, T <: Union{Float32, Float64}, L}
    y = 2 * t
    b1, b2 = _math_chebyshev_series(value(y), Base.tail(c), Val(K + 1))
    s = ntuple(@inline(i -> isone(i) ? PureTaylor._fma(value(t), b1[1], c[1] - b2[1]) : PureTaylor._fma(value(t), b1[i], b1[i - 1] / 2 - b2[i])), Val(K + 1))
    return compose(y, s, one(T))
end
@inline _math_chebyshev_series(y::T, c::Tuple{}, ::Val{D}) where {T, D} = (ntuple(@inline(i -> zero(T)), Val(D)), ntuple(@inline(i -> zero(T)), Val(D)))
@inline function _math_chebyshev_series(y::T, c::Tuple, d::Val{D}) where {T, D}
    b1, b2 = _math_chebyshev_series(y, Base.tail(c), d)
    return (ntuple(@inline(i -> isone(i) ? PureTaylor._fma(y, b1[1], c[1] - b2[1]) : PureTaylor._fma(y, b1[i], b1[i - 1] - b2[i])), d), b1)
end

# The coefficients c_0/2, c_1, …, c_{N−1} of a function g on [−1, 1] from its values at the N zeros of T_N, in the
# precision of BigFloat.
function _chebyshev_fit(g::G, N::Int) where {G}
    v = BigFloat[g(cospi(BigFloat(2 * j - 1) / (2 * N))) for j in 1:N]
    return BigFloat[(isone(k) ? 1 : 2) * sum(v[j] * cospi(BigFloat((k - 1) * (2 * j - 1)) / (2 * N)) for j in 1:N) / N for k in 1:N]
end
# The same as a tuple of numbers of type T. The caller sets the precision: with `setprecision` inside, the function would make
# dynamic calls.
function _chebyshev_table(::Type{T}, g::G, ::Val{N}) where {T, G, N}
    c = _chebyshev_fit(g, N)
    return ntuple(i -> T(c[i]), Val(N))
end

# erfc(x) = t·exp(−x² + g(2t − 1)) for x ≥ 0, with t = 2/(2 + x) in (0, 1]: g is smooth on the whole interval, up to
# t = 0, where erfc(x)·exp(x²)/t tends to 1/(2√π). One Chebyshev series then serves every x ≥ 0. erf(x)/x is a series
# in x² on [0, 1], at x² = (τ + 1)/2.
const _ERFC_64, _ERFC_32, _ERF_64, _ERF_32 = setprecision(BigFloat, 256) do
    shape = τ -> log(PureTaylor.erfcx(2 * (1 - τ) / (1 + τ)) * 2 / (1 + τ))
    ratio = τ -> PureTaylor.erf(sqrt((τ + 1) / 2)) / sqrt((τ + 1) / 2)
    (_chebyshev_table(Float64, shape, Val(30)), _chebyshev_table(Float32, shape, Val(14)), _chebyshev_table(Float64, ratio, Val(16)), _chebyshev_table(Float32, ratio, Val(9)))
end
@inline _erfc_table(::Type{Float64}) = _ERFC_64
@inline _erfc_table(::Type{Float32}) = _ERFC_32
@inline _erf_table(::Type{Float64}) = _ERF_64
@inline _erf_table(::Type{Float32}) = _ERF_32
# Beyond this x, erfc(x) is below half the smallest number of the type and rounds to 0.
@inline _erfc_end(::Type{Float64}) = 27.3
@inline _erfc_end(::Type{Float32}) = 10.1f0

# erfc(a) for 0 ≤ a ≤ `_erfc_end`. x² enters as its rounded value and the rest of the product, so that its rounding
# error, which the exponential would multiply by x², does not reach the result. exp(−x²) is the square of exp(−x²/2),
# which stays in the range of `_math_exp` down to the smallest numbers.
@inline function _erfc_positive(a::R) where {R <: Union{Float32, Float64}}
    t = 2 / (2 + a)
    g = _math_chebyshev_sum(2 * t - 1, _erfc_table(R))
    hi = a * a
    lo = fma(a, a, -hi)
    e = _math_exp(-hi / 2)
    return (t * fast_exp(g - lo) * e) * e
end
# erfc and erf of Float64 and Float32 on every argument, without a loop and without a branch. Other numbers take
# PureTaylor's; a series takes its value from the numbers.
@inline function _math_erfc(x::R) where {R <: Union{Float32, Float64}}
    p = _erfc_positive(min(abs(x), _erfc_end(R)))
    return ifelse(x < 0, 2 - p, p)
end
@inline function _math_erf(x::R) where {R <: Union{Float32, Float64}}
    a = min(abs(x), _erfc_end(R))
    small = x * _math_chebyshev_sum(2 * min(a * a, one(R)) - 1, _erf_table(R))
    return ifelse(a < 1, small, copysign(1 - _erfc_positive(a), x))
end
@inline _math_erfc(x::Real) = PureTaylor.erfc(x)
@inline _math_erf(x::Real) = PureTaylor.erf(x)
# The series of v + s·erf at a: the derivative s·(2/√π)·exp(−x²) has the coefficients u_k with k·u_k = −2(x·u_{k−1} + u_{k−2}).
# The exponential is `_math_exp`, so that the series has no branch either; x² enters as its rounded value and the rest.
@inline function _math_gauss_series(a::Taylor{N, K, M, T}, v::T, s::T) where {N, K, M, T <: Union{Float32, Float64}}
    x = value(a)
    hi = x * x
    e = _math_exp(-hi / 2)
    g = s * 2 * (1 - fma(x, x, -hi)) / sqrt(convert(T, π)) * e * e
    u = PureTaylor._recurrence((w, k) -> (w[2], -2 * (x * w[2] + w[1]) / T(k)), (zero(T), g), Val(K))
    return PureTaylor.compose(a, ntuple(i -> isone(i) ? v : u[i - 1][2] / T(i - 1), Val(K + 1)), one(T))
end
@inline _math_gauss_series(a::Taylor, v, s) = PureTaylor._gauss_antiderivative(a, v, s)
@inline _math_erfc(a::Taylor{N, K, M, T}) where {N, K, M, T} = _math_gauss_series(a, _math_erfc(value(a)), -one(T))
@inline _math_erf(a::Taylor{N, K, M, T}) where {N, K, M, T} = _math_gauss_series(a, _math_erf(value(a)), one(T))
@inline function _math_cbrt(x::R) where {R <: Real}
    m = floatmin(R)
    return ifelse(iszero(x), x, copysign(fast_cbrt(max(abs(x), m)), x))
end
@inline _math_cbrt(x::Taylor) = power_series(x, one(value(x)) / 3, _math_cbrt(value(x)))
# tanh(−|x|) = e/(e + 2) with e = expm1(−2|x|): no term cancels, and the slope keeps its digits where |tanh| is near 1.
@inline function _math_tanh(x)
    negative = value(x) < 0
    e = _math_expm1(2 * ifelse(negative, x, -x))
    y = fast_div(e, e + 2)
    return ifelse(negative, y, -y)
end

# v^(P/Q) of a positive normal number v, from square and cube roots where Q divides 12.
@inline _math_root_part(v, ::Val{1}) = v
@inline _math_root_part(v, ::Val{2}) = fast_sqrt(v)
@inline _math_root_part(v, ::Val{3}) = fast_cbrt(v)
@inline _math_root_part(v, ::Val{4}) = fast_sqrt(fast_sqrt(v))
@inline _math_root_part(v, ::Val{6}) = fast_sqrt(fast_cbrt(v))
@inline _math_root_part(v, ::Val{8}) = fast_sqrt(fast_sqrt(fast_sqrt(v)))
@inline _math_root_part(v, ::Val{12}) = fast_sqrt(fast_sqrt(fast_cbrt(v)))
@inline _math_root_part(v, ::Val{16}) = fast_sqrt(_math_root_part(v, Val(8)))
@inline _math_root_part(v, ::Val{32}) = fast_sqrt(_math_root_part(v, Val(16)))
@inline _math_root_part(v, ::Val{Q}) where {Q} = _math_exp(fast_log(v) / Q)
# v^P, P ≥ 1, by squarings: Base's integer power is an out-of-line call that keeps a loop over points from
# vectorizing (as `_pow8`).
@inline _math_product(v, ::Val{1}) = v
@inline function _math_product(v, ::Val{P}) where {P}
    w = _math_product(v, Val(P ÷ 2))
    return isodd(P) ? (w * w) * v : w * w
end
@inline function _math_rational_power(v, ::Val{P}, q::Val) where {P}
    # Not `abs(P)`: for the CPU backend of KernelAbstractions it is a builtin call, which inference does not evaluate in a type.
    w = _math_product(_math_root_part(v, q), Val(P < 0 ? -P : P))
    return P < 0 ? inv(w) : w
end
# x^P, P > 3: `^` of a number is the out-of-line call, that of a series is a power series.
# x^0 is `true`, which a product drops.
@inline _math_ipow(x::Real, ::Val{0}) = true
@inline _math_ipow(x::Taylor, ::Val{0}) = true
@inline _math_ipow(x::Taylor, ::Val{1}) = x
@inline _math_ipow(x::Real, p::Val) = _math_product(x, p)
@inline _math_ipow(x::Taylor, p::Val) = Base.literal_pow(^, x, p)
# A whole negative power from the inverse, which a quotient by the same v shares. Without `abs`, as above.
@inline _math_rational_power(v, ::Val{P}, ::Val{1}) where {P} = _math_product(P < 0 ? fast_inv(v) : v, Val(P < 0 ? -P : P))
# The powers of n^(1/3) all from r = v^(−1/3), which the powers of one point share: v^(−8/3) = r⁸, v^(5/3) = v²·r.
@inline function _math_rational_power(v, ::Val{P}, ::Val{3}) where {P}
    r = fast_invcbrt(v)
    P < 0 && return _math_product(r, Val(-P))
    k = cld(P, 3)
    return _math_product(v, Val(k)) * _math_product(r, Val(3 * k - P))
end
# x^(P/Q) of a positive x, as one power series for a `Taylor` (see `_pow43`).
@inline _math_rpow(x::Real, p::Val, q::Val) = _math_rational_power(x, p, q)
@inline _math_rpow(x::Taylor, p::Val{P}, q::Val{Q}) where {P, Q} =
    power_series(x, convert(typeof(value(x)), P) / Q, _math_rational_power(value(x), p, q))
# x^(P/Q) of an x ≥ 0 that may be zero, P > 0: zero with every derivative zero at x = 0 for P ≥ Q, where the
# derivatives up to order P/Q are zero and the higher ones do not exist; the singular series for P < Q; NaN for
# x < 0.
@inline function _math_rpow0(x, p::Val{P}, q::Val{Q}) where {P, Q}
    zero_ = iszero(value(x))
    y = _math_rpow(ifelse(zero_ & (P >= Q), one(x), x), p, q)
    return ifelse(value(x) < 0, y * convert(typeof(value(x)), NaN), ifelse(zero_ & (P >= Q), zero(y), y))
end
# x^b of a positive x with a number or series b.
@inline _math_pow(x, b) = _math_exp(b * fast_log(x))
@inline _math_pow(x::Taylor, b::AbstractFloat) = power_series(x, b, _math_pow(value(x), b))
@inline _math_pow(x::Taylor, b::Integer) = _math_pow(x, convert(typeof(value(x)), b))
# x^b of an x ≥ 0 that may be zero, b ≥ 0: 0^0 = 1, and 0 with every derivative zero otherwise; NaN for x < 0.
@inline function _math_pow0(x, b)
    zero_ = iszero(value(x))
    y = _math_pow(ifelse(zero_, one(x), x), b)
    at0 = zero(y) + ifelse(iszero(value(b)), 1, 0)
    return ifelse(value(x) < 0, y * convert(typeof(value(x)), NaN), ifelse(zero_, at0, y))
end
# x^k for an integer k ≥ 0 known only at run time; x^0 = 1.
@inline function _math_ipow(x, k::Int)
    y = one(x)
    for _ in 1:k
        y = y * x
    end
    return y
end

# g(x), a value or a tuple of values, of a function g of one variable: g is evaluated on the series of one variable at
# the value of x and each result composed into the variables of x once, so that an operation of g costs a product of
# univariate series. A series of at most one variable is given to g as it is.
@inline _math_through(g::G, x::Real) where {G} = @inline g(x)
@inline function _math_through(g::G, x::Taylor{N, K, M}) where {G, N, K, M}
    count_ones(M) <= 1 && return @inline g(x)
    return _math_composed(x, @inline g(variable(Val(1), Val(K), Val(1), value(x))))
end
# The same for a function of ζ, which takes the fields of a `MathZeta`.
@inline _math_through(g::G, z::MathZeta) where {G} = _math_through_zeta(g, z, z.zeta)
@inline _math_through_zeta(g::G, z::MathZeta, ::Real) where {G} = @inline g(z)
@inline function _math_through_zeta(g::G, z::MathZeta, x::Taylor{N, K, M}) where {G, N, K, M}
    count_ones(M) <= 1 && return @inline g(z)
    u = variable(Val(1), Val(K), Val(1), value(x))
    p, m = _zeta_factors(u, value(z.up), value(z.um))
    ε = z.threshold
    return _math_composed(x, @inline g(MathZeta(u, p, m, _math_zeta_floor(p, ε), _math_zeta_floor(m, ε), ε)))
end
@inline _math_composed(x::Taylor, y::Taylor) = compose(x, y.c, one(value(x)))
@inline _math_composed(x::Taylor, y::Real) = y
@inline _math_composed(x::Taylor, y::Tuple{}) = ()
@inline _math_composed(x::Taylor, y::Tuple) = (_math_composed(x, y[1]), _math_composed(x, Base.tail(y))...)

# Polynomials and Legendre series over a tuple of coefficients, as functions of one variable.
@inline _math_poly(x, c::NTuple{N, Real}) where {N} = _math_through(@inline(u -> _m06_poly(c, u)), x)
@inline _math_poly2(x, y, c::NTuple{N, Tuple}) where {N} = _m06_poly(ntuple(@inline(i -> _math_poly(y, c[i])), Val(N)), x)
# Σ c_k P_k(x), k from 0 to N − 1, by Clenshaw's scheme (DLMF 3.11.15) on (k + 1)P_{k+1} = (2k + 1)x P_k − k P_{k−1} (DLMF
# 18.9.2): b_k = c_k + (2k + 1)/(k + 1)·x·b_{k+1} − (k + 1)/(k + 2)·b_{k+2}, and the sum is b_0. The factors are constants, and
# the scheme is unrolled over the tuple `c`, so that it holds no division and no loop, which would keep a loop over points from
# being vectorized. The c_k may be series.
@inline function _math_legendre_sum(x, c::NTuple{N, Any}) where {N}
    o = one(value(x))
    up = ntuple(@inline(k -> (2 * k - 1) * o / k), Val(N))
    down = ntuple(@inline(k -> k * o / (k + 1)), Val(N))
    return _math_clenshaw(x, c, up, down)[1]
end
@inline _math_clenshaw(x, c::Tuple{Any}, up, down) = (c[1] + zero(x), zero(x))
@inline function _math_clenshaw(x, c::Tuple, up, down)
    b1, b2 = _math_clenshaw(x, Base.tail(c), Base.tail(up), Base.tail(down))
    return (_math_add_product(c[1] - down[1] * b2, up[1] * x, b1), b1)
end
# a + x·y, in one rounding for numbers (`_fma`, not `muladd`, as in the Chebyshev sums).
@inline _math_add_product(a::AbstractFloat, x::AbstractFloat, y::AbstractFloat) = PureTaylor._fma(x, y, a)
@inline _math_add_product(a, x, y) = a + x * y
@inline _math_legendre(x, c::NTuple{N, Real}) where {N} = _math_through(@inline(u -> _math_legendre_sum(u, c)), x)
@inline _math_legendre2(x, y, c::NTuple{N, Tuple}) where {N} = _math_legendre_sum(x, ntuple(@inline(i -> _math_legendre(y, c[i])), Val(N)))

# Σ_k g(a_k, b_k, …) over tuples of one length.
# The terms are written out: an array of exponents is a tuple of `Val`s, each of its own type, and a term is a number or a series.
@generated function _math_sum(g::G, a::NTuple{N, Any}, rest::Vararg{NTuple{N, Any}, M}) where {G, N, M}
    return CodeGen._math_sum(N, M)
end

# --- implicit and integral quantities ---------------------------------------------------------------------------

# The zero in v of h(v, x...), between lo and hi, of which there is exactly one and a simple one. The value is
# found in plain arithmetic; the series follows from K steps v ← v − h(v, x...)/h_v with the derivative h_v at
# the value, each of which makes one more order right.
@inline function _math_root(h::H, lo, hi, x::Vararg{Any, M}) where {H, M}
    v0 = _math_root_value(h, float(value(lo)), float(value(hi)), map(value, x)...)
    return _math_root_series(h, v0, _math_zero(x...), x...)
end
@inline _math_zero() = false
@inline _math_zero(x) = zero(x)
@inline _math_zero(x, y::Vararg{Any, M}) where {M} = zero(x) + _math_zero(y...)
@inline _math_root_series(h::H, v0, ::Real, x::Vararg{Any, M}) where {H, M} = v0
@inline function _math_root_series(h::H, v0, z::Taylor{N, K}, x::Vararg{Any, M}) where {H, N, K, M}
    r = inv(_math_slope(h, v0, map(value, x)...)[2])
    v = z + v0
    for _ in 1:K
        v -= h(v, x...) * r
    end
    return v
end
# The value of x, with no derivative: for a quantity of which only the number enters, as the start of a root.
@inline _math_number(x) = value(x)

# The same zero from a start value v0, without a bracket and without a branch: S64 Newton steps in Float64 and
# S32 in Float32, counts for which every admissible start reaches the rounding of the zero. Any other number type
# goes on until a step changes nothing in its precision.
@inline function _math_newton(h::H, v0, s64::Val, s32::Val, x::Vararg{Any, M}) where {H, M}
    v = _math_newton_value(h, float(value(v0)), s64, s32, map(value, x)...)
    return _math_root_series(h, v, _math_zero(x...), x...)
end
@inline _math_newton_value(h::H, v::Float64, s64::Val, ::Val, x::Vararg{Any, M}) where {H, M} = _math_newton_steps(h, v, s64, x...)
@inline _math_newton_value(h::H, v::Float32, ::Val, s32::Val, x::Vararg{Any, M}) where {H, M} = _math_newton_steps(h, v, s32, x...)
function _math_newton_value(h::H, v::R, s64::Val, ::Val, x::Vararg{Any, M}) where {H, R, M}
    v = _math_newton_steps(h, v, s64, x...)
    for _ in 1:precision(R)
        w = _math_newton_steps(h, v, Val(1), x...)
        done = abs(w - v) <= 2 * eps(R) * abs(v)
        v = w
        done && return v
    end
    return v
end
@inline _math_newton_steps(h::H, v, ::Val{0}, x::Vararg{Any, M}) where {H, M} = v
@inline function _math_newton_steps(h::H, v, ::Val{S}, x::Vararg{Any, M}) where {H, S, M}
    hv, slope = _math_slope(h, v, x...)
    return _math_newton_steps(h, v - hv / slope, Val(S - 1), x...)
end
# h and its derivative in v at the number v.
@inline function _math_slope(h::H, v::R, x::Vararg{Any, M}) where {H, R, M}
    c = h(variable(Val(1), Val(1), Val(1), v), x...).c
    return c[1], c[2]
end

# Newton's method kept inside a bracket [a, b] that shrinks with every step, bisection where a step leaves it. An
# infinite bound is replaced by a point beyond the zero, found by doubling the distance. NaN where no sign change
# is found.
@noinline function _math_root_value(h::H, lo::R, hi::R, x::Vararg{Any, M}) where {H, R, M}
    a = isfinite(lo) ? lo : isfinite(hi) ? hi - 1 : -one(R)
    b = isfinite(hi) ? hi : a + 1
    ha, hb = h(a, x...), h(b, x...)
    for _ in 1:2000
        # A bound at which h is not a number has the sign opposite to the other's.
        sign(ha) == sign(hb) || break
        isfinite(lo) & isfinite(hi) && return convert(R, NaN)
        w = 2 * (b - a)
        isfinite(hi) || (b = a + w; hb = h(b, x...))
        isfinite(lo) || (a = b - w; ha = h(a, x...))
    end
    iszero(ha) && return a
    iszero(hb) && return b
    sb = isnan(hb) ? -sign(ha) : sign(hb)
    v = (a + b) / 2
    for _ in 1:(4 * precision(R))
        hv, slope = _math_slope(h, v, x...)
        iszero(hv) && return v
        sign(hv) == sb ? (b = v) : (a = v)
        w = v - hv / slope
        w = a < w < b ? w : (a + b) / 2
        done = abs(w - v) <= 2 * eps(R) * abs(v)
        v = w
        done && return v
    end
    return v
end

# ∫ g(v) dv from lo to hi by the trapezoidal rule in t after a substitution v(t) that takes the ends to t = ∓∞
# with a doubly exponential decay of dv/dt: v = lo + (hi − lo)/(1 + exp(−π·sinh t)) between finite ends,
# v = lo + exp((π/2)·sinh t) and v = sinh((π/2)·sinh t) for infinite ones. It converges fast for a g that is
# analytic between the ends, with integrable singularities at them. The ends may be series.
@inline _math_integral_step(::Type{R}) where {R} = 4 / convert(R, precision(R))
# exp(−(π/2)·sinh t) at the last point is exp(−(π/4)·p) for p bits of precision, below 2^(−p): the part of a
# half-infinite interval that is left out.
@inline _math_integral_range(::Type{R}) where {R} = asinh(convert(R, precision(R)) / 2)
@noinline function _math_integral(g::G, lo, hi) where {G}
    R = float(typeof(value(lo) + value(hi)))
    h = _math_integral_step(R)
    n = ceil(Int, _math_integral_range(R) / h)
    s = _math_integrand(g, lo, hi, zero(R))
    for k in 1:n
        s += _math_integrand(g, lo, hi, k * h) + _math_integrand(g, lo, hi, -k * h)
    end
    return s * h
end
# g(v(t))·v′(t).
@inline function _math_integrand(g::G, lo, hi, t::R) where {G, R}
    p = convert(R, π)
    if isfinite(value(lo)) & isfinite(value(hi))
        e = exp(-p * sinh(t))
        u = inv(1 + e)
        w = hi - lo
        return g(lo + w * u) * (w * ((p * cosh(t)) * (u * (e * u))))
    elseif isfinite(value(lo))
        e = exp(p / 2 * sinh(t))
        return g(lo + zero(hi) + e) * ((p / 2 * cosh(t)) * e)
    elseif isfinite(value(hi))
        e = exp(p / 2 * sinh(t))
        return g(zero(lo) + hi - e) * ((p / 2 * cosh(t)) * e)
    else
        q = p / 2 * sinh(t)
        return g(zero(lo) + zero(hi) + sinh(q)) * ((p / 2 * cosh(t)) * cosh(q))
    end
end

# --- polarized LDAs, block by block ----------------------------------------------------------------------

# In a block where both channels of every point lie above n_thr and below half of n_max, no threshold rule and no input
# test changes anything: the channels are not raised, nothing is cut off and every input is valid. One test per block
# finds this, and the points are then evaluated without the rules, to the same bits. In a short formula the rules take
# as many instructions as the formula. Above order 2 they are a small part, and the loop is not compiled twice.
# The rule for equal channels (`_mirror_ties`) does change outputs there and stays, for the fields `_tie_fields`.
const _INTERIOR_BLOCK = 1024

@inline function _interior_derivatives(f::MathLDA, ::Val{K}, ρ::NTuple{2, Real}) where {K}
    R = _result_type(f, ρ)
    x = (convert(R, ρ[1]), convert(R, ρ[2]))
    if _math_shape(f) === _DensityTotal()
        s = _math_seeds_at(Val(K), (x[1] + x[2],))
        e = _math_density_energy(f, _seed(Val(K), (x[1] + x[2],), s)[1])
        return _outputs(Val(K), Val(2), Val(0), _math_each_choice(derivatives(e, _inverse_scales(f, s))))
    end
    s = _seed_scales(f, Val(K), x)
    v = _seed(Val(K), x, s)
    e = _math_energy(f, _math_point(f.thresholds, map(n -> MathChannel(n, nothing, nothing, nothing, false), v)..., nothing))
    return _outputs(Val(K), Val(2), Val(0), derivatives(e, _inverse_scales(f, s)))
end

# Joint formulas whose second derivatives are bit-equal at equal channels without the rule.
const _EQUAL_SECOND_DERIVATIVES = Union{
    MathLDA{:epc17_c}, MathLDA{:epc17_2_c}, MathLDA{:epc18_1_c}, MathLDA{:epc18_2_c}, MathLDA{:ow_c}, MathLDA{:ow_lyp_c}, MathLDA{:rel_x},
}
# The fields whose mirrored entries can differ in their last bits at equal channels. In a sum over the channels and in a function of
# the total density both entries come from the same operations. In a joint formula the products of the series add the terms of a
# mixed coefficient in an order that is not mirror-symmetric, which reaches the second derivatives of most, and the first ones of
# three. A test compares the loop with the point call at equal channels for every polarized LDA.
_tie_fields(f::MathLDA, k::Val) = _tie_fields(_math_shape(f), f, k)
_tie_fields(::Any, ::MathLDA, ::Val) = Val(())
_tie_fields(::_JointTotal, ::MathLDA, ::Val{2}) = Val((:v2rho2,))
_tie_fields(::_JointTotal, ::Union{MathLDA{:pk09_c}, MathLDA{:pmgb06_c}, MathLDA{:pw_erf_c}}, ::Val{2}) = Val((:vrho, :v2rho2))
_tie_fields(::_JointTotal, ::MathLDA{:pk09_c}, ::Val{1}) = Val((:vrho,))
_tie_fields(::_JointTotal, ::_EQUAL_SECOND_DERIVATIVES, ::Val{2}) = Val(())

# Whether lo < x ≤ hi for the l numbers behind the first c at p.
@inline function _interior_block(p::Ptr, c::Int, l::Int, lo::S, hi::S) where {S}
    ok = true
    @simd for i in Base.OneTo(l)
        x = convert(S, unsafe_load(p, c + i))
        ok &= (lo < x) & (x <= hi)
    end
    return ok
end

@inline function _point_loop_dense!(out::NamedTuple, ::Type{R}, f::MathLDA, fe::MathLDA, k::Union{Val{0}, Val{1}, Val{2}}, fs::Tuple{}, ρ::Matrix{I}) where {R, I <: Base.IEEEFloat}
    n = size(ρ, 2)
    z = _zero_inputs((ρ,))
    U = _merged_type(_inputs_excess(f, k, z...), _inputs_key(f, k, z...))
    limits = _merged_limits(U, _inputs_key_limit(f, k, z...))
    test = zero(U)
    S = _result_type(fe, z[1])
    lo = convert(S, fe.thresholds.density)
    hi = convert(S, _lda_density_max(_domain_type(f, z[1]), k) / 2)
    GC.@preserve out ρ begin
        po = _pointers(_fields(out))
        px = (pointer(ρ),)
        for a in 0:_INTERIOR_BLOCK:(n - 1)
            l = min(_INTERIOR_BLOCK, n - a)
            if _interior_block(px[1], 2 * a, 2 * l, lo, hi)
                @interleave _interleave_count(fe, k, ρ) @simd ivdep for i in Base.OneTo(l)
                    x = _dense_inputs(px, (ρ,), a + i)
                    _store_all_dense!(fe, po, _mirror_fields(_outputs_in(R, _interior_derivatives(fe, k, x...)), _tie_fields(fe, k), x...), a + i)
                end
            else
                @interleave _interleave_count(fe, k, ρ) @simd ivdep for i in Base.OneTo(l)
                    x = _dense_inputs(px, (ρ,), a + i)
                    _store_all_dense!(fe, po, _outputs_in(R, _xc_derivatives_unchecked(fe, k, x...)), a + i)
                    test = max(test, _merged_test(_inputs_excess(f, k, x...), _inputs_key(f, k, x...), limits))
                end
            end
        end
    end
    return test, limits[1], UInt64(0)
end

# --- ksdt_xc at low temperature --------------------------------------------------------------------------

# With t = n^(−1/6), √rs ∝ t and θ ∝ T·t⁴, the restricted energy per volume of `ksdt_xc` is −(A + B·√rs + C·rs)/(rs·(1 + D·√rs + E·rs)) times n.
# Where θ is small, tanh(1/θ) and exp(−cP3/θ) are 1 and 0 to rounding. The energy, with numerator and denominator multiplied by the
# denominators of A, B, D and E, is then a quotient of two sums of polynomials in θ² with powers of t before them and one exponential,
# that of tanh(1/√θ). The array loop at orders 0 to 2 evaluates this short form, `:ksdt_short`, with one inverse cube root, one square
# root and one division, in each block of densities that lies wholly above `_ksdt_short_density`; every other block, every higher order
# and the point call use the formula of the math file.
const _KSDT = MathLDA{:ksdt_xc}
_math_shape(::MathLDA{:ksdt_short}) = _JointTotal()
kind(::MathLDA{:ksdt_short}) = :exchange_correlation

# The density above which 2/θ and cP3/θ exceed 60, where exp(−60)·60² < 10⁻²² is lost beside 1 up to second derivatives: about 10⁻¹¹ at
# the lowest temperature, that of T = 0.
function _ksdt_short_density(f::MathLDA{:ksdt_xc, T, P}) where {T, P}
    (; _q1, cP3) = f.params
    return sqrt(60 * _q1 / min(2, cP3))^3
end

# The coefficients of the product of polynomials with the coefficients a and b, that of the constant term first.
_poly_product(a::Tuple{T, Vararg{T, N}}, b::Tuple{T, Vararg{T, M}}) where {N, M, T} =
    ntuple(k -> sum(ntuple(i -> 1 <= k + 1 - i <= M + 1 ? a[i] * b[min(max(k + 1 - i, 1), M + 1)] : zero(T), Val(N + 1))), Val(N + M + 1))
_poly_product(a::Tuple, b::Tuple, c::Tuple, d::Tuple...) = _poly_product(_poly_product(a, b), c, d...)

# At n = n₀(1 + h) the term c_j·θ^(2j)·t^m is c_j·θ₀^(2j)·t₀^m·(1 + h)^(−(8j + m)/6). For each order in h up to K, the coefficients of
# the polynomial in θ₀² of Σ c_j·θ^(2j)·t^m.
function _ksdt_orders(c::Tuple{T, Vararg{T, N}}, m::Int, ::Val{K}) where {N, T, K}
    y = variable(Val(1), Val(K), Val(1), one(T))
    s = ntuple(j -> power_series(y, -convert(T, 8 * (j - 1) + m) / 6, one(T)).c, Val(N + 1))
    return ntuple(i -> ntuple(j -> c[j] * s[j][i], Val(N + 1)), Val(K + 1))
end
# The short form for derivatives up to order K. A = (a + θ³·u)/h, and with g the product of the denominators of B, D and E: b, d and e for
# g·√rs·B, g·√rs·D and g·rs·E.
function _ksdt_short(f::MathLDA{:ksdt_xc, T, P}, k::Val) where {T, P}
    (; _c10, _c7, a0, a2, a3, a4, aexch, h2, h4) = _math_constants(Val(:ksdt_xc), P)
    (; _q1, _q3, bP, bPd, cP1, dP, dPd, eP, ePd) = f.params
    q = (;
        a = _ksdt_orders(map(x -> aexch * x, (a0, a2, a4)), 0, k), u = _ksdt_orders((aexch * a3,), 12, k), h = _ksdt_orders((one(P), h2, h4), 0, k),
        b = _ksdt_orders(_poly_product(map(x -> _c7 * x, bP), dPd, ePd), 1, k), d = _ksdt_orders(_poly_product(map(x -> _c7 * x, dP), bPd, ePd), 1, k),
        e = _ksdt_orders(_poly_product(map(x -> _c7^2 * x, eP), bPd, dPd), 2, k), g = _ksdt_orders(_poly_product(bPd, dPd, ePd), 0, k),
        cP1, _q1, _q3, scale = -_c10,
    )
    return MathLDA{:ksdt_short, T, P}(q, (;), f.thresholds)
end

@inline _ksdt_poly(c::Tuple{Any}, w) = c[1]
@inline _ksdt_poly(c::Tuple, w) = muladd(_ksdt_poly(Base.tail(c), w), w, c[1])
@inline _ksdt_series(c::Tuple{T, Vararg{T, K}}) where {K, T} = Taylor{1, K, 1, T, K + 1}(c)
# The energy per volume at n₀(1 + h) over n₀^(4/3), as a series in h of the order of y = 1 + h.
@inline function _ksdt_short_energy(q::NamedTuple, n::T, r::T, y::Taylor) where {T}
    t = fast_sqrt(r)
    theta = q._q1 * (r * r)
    w = theta * theta
    theta3 = theta * w
    a, u, h, b, d, e, g = map(@inline(s -> map(@inline(x -> _ksdt_poly(x, w)), s)), (q.a, q.u, q.h, q.b, q.d, q.e, q.g))
    v = _math_exp((q._q3 * (n * (r * r))) * power_series(y, one(T) / 3, one(T))) # tanh(1/√θ) = (1 − v)/(1 + v)
    A, H, G = _ksdt_series(map(@inline((x, z) -> muladd(theta3, z, x)), a, u)), _ksdt_series(h), _ksdt_series(g)
    B, D, E = _ksdt_series(map(@inline(s -> t * s), b)), _ksdt_series(map(@inline(s -> t * s), d)), _ksdt_series(map(@inline(s -> r * s), e))
    C, F = q.cP1 * E, G + E
    top = (1 + v) * (A * G) + H * ((C + B) + v * (C - B))
    low = H * ((F + D) + v * (F - D))
    return power_series(y, 4 * one(T) / 3, one(T)) * fast_div(top, low)
end
@inline function _math_total(f::MathLDA{:ksdt_short}, p::_MathRestricted, _a, _b)
    n, r = value(p.n), fast_invcbrt(value(p.n))
    e = _ksdt_short_energy(f.params, n, r, _ksdt_unit(p.n))
    g = f.params.scale * (n * (r * r))
    return compose(p.n, (g * n * e.c[1], _ksdt_unscaled(Base.tail(e.c), g, r * r * r)...), one(n))
end
@inline _ksdt_unit(n::Taylor{N, K, M, T}) where {N, K, M, T} = variable(Val(1), Val(K), Val(1), one(T))
# The coefficients c of h, h², … times g, the k-th divided by n₀^(k − 1), i = 1/n₀.
@inline _ksdt_unscaled(c::Tuple{}, g, i) = ()
@inline _ksdt_unscaled(c::Tuple, g, i) = (g * c[1], _ksdt_unscaled(Base.tail(c), g * i, i)...)

# The largest input test of the l points behind point a.
@inline function _ksdt_block!(po::Tuple, ::Type{R}, f::_KSDT, fe::Union{_KSDT, MathLDA{:ksdt_short}}, k::Val, ρ::Vector, a::Int, l::Int, limits::Tuple{U, Vararg}) where {R, U}
    test, px = zero(U), (pointer(ρ),)
    @interleave _interleave_count(fe, k, ρ) @simd ivdep for i in Base.OneTo(l)
        x = _dense_inputs(px, (ρ,), a + i)
        _store_all_dense!(fe, po, _outputs_in(R, _xc_derivatives_unchecked(fe, k, x...)), a + i)
        test = max(test, _merged_test(_inputs_excess(f, k, x...), _inputs_key(f, k, x...), limits))
    end
    return test
end
@inline function _point_loop_dense!(out::NamedTuple, ::Type{R}, f::_KSDT, fe::_KSDT, k::Union{Val{0}, Val{1}, Val{2}}, fs::Tuple{}, ρ::Vector{I}) where {R, I <: Base.IEEEFloat}
    n = length(ρ)
    z = _zero_inputs((ρ,))
    U = _merged_type(_inputs_excess(f, k, z...), _inputs_key(f, k, z...))
    limits = _merged_limits(U, _inputs_key_limit(f, k, z...))
    test = zero(U)
    S = _result_type(fe, z[1])
    lo, short = convert(S, _ksdt_short_density(fe)), _ksdt_short(fe, k)
    GC.@preserve out ρ begin
        po = _pointers(_fields(out))
        for a in 0:_INTERIOR_BLOCK:(n - 1)
            l = min(_INTERIOR_BLOCK, n - a)
            t = _interior_block(pointer(ρ), a, l, lo, floatmax(S)) ? _ksdt_block!(po, R, f, short, k, ρ, a, l, limits) : _ksdt_block!(po, R, f, fe, k, ρ, a, l, limits)
            test = max(test, t)
        end
    end
    return test, limits[1], UInt64(0)
end
