# The functional interface. A concrete LDA or GGA `f` has a field `thresholds::Thresholds{T}` and
# the methods `_energy_density(f, ρ)` and `_cutoff(f, ρ)` (LDA) or `_energy_density(f, ρ, σ)` and
# `_cutoff(f, ρ, σ)` (GGA). `_energy_density` takes, restricted, `Taylor` numbers ρ and σ; polarized,
# tuples ρ = (ρα, ρβ) and σ = (σαα, σαβ, σββ) of them. It returns e, the energy per volume, as a
# `Taylor` over the same variables. It is evaluated at every point, including those `_cutoff`
# selects, so it must not throw for nonnegative inputs. A concrete meta-GGA has the methods
# `_energy_density(f, ρ, σ, τ)` and `_cutoff(f, ρ, σ, τ)`, with τ a number restricted and the tuple
# τ = (τα, τβ) polarized, and a field `tau_threshold`, in the value type of its thresholds, besides
# `thresholds`.

"""
    _energy_density(f, ρ[, σ])

The energy per volume e of the functional `f`, as a `Taylor` over the variables of its `Taylor`
inputs: restricted, the numbers ρ and σ; polarized, the tuples ρ = (ρα, ρβ) and
σ = (σαα, σαβ, σββ). Each concrete LDA or GGA defines a method.
"""
function _energy_density end

"""
    _cutoff(f, ρ[, σ])

Whether the PureXC rule of `f` makes the energy and every derivative zero at the plain input
values `ρ` and `σ`, given in the result type (restricted: numbers; polarized: tuples). At such a
point the result of `_energy_density` is discarded and every output is an exact zero. Each
concrete LDA or GGA defines a method.
"""
function _cutoff end

@inline _number_type(::AbstractFunctional{T}) where {T} = T

# `Vararg{Any, N}`, not `x...`: Julia compiles `x...` as one wide method, in which the `map` is
# a dynamic call that allocates.
@inline _result_type(f::AbstractFunctional, x::Vararg{Any, N}) where {N} = promote_type(_number_type(f), map(_input_type, x)...)
@inline _input_type(x::Real) = typeof(x)
@inline _input_type(x::Tuple) = promote_type(map(typeof, x)...)

# The variables x[i] + s[i]·u_i of a series to order K, in input order.
@generated function _seed(::Val{K}, x::NTuple{N}, s::NTuple{N}) where {K, N}
    return CodeGen._seed(K, N)
end

# The flat variable tuple regrouped as the functional's arguments.
@inline _group(::Val{1}, ::Val{0}, t) = (t[1],)
@inline _group(::Val{1}, ::Val{1}, t) = (t[1], t[2])
@inline _group(::Val{2}, ::Val{0}, t) = ((t[1], t[2]),)
@inline _group(::Val{2}, ::Val{3}, t) = ((t[1], t[2]), (t[3], t[4], t[5]))
@inline _group(::Val{1}, ::Val{1}, ::Val{1}, t) = (t[1], t[2], t[3])
@inline _group(::Val{2}, ::Val{3}, ::Val{2}, t) = ((t[1], t[2]), (t[3], t[4], t[5]), (t[6], t[7]))

# The output fields from the partial derivatives `d` in `PureTaylor.multi_indices` order, over
# `nρ` density variables followed by `nσ` σ variables. Order 0 is `e`; order j has one field per
# split a + b = j, a descending, named v[j]rho[a]sigma[b]. With one density variable each field is
# a scalar; with two it is a tuple over the density multisets of size a (outer loop) and the σ
# multisets of size b (inner loop), each in lexicographic order.
@generated function _outputs(::Val{K}, ::Val{nρ}, ::Val{nσ}, d::NTuple{L}) where {K, nρ, nσ, L}
    return CodeGen._outputs(K, nρ, nσ, L)
end

# The meta-GGA output fields, over `nρ` density, `nσ` σ and `nτ` τ variables. Order j has one field
# per split a + b + d = j over (rho, sigma, tau), in descending lexicographic order of (a, b, d),
# named v[j]rho[a]sigma[b]tau[d] with each exponent shown above 1. With two density variables a
# field is a tuple over the density multisets of size a, then the σ multisets of size b, then the τ
# multisets of size d (outer to inner), each in lexicographic order.
@generated function _outputs(::Val{K}, ::Val{nρ}, ::Val{nσ}, ::Val{nτ}, d::NTuple{L}) where {K, nρ, nσ, nτ, L}
    return CodeGen._outputs(K, nρ, nσ, nτ, L)
end

# The derivatives to order K at the input values x, seeded with the scales s, grouped as nρ density
# and nσ σ inputs, mapped to the output fields. The scale changes only the representation of the
# series, not the derivatives. To order 3 the evaluation is inlined into the caller; above it, it
# is one compiled method per functional, order and input types (`_derive_outlined`), which the
# functional alone, every XC holding it and every array loop share: the code of one high-order
# evaluation is large, and a copy inlined into each caller multiplies the compiled code.
@inline _derive(f, ::Val{K}, gρ::Val, gσ::Val, x::NTuple{N, Real}, s::NTuple{N, Real}) where {K, N} =
    K > 3 ? _derive_outlined(f, Val(K), gρ, gσ, x, s) : _derive_inlined(f, Val(K), gρ, gσ, x, s)

@noinline _derive_outlined(f, ::Val{K}, gρ::Val, gσ::Val, x::NTuple{N, Real}, s::NTuple{N, Real}) where {K, N} =
    _derive_inlined(f, Val(K), gρ, gσ, x, s)

@inline _derive_inlined(f, ::Val{K}, gρ::Val, gσ::Val, x::NTuple{N, Real}, s::NTuple{N, Real}) where {K, N} =
    _derived(f, Val(K), gρ, gσ, x, s, _energy_density(f, _group(gρ, gσ, _seed(Val(K), x, s))...))

# `_derive` at the default seeds `s`, with the energy density `_energy_density_default`: the
# outputs and the flag that `_energy_density_default` returns with the energy. Above order 3 it is
# one compiled method, as `_derive`.
@inline _derive_default(f, ::Val{K}, gρ::Val, gσ::Val, x::NTuple{N, Real}, s::NTuple{N, Real}) where {K, N} =
    K > 3 ? _derive_default_outlined(f, Val(K), gρ, gσ, x, s) : _derive_default_inlined(f, Val(K), gρ, gσ, x, s)

@noinline _derive_default_outlined(f, ::Val{K}, gρ::Val, gσ::Val, x::NTuple{N, Real}, s::NTuple{N, Real}) where {K, N} =
    _derive_default_inlined(f, Val(K), gρ, gσ, x, s)

@inline function _derive_default_inlined(f, ::Val{K}, gρ::Val, gσ::Val, x::NTuple{N, Real}, s::NTuple{N, Real}) where {K, N}
    e, raised = _energy_density_default(f, _group(gρ, gσ, _seed(Val(K), x, s))...)
    return _derived(f, Val(K), gρ, gσ, x, s, e), raised
end

# The reciprocals of the seed scales of f.
@inline _inverse_scales(f, s::Tuple) = map(inv, s)

# The output fields of `_derive` from the energy density `e`, a series seeded at the scales `s`.
@inline function _derived(f, ::Val{K}, gρ::Val, gσ::Val, x::NTuple{N, Real}, s::NTuple{N, Real}, e) where {K, N}
    d = derivatives(e, _inverse_scales(f, s))
    cut = _cutoff(f, _group(gρ, gσ, x)...)
    return _outputs(Val(K), gρ, gσ, ntuple(i -> ifelse(cut, zero(d[i]), d[i]), Val(length(d))))
end

# `_derive`, `_derive_default` and `_derived` of a meta-GGA, with the inputs grouped as nρ density,
# nσ σ and nτ τ inputs.
@inline _derive(f, ::Val{K}, gρ::Val, gσ::Val, gτ::Val, x::NTuple{N, Real}, s::NTuple{N, Real}) where {K, N} =
    K > 3 ? _derive_outlined(f, Val(K), gρ, gσ, gτ, x, s) : _derive_inlined(f, Val(K), gρ, gσ, gτ, x, s)

@noinline _derive_outlined(f, ::Val{K}, gρ::Val, gσ::Val, gτ::Val, x::NTuple{N, Real}, s::NTuple{N, Real}) where {K, N} =
    _derive_inlined(f, Val(K), gρ, gσ, gτ, x, s)

@inline _derive_inlined(f, ::Val{K}, gρ::Val, gσ::Val, gτ::Val, x::NTuple{N, Real}, s::NTuple{N, Real}) where {K, N} =
    _derived(f, Val(K), gρ, gσ, gτ, x, s, _energy_density(f, _group(gρ, gσ, gτ, _seed(Val(K), x, s))...))

@inline _derive_default(f, ::Val{K}, gρ::Val, gσ::Val, gτ::Val, x::NTuple{N, Real}, s::NTuple{N, Real}) where {K, N} =
    K > 3 ? _derive_default_outlined(f, Val(K), gρ, gσ, gτ, x, s) : _derive_default_inlined(f, Val(K), gρ, gσ, gτ, x, s)

@noinline _derive_default_outlined(f, ::Val{K}, gρ::Val, gσ::Val, gτ::Val, x::NTuple{N, Real}, s::NTuple{N, Real}) where {K, N} =
    _derive_default_inlined(f, Val(K), gρ, gσ, gτ, x, s)

@inline function _derive_default_inlined(f, ::Val{K}, gρ::Val, gσ::Val, gτ::Val, x::NTuple{N, Real}, s::NTuple{N, Real}) where {K, N}
    e, raised = _energy_density_default(f, _group(gρ, gσ, gτ, _seed(Val(K), x, s))...)
    return _derived(f, Val(K), gρ, gσ, gτ, x, s, e), raised
end

@inline function _derived(f, ::Val{K}, gρ::Val, gσ::Val, gτ::Val, x::NTuple{N, Real}, s::NTuple{N, Real}, e) where {K, N}
    d = derivatives(e, _inverse_scales(f, s))
    cut = _cutoff(f, _group(gρ, gσ, gτ, x)...)
    return _outputs(Val(K), gρ, gσ, gτ, ntuple(i -> ifelse(cut, zero(d[i]), d[i]), Val(length(d))))
end

# The smallest seed scale m = floatmin(R): a scale is positive and normal, so 1/s is finite.
# `derivatives` multiplies the coefficients by the factors j/s in turn, so s^k itself need not be
# representable.
@inline _seed_minimum(::Type{R}) where {R} = floatmin(R)

# L = 2^(p+2)·floatmin(R), p the significand bits of R: the smallest size a normalized coefficient
# on the path of an output is kept at by the seeds of `_coefficients_low` and `_raised_seed`.
@inline _coefficient_floor(::Type{R}) where {R} = ldexp(floatmin(R), precision(R) + 2)

# For a positive normal x of an IEEE type T, from the bits of x: the exponent e, 2^e ≤ x < 2^(e + 1),
# as a T (`_exponent2`), and 2^e (`_pow2_floor`). `_pow2(j)`: 2^j for an integral j of the type T,
# with j raised or lowered to the normal range [1 − b, b], b the exponent bias. Free of branches and
# calls, for the tests `_seeds_raised`.
@inline _exponent2(x::T) where {T <: Base.IEEEFloat} =
    convert(T, Int(reinterpret(Base.uinttype(T), x) >> Base.significand_bits(T)) - Base.exponent_bias(T))
@inline _pow2_floor(x::T) where {T <: Base.IEEEFloat} = reinterpret(T, reinterpret(Base.uinttype(T), x) & Base.exponent_mask(T))
@inline function _pow2(j::T) where {T <: Base.IEEEFloat}
    b = Base.exponent_bias(T)
    k = unsafe_trunc(Base.uinttype(T), clamp(j, convert(T, 1 - b), convert(T, b)) + b)
    return reinterpret(T, k << Base.significand_bits(T))
end

# The bound D of the argument of `fast_exp` (|x| ≤ D), 700 in Float64 and 85 in Float32; Base's
# `exp`, which the other types use, has no such bound.
@inline _seed_exp_bound(::Type{R}) where {R} = R === Float64 ? 700.0 : R === Float32 ? 85.0f0 : convert(R, Inf)

# A factor of size w that varies with a variable at the value x as (x + s·u)^(−a), a > 0, seeded
# at the scale s, has the normalized coefficients w·|C(−a, k)|·r^k, r = s/x, with
# |C(−a, k)| = Π_{j=1..k} (j − 1 + a)/j. `_coefficients_low` is whether one of orders 1 to K is
# below L (`_coefficient_floor`); false at K = 0. The logarithm of the coefficient is concave in
# k, so its smallest value over 1 ≤ k ≤ K is at k = 1 or k = K, and those two decide.
@inline function _coefficients_low(::Val{K}, a::R, r::R, w::R, L::R) where {K, R}
    K == 0 && return false
    c = one(R)
    t = w
    for k in 1:K
        c *= (k - 1 + a) / k
        t *= r
    end
    return (w * a * r < L) | (t * c < L)
end

# The smallest seed scale, at least s, at which the coefficients of `_coefficients_low` of orders 1
# to K are all at least L: x·max_k (L/(w·|C(−a, k)|))^(1/k), with lw = log w (w itself may be
# below the smallest subnormal), and at most hi and H = floatmax(R)/2^(p+2), the largest size a
# seed, the first-order coefficient of its variable, is given.
@inline function _raised_seed(::Val{K}, a::R, x::R, lw::R, s::R, hi::R) where {K, R}
    D = _seed_exp_bound(R)
    ll = fast_log(_coefficient_floor(R)) - lw
    g = s
    c = one(R)
    for k in 1:K
        c *= (k - 1 + a) / k
        g = max(g, x * fast_exp(clamp((ll - fast_log(c)) / k, -D, D)))
    end
    return max(s, min(g, hi, ldexp(floatmax(R), -(precision(R) + 2))))
end

# x^8 as three squarings: Base's integer power is an out-of-line call that keeps a loop over points
# from vectorizing.
@inline function _pow8(x)
    x2 = x * x
    x4 = x2 * x2
    return x4 * x4
end

# The natural size of a σ component at total density n: 4(3π²)^(2/3)·n^(8/3), the σ at which the
# reduced gradient is 1. The density is raised to floatmin so that fast_cbrt stays in its domain.
@inline _sigma_size(n::R) where {R <: Real} = 4 * _cbrt_3pi2(R)^2 * _pow8(fast_cbrt(max(n, floatmin(R))))

# The seed scale of a density x evaluated as itself: max(|x|, n_thr, m).
@inline _density_seed(f::AbstractFunctional, x::R, m::R) where {R} = max(abs(x), convert(R, f.thresholds.density), m)

# The seed scale of a σ component x at total density n: max(|x|, r, m), with r = `_sigma_size(n)`;
# |x| covers a negative σαβ.
@inline _sigma_seed(x::R, n::R, m::R) where {R} = max(abs(x), _sigma_size(n), m)

# The natural size of τ at total density n: τ_unif = (3/10)(3π²)^(2/3)·n^(5/3), the τ of the uniform
# electron gas. The density is raised to floatmin so that fast_cbrt stays in its domain.
@inline function _tau_size(n::R) where {R <: Real}
    c = fast_cbrt(max(n, floatmin(R)))
    c2 = c * c
    return 3 * _cbrt_3pi2(R)^2 / 10 * (c2 * c2 * c)
end

# The seed scale of τ = τα + τβ at total density n: max(|τ|, `_tau_size(n)`, m). Polarized, τα and
# τβ share it, so that a functional of τα + τβ has equal series coefficients in the two.
@inline _tau_seed(x::R, n::R, m::R) where {R} = max(abs(x), _tau_size(n), m)

"""
    _tau_threshold(f)

The τ threshold of the meta-GGA `f`, in the value type of its thresholds (its number type, or the
coefficient type of a `Taylor` number type): the field `tau_threshold`.
"""
@inline _tau_threshold(f::AbstractMGGA) = f.tau_threshold

"""
    _seed_scales(f, Val(K), ρ[, σ])

The seed scales of the inputs of `f` at derivative order `K`, one per input in input order:
restricted, a tuple for (ρ[, σ]); polarized, for (ρα, ρβ[, σαα, σαβ, σββ]). The inputs are given
in the result type R, and m = `_seed_minimum(R)` = floatmin(R). Every scale is at least m, so
1/s is finite.

The default suits a functional that is a sum of per-channel powers of the densities: each density
x has the scale max(|x|, n_thr, m), the value at which it is evaluated, and each σ component x has
max(|x|, r, m), with r = 4(3π²)^(2/3)·n^(8/3) at the total density n. A functional of the total
density and ζ defines a method that seeds each density at the total of the raised channels. A
meta-GGA, `_seed_scales(f, Val(K), ρ, σ, τ)`, appends one scale for τ (polarized, the same scale for
τα and τβ): max(|τα + τβ|, τ_unif, m), with τ_unif = (3/10)(3π²)^(2/3)·n^(5/3).
"""
@inline function _seed_scales(f::AbstractLDA, ::Val{K}, ρ::Real) where {K}
    return (_density_seed(f, ρ, _seed_minimum(typeof(ρ))),)
end

@inline function _seed_scales(f::AbstractLDA, ::Val{K}, ρ::NTuple{2, R}) where {K, R}
    m = _seed_minimum(R)
    return (_density_seed(f, ρ[1], m), _density_seed(f, ρ[2], m))
end

@inline function _seed_scales(f::AbstractGGA, ::Val{K}, ρ::R, σ::R) where {K, R}
    m = _seed_minimum(R)
    return (_density_seed(f, ρ, m), _sigma_seed(σ, ρ, m))
end

@inline function _seed_scales(f::AbstractGGA, ::Val{K}, ρ::NTuple{2, R}, σ::NTuple{3, R}) where {K, R}
    m = _seed_minimum(R)
    n = ρ[1] + ρ[2]
    return (
        _density_seed(f, ρ[1], m), _density_seed(f, ρ[2], m),
        _sigma_seed(σ[1], n, m), _sigma_seed(σ[2], n, m), _sigma_seed(σ[3], n, m),
    )
end

# A meta-GGA: the densities and σ components as for a GGA, and τ (polarized: τα and τβ alike) at
# `_tau_seed` of the total τ and the total density.
@inline function _seed_scales(f::AbstractMGGA, ::Val{K}, ρ::R, σ::R, τ::R) where {K, R}
    m = _seed_minimum(R)
    return (_density_seed(f, ρ, m), _sigma_seed(σ, ρ, m), _tau_seed(τ, ρ, m))
end

@inline function _seed_scales(f::AbstractMGGA, ::Val{K}, ρ::NTuple{2, R}, σ::NTuple{3, R}, τ::NTuple{2, R}) where {K, R}
    m = _seed_minimum(R)
    n = ρ[1] + ρ[2]
    t = _tau_seed(τ[1] + τ[2], n, m)
    return (
        _density_seed(f, ρ[1], m), _density_seed(f, ρ[2], m),
        _sigma_seed(σ[1], n, m), _sigma_seed(σ[2], n, m), _sigma_seed(σ[3], n, m),
        t, t,
    )
end

"""
    _xc_derivatives_unchecked(f, Val(k), ρ[, σ])

`xc_derivatives` without the input check. The outputs are in the result type R; they are
evaluated in `_evaluation_type(f, R, Val(k))`.
"""
@inline _xc_derivatives_unchecked(f::AbstractLDA, k::Val, ρ::Real) = _evaluate(f, k, ρ)
@inline _xc_derivatives_unchecked(f::AbstractLDA, k::Val, ρ::NTuple{2, Real}) = _evaluate(f, k, ρ)
@inline _xc_derivatives_unchecked(f::AbstractGGA, k::Val, ρ::Real, σ::Real) = _evaluate(f, k, ρ, σ)
@inline _xc_derivatives_unchecked(f::AbstractGGA, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) = _evaluate(f, k, ρ, σ)
@inline _xc_derivatives_unchecked(f::AbstractMGGA, k::Val, ρ::Real, σ::Real, τ::Real) = _evaluate(f, k, ρ, σ, τ)
@inline _xc_derivatives_unchecked(f::AbstractMGGA, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, τ::NTuple{2, Real}) = _evaluate(f, k, ρ, σ, τ)

"""
    _evaluation_type(f, R, Val(K))

The type in which the derivatives of `f` to order `K` with result type `R` are evaluated: `R`,
except Float64 for Float32 above the order `_float32_max_order(typeof(f))`. Above it the mixed
partials of a polarized point spread like (ρα/ρβ)^K, so that series coefficients on the path of an
output that fits in Float32 do not (at (1, 1e-6), K = 9, the order-9 partials of lda_c_pw range
from 19.8 to 1.4e48). It is a function of the types alone, so the choice is made when the method
is compiled.
"""
@inline _evaluation_type(f, ::Type{R}, ::Val{K}) where {R, K} = R
@inline _evaluation_type(f, ::Type{Float32}, ::Val{K}) where {K} = K > _float32_max_order(typeof(f)) ? Float64 : Float32

"""
    _float32_max_order(F)

The largest derivative order at which the functional type `F`, built for Float32 and given Float32
inputs, is evaluated in Float32: the largest order, measured, at which every output entry stays
within its bound in pure Float32 and every entry's bound is below 1 relative (fewer than
1/eps(Float32) eps(Float32)). The default is 2; a functional measured to stay accurate at higher
orders, or not at order 2, defines a method (an `XC` defines 0, in `composite.jl`).
"""
_float32_max_order(::Type{<:AbstractFunctional}) = _FLOAT32_MAX_ORDER

# A trait method whose body is a literal compiles to no code and so never records a coverage count.
# These constants are the default values that `_float32_max_order` (above), `_may_raise`,
# `_raise_flagged`, `_raised_split`, `_raised_split_possible`, `_may_raised_split` and
# `_raised_scalar` (below) read, and the end of the recursion `_any_seeds_raised_split`.
const _FLOAT32_MAX_ORDER = 2
const _MAY_RAISE = false
const _RAISE_FLAGGED = false
const _RAISED_SPLIT = false
const _RAISED_SCALAR = false
const _NO_SEEDS_RAISED_SPLIT = (false, false)

# The derivatives of `f` at the inputs `x`, evaluated in S = `_evaluation_type(f, R, k)` with the
# functional converted to S, and returned in the result type R. Converting an output beyond
# floatmax(R) gives the infinity of its sign. `Vararg{Any, N}` makes the method specialize on the
# inputs: Julia does not specialize a bare `x...` that is only passed on to other calls, and the
# unspecialized call boxes its arguments.
@inline _evaluate(f, k::Val, x::Vararg{Any, N}) where {N} = _outputs_in(_result_type(f, x...), _evaluate_unrounded(f, k, x...))

# The derivatives of `f` at the inputs `x` in its evaluation type S = `_evaluation_type(f, R, k)`,
# not rounded to the result type R.
@inline function _evaluate_unrounded(f, k::Val, x::Vararg{Any, N}) where {N}
    R = _result_type(f, x...)
    return _mirror_ties(_derivatives_at(_functional_in(f, R, _evaluation_type(f, R, k)), k, x...), x...)
end

# At a polarized input equal to its α↔β mirror (ρα = ρβ, σαα = σββ, τα = τβ; σαβ is its own
# mirror), the energy density of a spin-symmetric functional (every functional of PureXC) is
# symmetric and so is every derivative: entry j and its mirror are the same partial derivative. The series arithmetic rounds the two differently (its products
# accumulate the terms of a mixed coefficient in an order that is not mirror-symmetric), so each
# entry whose mirror comes before it takes that entry's value, which makes the outputs mirror
# symmetric bit for bit. Every other input is returned unchanged.
@inline _mirror_ties(r::NamedTuple, x::Vararg{Any, N}) where {N} = r
@inline _mirror_ties(r::NamedTuple, ρ::NTuple{2, Real}) = _mirror_entries(r, isequal(ρ[1], ρ[2]))
@inline _mirror_ties(r::NamedTuple, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) =
    _mirror_entries(r, isequal(ρ[1], ρ[2]) & isequal(σ[1], σ[3]))
@inline _mirror_ties(r::NamedTuple, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, τ::NTuple{2, Real}) =
    _mirror_entries(r, isequal(ρ[1], ρ[2]) & isequal(σ[1], σ[3]) & isequal(τ[1], τ[2]))
@generated function _mirror_entries(r::NamedTuple{names, T}, tie::Bool) where {names, T}
    return CodeGen._mirrored(names, fieldtypes(T))
end

@inline _functional_in(f, ::Type{R}, ::Type{R}) where {R} = f
@inline _functional_in(f, ::Type, ::Type{S}) where {S} = _with_number_type(f, S)
@inline _functional_in(f, ::Type{Float32}, ::Type{Float64}) = _widened(f, Float64)

# The outputs `r` with every entry converted to R; an entry already of type R is unchanged. Field by
# field in generated code: AllocCheck cannot prove `map` over a large NamedTuple allocation-free
# (45 fields, polarized pbe_c at order 8).
@generated function _outputs_in(::Type{R}, r::NamedTuple{names}) where {R, names}
    return CodeGen._outputs_in(names)
end
@inline _output_in(::Type{R}, x::Real) where {R} = convert(R, x)
@inline _output_in(::Type{R}, t::Tuple) where {R} = ntuple(i -> convert(R, t[i]), Val(length(t)))

"""
    _with_number_type(f, S)

The functional `f` with its parameters and thresholds converted to the number type `S`. Each
concrete functional defines a method.
"""
function _with_number_type end

"""
    _widened(f, S)

The functional `f` in the wider number type `S`, as a Float32 call above `_float32_max_order`
evaluates it. A functional whose parameters equal, bit for bit, those of a default constructor of
its type and variant built in its own number type is that default constructor built in `S`, with the
thresholds of `f` converted to `S`: the constants are then those of the spec rounded once to `S`,
not their Float32 roundings. Any other functional holds the caller's own parameters, and is
`_with_number_type(f, S)`. A type without a default constructor of its own falls back to
`_with_number_type`.
"""
@inline _widened(f, ::Type{S}) where {S} = _with_number_type(f, S)

# Whether the exact sum of two numbers a, b ≥ 0 is below `thr`, by comparing the smaller with thr − h, h the larger. The
# difference is exact for thr/2 ≤ h ≤ 2·thr. For a smaller h it is at least thr/2, and so above both numbers; for a larger h it is
# negative.
@inline function _sum_below(a, b, thr)
    x, y, t = promote(a, b, thr)
    return ifelse(x < y, x, y) < t - ifelse(x < y, y, x)
end
# The same answer from the error-free sum (TwoSum) s = fl(a + b), s + e = a + b exactly: s < thr, or s == thr and e < 0. `wb97x_d`,
# `wb97m_v`, `scan_x` and `scan_c` take it: their polarized point loops are up to 1.06 times faster with it, those of most other
# functionals up to 1.1 times slower.
@inline function _two_sum_below(a, b, thr)
    x, y, t = promote(a, b, thr)
    s = x + y
    z = s - x
    e = (x - (s - z)) + (y - z)
    return (s < t) | ((s == t) & (e < 0))
end
# The same answer from two differences: a sum below thr is below it by the exact difference with the larger number, and for a sum at or
# above thr neither rounded difference exceeds the other number, as rounding is monotone. The loop of `mpw91_x` is up to 1.03 times
# faster with it.
@inline function _differences_below(a, b, thr)
    x, y, t = promote(a, b, thr)
    return (x < t - y) | (y < t - x)
end

# The derivatives of `f` at the inputs, in the result type of `f` and the inputs.
@inline function _derivatives_at(f::AbstractLDA, ::Val{K}, ρ::Real) where {K}
    n = convert(_result_type(f, ρ), ρ)
    return _derive(f, Val(K), Val(1), Val(0), (n,), _seed_scales(f, Val(K), n))
end

@inline function _derivatives_at(f::AbstractLDA, ::Val{K}, ρ::NTuple{2, Real}) where {K}
    R = _result_type(f, ρ)
    x = (convert(R, ρ[1]), convert(R, ρ[2]))
    return _derive(f, Val(K), Val(2), Val(0), x, _seed_scales(f, Val(K), x))
end

@inline function _derivatives_at(f::AbstractGGA, ::Val{K}, ρ::Real, σ::Real) where {K}
    R = _result_type(f, ρ, σ)
    n, g = convert(R, ρ), convert(R, σ)
    return _derive(f, Val(K), Val(1), Val(1), (n, g), _seed_scales(f, Val(K), n, g))
end

@inline function _derivatives_at(f::AbstractGGA, ::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) where {K}
    R = _result_type(f, ρ, σ)
    r = (convert(R, ρ[1]), convert(R, ρ[2]))
    g = (convert(R, σ[1]), convert(R, σ[2]), convert(R, σ[3]))
    return _derive(f, Val(K), Val(2), Val(3), (r..., g...), _seed_scales(f, Val(K), r, g))
end

@inline function _derivatives_at(f::AbstractMGGA, ::Val{K}, ρ::Real, σ::Real, τ::Real) where {K}
    x = _mgga_point(_result_type(f, ρ, σ, τ), ρ, σ, τ)
    return _derive(f, Val(K), Val(1), Val(1), Val(1), x, _seed_scales(f, Val(K), x...))
end

@inline function _derivatives_at(f::AbstractMGGA, ::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, τ::NTuple{2, Real}) where {K}
    r, g, t = _mgga_point(_result_type(f, ρ, σ, τ), ρ, σ, τ)
    return _derive(f, Val(K), Val(2), Val(3), Val(2), (r..., g..., t...), _seed_scales(f, Val(K), r, g, t))
end

# The meta-GGA inputs converted to the result type R.
@inline _mgga_point(::Type{R}, ρ::Real, σ::Real, τ::Real) where {R} = (convert(R, ρ), convert(R, σ), convert(R, τ))
@inline _mgga_point(::Type{R}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, τ::NTuple{2, Real}) where {R} =
    (map(x -> convert(R, x), ρ), map(x -> convert(R, x), σ), map(x -> convert(R, x), τ))

# The default seeds. Some functionals raise a seed above its default at a point where a normalized
# coefficient on the path of an output would otherwise leave the normal range (`_coefficients_low`).
# The test of each point costs time, and its branch keeps the loop over points from vectorizing.
# `xc_evaluate!` therefore evaluates each point of an array call at the default seeds
# (`_xc_derivatives_default`), which gives the outputs of `_xc_derivatives_unchecked`, in a few cases
# but for the last bits (see `_tested_functionals`), wherever no seed is raised, and tests the points without a branch: by `_seeds_raised`, from the
# inputs, or, for a functional whose default path forms the test itself (`_raise_flagged`), by the
# flag that path returns. The same mechanism serves a functional that takes another form of its
# energy density at rare points (b88_x in Float64 at order 1, `_b88_large_y`): its default path is
# the common form, and `_seeds_raised` is true where the point may take the other.

"""
    _energy_density_default(f, ρ, σ)

The energy density of `f` at its default seeds, which a functional that also raises a seed inside
its energy density defines to keep the default there, and a flag: for a functional for which
`_raise_flagged` holds, true wherever `_energy_density` raises a seed (it may be true elsewhere);
false for every other functional.
"""
@inline _energy_density_default(f, ρ, σ) = (_energy_density(f, ρ, σ), false)
@inline _energy_density_default(f, ρ, σ, τ) = (_energy_density(f, ρ, σ, τ), false)

"""
    _may_raise(f, S, Val(K))

Whether `f`, evaluated in the number type `S` at order `K`, can raise a seed above its default (or
take a form other than that of its default path): a function of the types alone. False unless a functional defines a method.
"""
@inline _may_raise(f, ::Type, ::Val) = _MAY_RAISE

"""
    _raise_flagged(f)

Whether the flag of `_energy_density_default`, not `_seeds_raised`, tests the points of `f` in the
loop at the default seeds: a function of the type. False unless a functional defines a method; such
a functional defines `_seeds_raised` as true at every point.
"""
@inline _raise_flagged(f) = _RAISE_FLAGGED

"""
    _seeds_raised(f, Val(K), ρ[, σ])

For `f` in its evaluation type: false only where the derivatives at the point use the default
seeds, `_default_seed_scales` and those of `_energy_density_default`, and the form of
`_energy_density_default`; true where one may be raised or the form may differ. Free of branches
and calls, so that a loop over points vectorizes. A functional for which `_may_raise` holds defines
a method.
"""
function _seeds_raised end

"""
    _derivatives_default(f, Val(K), ρ[, σ])

`_derivatives_at` at the default seeds, for `f` in its evaluation type, and the flag of
`_energy_density_default`. The outputs equal those of `_derivatives_at`, bit for bit, wherever
`_seeds_raised` is false, and, for a functional for which `_raise_flagged` holds, wherever the flag
is false.
"""
@inline _derivatives_default(f, k::Val, x::Vararg{Any, N}) where {N} = (_derivatives_at(f, k, x...), false)

# `_derivatives_default` of a GGA whose default seeds are `_default_seed_scales`.
@inline function _gga_derivatives_default(f, ::Val{K}, ρ::Real, σ::Real) where {K}
    R = _result_type(f, ρ, σ)
    n, g = convert(R, ρ), convert(R, σ)
    return _derive_default(f, Val(K), Val(1), Val(1), (n, g), _default_seed_scales(f, Val(K), n, g))
end

@inline function _gga_derivatives_default(f, ::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) where {K}
    R = _result_type(f, ρ, σ)
    r = (convert(R, ρ[1]), convert(R, ρ[2]))
    g = (convert(R, σ[1]), convert(R, σ[2]), convert(R, σ[3]))
    return _derive_default(f, Val(K), Val(2), Val(3), (r..., g...), _default_seed_scales(f, Val(K), r, g))
end

# A meta-GGA at its seeds `_seed_scales`, with the energy density `_energy_density_default`.
@inline function _derivatives_default(f::AbstractMGGA, ::Val{K}, ρ::Real, σ::Real, τ::Real) where {K}
    x = _mgga_point(_result_type(f, ρ, σ, τ), ρ, σ, τ)
    return _derive_default(f, Val(K), Val(1), Val(1), Val(1), x, _seed_scales(f, Val(K), x...))
end

@inline function _derivatives_default(f::AbstractMGGA, ::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, τ::NTuple{2, Real}) where {K}
    r, g, t = _mgga_point(_result_type(f, ρ, σ, τ), ρ, σ, τ)
    return _derive_default(f, Val(K), Val(2), Val(3), Val(2), (r..., g..., t...), _seed_scales(f, Val(K), r, g, t))
end

# `_evaluate_unrounded` and `_xc_derivatives_unchecked` at the default seeds, each with the flag of
# `_derivatives_default`.
@inline function _evaluate_unrounded_default(f, k::Val, x::Vararg{Any, N}) where {N}
    R = _result_type(f, x...)
    r, raised = _derivatives_default(_functional_in(f, R, _evaluation_type(f, R, k)), k, x...)
    return _mirror_ties(r, x...), raised
end
@inline function _xc_derivatives_default(f::AbstractFunctional, k::Val, x::Vararg{Any, N}) where {N}
    r, raised = _evaluate_unrounded_default(f, k, x...)
    return _outputs_in(_result_type(f, x...), r), raised
end

"""
    _derivatives_raised(f, Val(K), ρ[, σ])

`_derivatives_at` free of branches, for the pass over the points where `_seeds_raised` holds: the
outputs equal those of `_derivatives_at`, bit for bit, wherever `_raised_split` is false. A
functional whose `_derivatives_at` takes a branch at those points defines a method that evaluates
one side of it, and methods of `_raised_split` and `_may_raised_split`.
"""
@inline _derivatives_raised(f, k::Val, x::Vararg{Any, N}) where {N} = _derivatives_at(f, k, x...)

"""
    _raised_split(f, Val(K), ρ[, σ])

For `f` in its evaluation type: true at least wherever `_derivatives_raised` may differ from
`_derivatives_at` (it may be true elsewhere, which costs time only). Free of branches.
"""
@inline _raised_split(f, k::Val, x::Vararg{Any, N}) where {N} = _RAISED_SPLIT

# A test that holds wherever `_raised_split` does and costs less: the raised pass evaluates
# `_raised_split` only at the points where this test holds.
@inline _raised_split_possible(f, k::Val, x::Vararg{Any, N}) where {N} = _RAISED_SPLIT

# `_seeds_raised` and `_raised_split_possible` at once, which a functional whose two tests share
# their work defines, so that the work is done once.
@inline _seeds_raised_split(f, k::Val, x::Vararg{Any, N}) where {N} = (_seeds_raised(f, k, x...), _raised_split_possible(f, k, x...))
# `_seeds_raised_split` over the tested functionals `fs`, each test combined by `|`.
@inline _any_seeds_raised_split(fs::Tuple{}, k::Val, x::Vararg{Any, N}) where {N} = _NO_SEEDS_RAISED_SPLIT
@inline function _any_seeds_raised_split(fs::Tuple, k::Val, x::Vararg{Any, N}) where {N}
    r, p = _seeds_raised_split(fs[1], k, x...)
    rr, pp = _any_seeds_raised_split(Base.tail(fs), k, x...)
    return r | rr, p | pp
end

# Whether `_raised_split` can hold for `f` at order K with a first input of the type X: a function
# of the types.
@inline _may_raised_split(f, ::Val, ::Type) = _RAISED_SPLIT

# `_evaluate_unrounded` and `_xc_derivatives_unchecked` with `_derivatives_raised`.
@inline function _evaluate_unrounded_raised(f, k::Val, x::Vararg{Any, N}) where {N}
    R = _result_type(f, x...)
    return _mirror_ties(_derivatives_raised(_functional_in(f, R, _evaluation_type(f, R, k)), k, x...), x...)
end
@inline _xc_derivatives_raised(f::AbstractFunctional, k::Val, x::Vararg{Any, N}) where {N} =
    _outputs_in(_result_type(f, x...), _evaluate_unrounded_raised(f, k, x...))

# Whether a loop over the points where `_seeds_raised` holds stays scalar for `f` at order K with a
# first input of the type X: a function of the types. The raised pass then tests and evaluates each
# point in one loop (`_raised_points_fused!`).
@inline _raised_scalar(f, ::Val, ::Type) = _RAISED_SCALAR
@inline _any_raised_scalar(fs::Tuple, k::Val, ::Type{X}) where {X} =
    !isempty(fs) && (_raised_scalar(fs[1], k, X) | _any_raised_scalar(Base.tail(fs), k, X))

# `_raised_split` and `_may_raised_split` over the tested functionals `fs` (`_raise_tested`).
@inline _any_raised_split(fs::Tuple, k::Val, x::Vararg{Any, N}) where {N} =
    !isempty(fs) && (_raised_split(fs[1], k, x...) | _any_raised_split(Base.tail(fs), k, x...))
@inline _any_may_raised_split(fs::Tuple, k::Val, ::Type{X}) where {X} =
    !isempty(fs) && (_may_raised_split(fs[1], k, X) | _any_may_raised_split(Base.tail(fs), k, X))

# The functionals whose seeds `_seeds_raised` tests where the point loop evaluates `f` at order K
# with inputs of the element type I: each functional that `_evaluate_unrounded` evaluates, in its
# evaluation type, for which `_may_raise` holds (an `XC` gives those of its terms). Whether the tuple
# is empty is a function of the types.
@inline _raise_tested(f, k::Val, ::Type{I}) where {I} = _term_raise_tested(f, k, I)
@inline function _term_raise_tested(f, k::Val, ::Type{I}) where {I}
    R = promote_type(_number_type(f), I)
    S = _evaluation_type(f, R, k)
    return _may_raise(f, S, k) ? (_functional_in(f, R, S),) : ()
end

# Whether one of the functionals `fs` may raise a seed at the inputs `x` (`_seeds_raised`).
@inline _any_seeds_raised(fs::Tuple, k::Val, x::Vararg{Any, N}) where {N} =
    !isempty(fs) && (_seeds_raised(fs[1], k, x...) | _any_seeds_raised(Base.tail(fs), k, x...))

# `_any_seeds_raised` over the functionals of `fs` for which `_raise_flagged` is false: the test of
# the inputs in the loop at the default seeds, where the flag of the default path tests the others.
@inline _any_inputs_raised(fs::Tuple, k::Val, x::Vararg{Any, N}) where {N} =
    !isempty(fs) && ((!_raise_flagged(fs[1]) & _seeds_raised(fs[1], k, x...)) | _any_inputs_raised(Base.tail(fs), k, x...))
"""
    xc_derivatives(f, Val(k), ρ)
    xc_derivatives(f, Val(k), ρ, σ)

The energy per volume `e` of the functional `f` and all its partial derivatives up to order `k`,
as a `NamedTuple`. A restricted input is a number ρ (and σ for a GGA); a polarized input is
ρ = (ρα, ρβ) (and σ = (σαα, σαβ, σββ)). Order j ≥ 1 has one field per split a + b = j with a
descending, named `v[j]rho[a]sigma[b]` with exponents shown above 1 (`vrho`, `v2rhosigma`,
`v3rho2sigma`). Restricted fields are numbers. Polarized fields are tuples over the density
multisets of size a in lexicographic order over (α, β), each followed by the σ multisets of size b
in lexicographic order over (αα, αβ, ββ). The result type is the promotion of the functional's
number type and the input types. Invalid inputs throw an `ArgumentError`.
"""
function xc_derivatives(f::AbstractLDA, k::Val, ρ::Union{Real, NTuple{2, Real}})
    _check_inputs(f, k, ρ)
    return _xc_derivatives_unchecked(f, k, ρ)
end

function xc_derivatives(f::AbstractGGA, k::Val, ρ::Real, σ::Real)
    _check_inputs(f, k, ρ, σ)
    return _xc_derivatives_unchecked(f, k, ρ, σ)
end

function xc_derivatives(f::AbstractGGA, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real})
    _check_inputs(f, k, ρ, σ)
    return _xc_derivatives_unchecked(f, k, ρ, σ)
end

"""
    xc_derivatives(f::AbstractMGGA, Val(k), ρ, σ, τ)

The energy per volume `e` of the meta-GGA `f` and all its partial derivatives up to order `k`, as a
`NamedTuple`. A restricted input is three numbers; a polarized input is ρ = (ρα, ρβ),
σ = (σαα, σαβ, σββ) and τ = (τα, τβ). Order j ≥ 1 has one field per split a + b + d = j over
(rho, sigma, tau) in descending lexicographic order, named `v[j]rho[a]sigma[b]tau[d]` with each
exponent shown above 1 (`vtau`, `v2rhotau`, `v2sigmatau`, `v2tau2`). Polarized fields are tuples over
the density multisets of size a, then the σ multisets of size b, then the τ multisets of size d,
each in lexicographic order: `v2rhotau` is (α·α, α·β, β·α, β·β). Invalid inputs throw an
`ArgumentError`.
"""
function xc_derivatives(f::AbstractMGGA, k::Val, ρ::Real, σ::Real, τ::Real)
    _check_inputs(f, k, ρ, σ, τ)
    return _xc_derivatives_unchecked(f, k, ρ, σ, τ)
end

function xc_derivatives(f::AbstractMGGA, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, τ::NTuple{2, Real})
    _check_inputs(f, k, ρ, σ, τ)
    return _xc_derivatives_unchecked(f, k, ρ, σ, τ)
end

xc_derivatives(::AbstractMGGA, ::Val, ρ, σ) = _throw_input("xc: a meta-GGA takes (ρ, σ, τ): call xc_derivatives(f, Val(k), ρ, σ, τ)")

"""
    energy_density(f, ρ[, σ[, τ]])

The energy per volume `e` of the functional `f`; the inputs are those of `xc_derivatives`. For a
functional whose number type is a `Taylor` (a parameter carried as a series variable), `e` is a
`Taylor` in that parameter.
"""
energy_density(f::AbstractFunctional, x...) = xc_derivatives(f, Val(0), x...).e

# A functional whose number type is a `Taylor` carries a parameter as a series variable. Its
# energy density is evaluated on the plain input values, so the result is a `Taylor` in the
# parameter. Derivatives in the inputs would need the parameter's and the inputs' variables in
# one series, which the driver does not build.
@noinline _throw_taylor_parameter() = throw(
    ArgumentError(
        "xc: xc_derivatives needs a functional whose number type is not a Taylor; " *
            "energy_density accepts one"
    )
)

function _plain_energy(f, x::Vararg{Any, N}) where {N}
    e = _energy_density(f, x...)
    return ifelse(_cutoff(f, x...), zero(e), e)
end

function energy_density(f::AbstractLDA{<:Taylor}, ρ::Union{Real, NTuple{2, Real}})
    _check_inputs(f, Val(0), ρ)
    return _plain_energy(f, ρ)
end
function energy_density(f::AbstractGGA{<:Taylor}, ρ::Real, σ::Real)
    _check_inputs(f, Val(0), ρ, σ)
    return _plain_energy(f, ρ, σ)
end
function energy_density(f::AbstractGGA{<:Taylor}, ρ::NTuple{2, Real}, σ::NTuple{3, Real})
    _check_inputs(f, Val(0), ρ, σ)
    return _plain_energy(f, ρ, σ)
end

_xc_derivatives_unchecked(::AbstractLDA{<:Taylor}, ::Val, ::Real) = _throw_taylor_parameter()
_xc_derivatives_unchecked(::AbstractLDA{<:Taylor}, ::Val, ::NTuple{2, Real}) = _throw_taylor_parameter()
_xc_derivatives_unchecked(::AbstractGGA{<:Taylor}, ::Val, ::Real, ::Real) = _throw_taylor_parameter()
_xc_derivatives_unchecked(::AbstractGGA{<:Taylor}, ::Val, ::NTuple{2, Real}, ::NTuple{3, Real}) = _throw_taylor_parameter()

function energy_density(f::AbstractMGGA{<:Taylor}, ρ::Real, σ::Real, τ::Real)
    _check_inputs(f, Val(0), ρ, σ, τ)
    return _plain_energy(f, ρ, σ, τ)
end
function energy_density(f::AbstractMGGA{<:Taylor}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, τ::NTuple{2, Real})
    _check_inputs(f, Val(0), ρ, σ, τ)
    return _plain_energy(f, ρ, σ, τ)
end

_xc_derivatives_unchecked(::AbstractMGGA{<:Taylor}, ::Val, ::Real, ::Real, ::Real) = _throw_taylor_parameter()
_xc_derivatives_unchecked(::AbstractMGGA{<:Taylor}, ::Val, ::NTuple{2, Real}, ::NTuple{3, Real}, ::NTuple{2, Real}) = _throw_taylor_parameter()
