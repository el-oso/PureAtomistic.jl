# Becke 1988 exchange, from the spec `gga/gga_x_b88.md`. Equation labels (E1)–(E4) are those of
# the spec.

"""
    B88Exchange{T}(β, γ, thresholds)

Becke 1988 exchange, Libxc's `gga_x_b88`, with the parameters `β` and `γ` of the gradient
correction in the number type `T` and the thresholds in its value type (`T` itself, or the
coefficient type of a `Taylor` number type, so that a parameter can be a series variable). A plain
`β` or `γ` given for a `Taylor` number type is a constant series. Built by [`b88_x`](@ref).
"""
struct B88Exchange{T, V} <: AbstractGGA{T}
    β::T
    γ::T
    thresholds::Thresholds{V}
    B88Exchange{T}(β, γ, thresholds) where {T} =
        new{T, _value_type(T)}(_to_number_type(T, β), _to_number_type(T, γ), thresholds)
end

"""
    b88_x(T = Float64)

Becke 88 exchange, Libxc's `gga_x_b88`: β = 0.0042 and γ = 6, with the default thresholds, in the
number type `T`. In BigFloat β is this decimal (to 256 bits), in other types its Float64 value
converted.
"""
b88_x(::Type{T} = Float64) where {T} = B88Exchange{T}(
    _b88_x_beta(T), 6, default_thresholds(T, 1.0e-15, 1.0000000000000027e-20, 2.220446049250313e-16)
)

# β of spec section 5.
_b88_x_beta(::Type{T}) where {T} = 0.0042
_b88_x_beta(::Type{BigFloat}) = big"0.0042"

kind(::B88Exchange) = :exchange

_with_number_type(f::B88Exchange, ::Type{S}) where {S} =
    B88Exchange{S}(convert(S, f.β), convert(S, f.γ), _thresholds_in(S, f.thresholds))
# `b88_x` built in S where `f` holds its parameters (`_widened`).
@inline function _widened(f::B88Exchange, ::Type{S}) where {S}
    d = b88_x(_number_type(f))
    (f.β, f.γ) === (d.β, d.γ) || return _with_number_type(f, S)
    w = b88_x(S)
    return B88Exchange{S}(w.β, w.γ, _thresholds_in(S, f.thresholds))
end

# Rule 2: restricted input is n_α = n_β = n/2, so a channel at or below n_thr leaves nothing; this
# includes rule 1 (n < n_thr).
@inline _cutoff(f::B88Exchange, ρ::Real, σ::Real) = ρ / 2 <= f.thresholds.density
# Rule 1: the exact sum n_α + n_β below n_thr (`_sum_below`).
@inline _cutoff(f::B88Exchange, ρ::Tuple, σ::Tuple) = _sum_below(ρ[1], ρ[2], f.thresholds.density)

# n_σ^(4/3)·[C_x + β·y/(1 + γβ·y·h(y))] of (E1), with y = x_σ² = σ_σσ/n_σ^(8/3) and
# x_σ sinh⁻¹ x_σ = y·h(y), so that no series passes through √σ_σσ.
@inline _b88_term(f::B88Exchange, n, σ, ::Val = Val(true)) = _b88_small(f, n, _reduced_gradient2(n, σ, one(typeof(value(n)))))

# A series of order K ≥ 1 at y₀ = value(y) above `_b88_large_y(R, Val(K))` takes the form of
# `_b88_large`, every other input that of `_b88_small`; with `Val(false)` (the default path of
# `_energy_density_default`) every input takes that of `_b88_small`.
@inline function _b88_term(f::B88Exchange, n::Taylor{N, K}, σ::Taylor{N, K}, large::Val = Val(true)) where {N, K}
    R = typeof(value(n))
    y = _reduced_gradient2(n, σ, one(R))
    large isa Val{true} && K >= 1 && value(y) > _b88_large_y(R, Val(K)) && return _b88_large(f, n, σ, value(y))
    return _b88_small(f, n, y)
end

@inline function _b88_small(f::B88Exchange, n, y)
    β = f.β
    return _pow43(n) * (_lda_x_cx(typeof(value(n))) + β * y / (1 + ((f.γ * β) * y) * _b88_h(y)))
end

# The term of `_b88_term` as C_x·n^(4/3) + √σ·Φ(v), with x = √y = √σ/n^(4/3), v = log x and
# Φ(v) = β·x/(1 + γβ·x·sinh⁻¹x) = β/(e^(−v) + γβ·sinh⁻¹(e^v)), the same function:
# n^(4/3)·β·y/(1 + γβ·y·h(y)) = n^(4/3)·x·Φ = √σ·Φ. With G = C_x + β·y/(1 + γβ·y·h(y)), the density
# derivative of n^(4/3)·G is (4/3)·n^(1/3)·(G − 2y·G′), whose two terms cancel at large y (G grows
# as √y/log(2√y), so the gradient term depends on n only through the logarithm). Here the density
# enters the gradient term only through v = log(σ)/2 − (4/3)·log(n), formed by `_b88_log1p` from
# the two logarithms with no mixed term, and the combination is Φ′(v) = −(G − 2y·G′)/√y, a
# coefficient of `_b88_phi`.
@inline function _b88_large(f::B88Exchange, n::Taylor{N, K}, σ::Taylor{N, K}, y0) where {N, K}
    R = typeof(value(n))
    tσ = _b88_relative(σ)
    v = _b88_log1p(tσ) / 2 - 4 * _b88_log1p(_b88_relative(n)) / 3
    Φ = compose(v, _b88_phi(f.β, f.γ, y0, Val(K)), one(R))
    return _lda_x_cx(R) * _pow43(n) + fast_sqrt(value(σ)) * power_series(1 + tσ, one(R) / 2, one(R)) * Φ
end

# (a − a₀)/a₀, a₀ = value(a), with each coefficient divided by a₀: a₀ may be subnormal (σ_σσ at the
# floor, quartered), where 1/a₀ overflows.
@inline function _b88_relative(a::Taylor{N, K, M, T, L}) where {N, K, M, T, L}
    a0 = value(a)
    return Taylor{N, K, M, T, L}(ntuple(i -> i == 1 ? zero(T) : a.c[i] / a0, Val(L)))
end

# log(1 + t) for a series t of value 0: log(a) − log(a₀) at t = (a − a₀)/a₀.
@inline function _b88_log1p(t::Taylor{N, K, M, T}) where {N, K, M, T}
    d = ntuple(i -> i == 1 ? zero(T) : (iseven(i) ? one(T) : -one(T)) / T(i - 1), Val(K + 1))
    return compose(t, d, one(T))
end

# The normalized derivatives Φ_k = Φ⁽ᵏ⁾(v₀)/k!, k = 0, …, K, of Φ(v) = β/D(v),
# D(v) = e^(−v) + γβ·sinh⁻¹(e^v), at v₀ = log √y₀. With x₀ = √y₀, u₀ = 1/x₀ and q₀ = u₀² = 1/y₀:
# D₀ = u₀ + γβ·sinh⁻¹x₀ and D_k = u₀(−1)^k/k! + γβ·g_{k−1}/k for k ≥ 1, where
# g(t) = (1 + q₀e^(−2t))^(−1/2) is the derivative of sinh⁻¹(e^(v₀+t)), from the power recurrence
# k·h₀·g_k = Σ_{j=1..k} (j/2 − k)·h_j·g_{k−j} with h = 1 + q₀e^(−2t), h₀ = 1 + q₀,
# h_j = q₀(−2)^j/j!, and g₀ = x₀/√(1 + y₀); then 1/D by the reciprocal recurrence. D₁ = γβ·g₀ − u₀
# is zero where Φ′ is (x₀ near 1/(γβ)), a zero of the gradient term's density derivative itself.
@generated function _b88_phi(β, γ, y0::T, ::Val{K}) where {T, K}
    g = [Symbol(:g, j) for j in 0:K]
    h = [Symbol(:h, j) for j in 0:K]
    D = [Symbol(:D, j) for j in 0:K]
    r = [Symbol(:r, j) for j in 0:K]
    lit(x) = isbitstype(T) ? T(x) : :($T($(numerator(x))) / $T($(denominator(x))))
    body = Expr(:block, Expr(:meta, :inline))
    push!(
        body.args, quote
            x = fast_sqrt(y0)
            s = fast_sqrt(1 + y0)
            u = inv(x)
            q = inv(y0)
            γβ = γ * β
            $(h[1]) = 1 + q
            $(g[1]) = x / s
            $(D[1]) = u + γβ * fast_log1p(x + y0 / (1 + s))
        end
    )
    for j in 1:K
        push!(body.args, :($(h[j + 1]) = q * $(lit((-2)^j // factorial(j)))))
    end
    for k in 1:(K - 1)
        terms = [:($(lit(j // 2 - k)) * $(h[j + 1]) * $(g[k - j + 1])) for j in 1:k]
        push!(body.args, :($(g[k + 1]) = $(Expr(:call, :+, terms...)) / ($(T(k)) * $(h[1]))))
    end
    for k in 1:K
        push!(body.args, :($(D[k + 1]) = u * $(lit((-1)^k // factorial(k))) + γβ * $(g[k]) / $(T(k))))
    end
    push!(body.args, :($(r[1]) = inv($(D[1]))))
    for k in 1:K
        terms = [:($(D[j + 1]) * $(r[k - j + 1])) for j in 1:k]
        push!(body.args, :($(r[k + 1]) = -$(r[1]) * $(Expr(:call, :+, terms...))))
    end
    push!(body.args, Expr(:tuple, (:(β * $(r[k + 1])) for k in 0:K)...))
    return body
end

# y_l of `_b88_term`. Measured by `test/scans/gga_domain.jl b88-switch` (the largest ratio of an
# entry's error to its per-entry bound, per band [2^q, 2^(q+1)) of x_σ², at orders 1 and 2 in
# Float32 and 1, 2, 4 and 7 in Float64): from the band at 2^4 the product-rule cancellation of
# `_b88_small` grows with y, in Float32 at order 2 from 0.30 there to 4.8 at 2^13 (above 1 from
# 2^9), while src, with `_b88_large` above y_l, stays at most 0.21 in Float32 and 1.9e-5 in Float64.
# The tests' bounds do not separate y_l = 8 from y_l = 64: with `_b88_small` on y ∈ [8, 64] (2^(1/16)
# steps, ten densities from 2.5e-15 to 2^40, restricted and at (n, n/3)), the largest error at every
# order where y_l applies (Float32 orders 1 and 2, Float64 orders 2 to 10) is 0.38 of its per-entry
# bound (Float32 order 2; 0.22 with the large form) and 0.015 of `point_bound` (0.013).
const _B88_LARGE_Y = 8.0

# The y above which a series of order K ≥ 1 in R takes the form of `_b88_large`: y_l, but 2^640 in
# Float64 at order 1. Up to 2^640 the cancellation of `_b88_small` there, by about ln(2x_σ), costs no
# entry more than 1.8e-7 of the 1e-6 bound, and with the large form above it none more than that over
# the whole domain to s²_max(Float64, 1) = 2^684 (`b88-switch`, its Float64 order-1 rows over the
# domain). The coefficient c₁ = h′(y₀) of `_b88_h`, about −ln(2√y₀)/(2y₀^(3/2)), is below
# 2^(p+2)·floatmin = 2^(−967) above y₀ = 2^649 and 2^(−953.2) at 2^640 (`b88-switch`, its c₁ rows);
# the large form has no coefficient of `_b88_h`. So few points of an array reach that form that
# `xc_evaluate!` evaluates every point at `_b88_small` and only those that may reach it again
# (`_seeds_raised`).
@inline _b88_large_y(::Type{R}, ::Val{K}) where {R, K} = convert(R, _B88_LARGE_Y)
@inline _b88_large_y(::Type{Float64}, ::Val{1}) = 0x1p640

# The default path of `xc_evaluate!` (`_derivatives_default`): in Float64 at order 1, where
# `_may_raise` holds, `_b88_small` at every point, and `_seeds_raised` is true wherever a channel's
# y may exceed 2^640, tested as y > 2^639 to cover the roundings of both forms of y. Every other
# type and order takes the form choice of `_energy_density`, so that the default path equals
# `_derivatives_at` bit for bit at every point: an XC evaluates every term on its default path
# when another term's seeds are tested (`_raise_tested`), and tests the points of b88_x only where
# `_may_raise` holds.
@inline _may_raise(::B88Exchange, ::Type{Float64}, ::Val{1}) = true
@inline _default_seed_scales(f::B88Exchange, k::Val, ρ, σ) = _exchange_seed_scales(f, k, ρ, σ)
@inline _derivatives_default(f::B88Exchange, k::Val, ρ, σ) = _gga_derivatives_default(f, k, ρ, σ)
@inline _energy_density_default(f::B88Exchange, ρ, σ) = (_b88_energy(f, ρ, σ, _b88_default_form(f, ρ)), false)

# `Val(false)` (`_b88_small` at every point) where `_may_raise` holds, `Val(true)` elsewhere.
@inline _b88_default_form(f::B88Exchange, ρ::Taylor{N, K}) where {N, K} = Val(!_may_raise(f, typeof(value(ρ)), Val(K)))
@inline _b88_default_form(f::B88Exchange, ρ::Tuple) = _b88_default_form(f, ρ[1])

@inline _b88_y_above(f::B88Exchange, n::R, σ::R) where {R} =
    max(σ, convert(R, f.thresholds.sigma_floor)) > 0x1p639 * _pow8(fast_cbrt(max(n, convert(R, f.thresholds.density))))
@inline function _seeds_raised(f::B88Exchange, k::Val, ρ::Real, σ::Real)
    R = _result_type(f, ρ, σ)
    return _b88_y_above(f, convert(R, ρ) / 2, convert(R, σ) / 4)
end
@inline function _seeds_raised(f::B88Exchange, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real})
    R = _result_type(f, ρ, σ)
    return _b88_y_above(f, convert(R, ρ[1]), convert(R, σ[1])) | _b88_y_above(f, convert(R, ρ[2]), convert(R, σ[3]))
end

# C_x = (3/4)(6/π)^(1/3), the local spin-density exchange per channel (spec `lda/lda_x.md`, (E3)).
@inline _lda_x_cx(::Type{R}) where {R} = convert(R, 3) / 4 * cbrt(6 / convert(R, π))

# (E3): e(n, σ) = 2·e_σ(n/2, σ/4), with σ raised to the floor σ_thr² first (rule 3). The channel
# n/2 is raised to n_thr only to keep fast_cbrt in its domain; every point that the raise moves is
# cut off. Halving n and quartering σ are exact.
@inline _energy_density(f::B88Exchange, ρ, σ) = _b88_energy(f, ρ, σ, Val(true))
@inline function _b88_energy(f::B88Exchange, ρ, σ, large::Val)
    g = _raise(σ, f.thresholds.sigma_floor)
    return -2 * _b88_term(f, _raise(ρ / 2, f.thresholds.density), g / 4, large)
end

# (E4): e = e_α(n_α, σ_αα) + e_β(n_β, σ_ββ); σ_αβ does not enter.
@inline _b88_energy(f::B88Exchange, ρ::Tuple, σ::Tuple, large::Val) =
    -(_b88_channel(f, ρ[1], σ[1], large) + _b88_channel(f, ρ[2], σ[3], large))

# n_σ^(4/3)·[…] of (E1), or zero for n_σ ≤ n_thr (rule 2), with σ_σσ raised to the floor (rule 3).
# The channel is raised to n_thr first so that fast_cbrt stays in its domain where the term is
# discarded.
@inline function _b88_channel(f::B88Exchange, ρσ, σσ, large::Val)
    thr = f.thresholds
    t = _b88_term(f, _raise(ρσ, thr.density), _raise(σσ, thr.sigma_floor), large)
    return ifelse(value(ρσ) <= thr.density, zero(t), t)
end

@inline _seed_scales(f::B88Exchange, k::Val, ρ::R, σ::R) where {R} = _exchange_seed_scales(f, k, ρ, σ)
@inline _seed_scales(f::B88Exchange, k::Val, ρ::NTuple{2, R}, σ::NTuple{3, R}) where {R} = _exchange_seed_scales(f, k, ρ, σ)

"""
    _b88_h(y)

h(y) = sinh⁻¹(√y)/√y for y ≥ 0, with h(0) = 1, for a `Real` or a `Taylor` y. For a `Taylor` it is
`compose(y, c, 1)` with c the normalized coefficients c_j = h⁽ʲ⁾(y₀)/j! at y₀ = value(y).

In Float32 and Float64 (`_b88_h_coefficients`), with t = √y₀ and r = √(1 + y₀):

- c₀ = log1p(t + y₀/(1 + r))/t at every y₀ > 0, and 1 at y₀ = 0;
- c_j, j ≥ 1, for y₀ ≤ y_s = `_B88_H_SWITCH`: the Taylor series of h at y_c = y_s/2, a polynomial
  in y₀ − y_c (`_b88_h_centered`);
- c_j, j ≥ 1, for y₀ > y_s: c₁ = (1/r − c₀)/(2y₀) and the forward recurrence of the equation
  4y(1 + y)h'' + (6 + 8y)h' + h = 0 (`_b88_h_recurrence`).

Both sets of c_j are formed and one is selected, so that a loop over points has no branch on y₀.
In a type of runtime precision (BigFloat) only the selected form is computed: the Maclaurin series
of h for y₀ ≤ y_s, summed to the precision of the type, and the recurrence above.
"""
@inline _b88_h(y::Real) = _b88_h_coefficients(y, Val(0))[1]

@inline function _b88_h(y::Taylor{N, K, M, T}) where {N, K, M, T}
    return compose(y, _b88_h_coefficients(value(y), Val(K)), one(T))
end

@inline function _b88_h_coefficients(y0::T, ::Val{K}) where {T, K}
    return y0 <= convert(T, _B88_H_SWITCH) ? _b88_h_maclaurin(y0, Val(K)) : _b88_h_recurrence(y0, Val(K))
end

# At y₀ = 0 the recurrence divides 0 by 0; its values there are not selected.
@inline function _b88_h_coefficients(y0::T, ::Val{K}) where {T <: Union{Float32, Float64}, K}
    r = _b88_h_recurrence(y0, Val(K))
    c0 = ifelse(iszero(y0), one(T), r[1])
    K == 0 && return (c0,)
    p = _b88_h_centered(y0, Val(K))
    small = y0 <= convert(T, _B88_H_SWITCH)
    return (c0, ntuple(j -> ifelse(small, p[j], r[j + 1]), Val(K))...)
end

# y_s, the switch between the two forms of the c_j, j ≥ 1, of `_b88_h`, and M_j for j = 1, …, 10,
# the terms beyond the first of the centered polynomial of c_j in Float64 and Float32 (above j = 10
# the value of j = 10 is used). M_j is the smallest number of terms at which the truncation of c_j
# at y₀ = 0 and y₀ = y_s, where the series converges slowest (|y₀ − y_c|/(1 + y_c) = 0.24, h being
# singular at y = −1), is at most eps/8 of |c_j|; measured by `test/scans/b88_h_switch.jl`. The
# error of the forward recurrence grows as y₀ → 0 (h is its minimal solution: relative to h's
# coefficients the error grows like ((1 + y₀)/y₀)ʲ). Measured by the same scan against h in
# 2000-bit BigFloat at orders 0 to 10, the largest error of a coefficient in Float64 is 1.06 eps at
# order 0 (closed form, at y₀ = 0.449), 4.9 at 1 and 19 at 2 (recurrence, at y₀ = 0.742), and 68 at
# 3, 5.5e4 at 9 and 1.6e5 at 10 (recurrence, at the next float above y_s); in Float32 1.0 at order
# 0, and 6.5, 29, 103, 8.1e4 and 2.3e5 at orders 1, 2, 3, 9 and 10 (recurrence, at y₀ = 0.6274, just
# above y_s). Every error is at most 0.091 of the bound of the `_b88_h` test.
const _B88_H_SWITCH = 0.625

const _B88_H_TERMS_FLOAT64 = (25, 28, 30, 32, 34, 36, 37, 39, 41, 42)
const _B88_H_TERMS_FLOAT32 = (12, 14, 15, 17, 18, 20, 21, 23, 24, 25)

_b88_h_terms(::Type{Float64}, j::Int) = _B88_H_TERMS_FLOAT64[min(j, 10)]
_b88_h_terms(::Type{Float32}, j::Int) = _B88_H_TERMS_FLOAT32[min(j, 10)]

"""
    _b88_h_center_terms(n)

The Taylor coefficients d_m = h⁽ᵐ⁾(y_c)/m!, m = 0, …, n, of h at y_c = y_s/2 in 512-bit BigFloat:
d₀ and d₁ in closed form and the forward recurrence of `_b88_h_recurrence`, whose growth
((1 + y_c)/y_c)ᵐ ≈ 4.2ᵐ leaves more than 300 bits at m ≤ 60.
"""
function _b88_h_center_terms(n)
    return setprecision(BigFloat, 512) do
        y = BigFloat(_B88_H_SWITCH) / 2
        t = sqrt(y)
        d = Vector{BigFloat}(undef, n + 1)
        d[1] = asinh(t) / t
        n >= 1 && (d[2] = (1 / sqrt(1 + y) - d[1]) / (2y))
        for j in 0:(n - 2)
            d[j + 3] = (-(j + 1) * (4j * (1 + 2y) + 6 + 8y) * d[j + 2] - (2j + 1)^2 * d[j + 1]) / ((j + 1) * (j + 2) * 4y * (1 + y))
        end
        d
    end
end

# c_j = Σ_{i=0}^{M_j} d_{j+i}·binomial(j + i, j)·xⁱ, x = y₀ − y_c, for j = 1, …, K, each product
# d_{j+i}·binomial(j + i, j) rounded once to T, by `_b88_h_poly`.
@generated function _b88_h_centered(y0::T, ::Val{K}) where {T, K}
    M = [_b88_h_terms(T, j) for j in 1:K]
    d = _b88_h_center_terms(K + maximum(M; init = 0))
    w(j, i) = T(d[j + i + 1] * binomial(big(j + i), big(j)))
    cs = [:(_b88_h_poly(x, x2, x4, $(Expr(:tuple, (w(j, i) for i in 0:M[j])...)))) for j in 1:K]
    return quote
        $(Expr(:meta, :inline))
        x = y0 - $(T(_B88_H_SWITCH / 2))
        x2 = x * x
        x4 = x2 * x2
        $(Expr(:tuple, cs...))
    end
end

# Σ_{i=0}^{L−1} w_{i+1}·xⁱ as four Horner chains in x⁴, one per residue of i modulo 4, combined as
# (p₀ + x·p₁) + x²·(p₂ + x·p₃): the chains are independent, so the latency is about a quarter of
# Horner's rule in x. A term wᵢxⁱ, i = 4m + r, passes through at most i + 5m + 6 ≤ 3i + 6 roundings
# (i from x, 3 per factor x⁴, 2 per unfused Horner step, the rounding of wᵢ and the combination).
@generated function _b88_h_poly(x, x2, x4, w::NTuple{L}) where {L}
    chain(r) = begin
        idx = (r + 1):4:L
        isempty(idx) && return :(zero(x))
        ex = :(w[$(last(idx))])
        for i in reverse(idx[1:(end - 1)])
            ex = :(muladd(x4, $ex, w[$i]))
        end
        ex
    end
    return quote
        $(Expr(:meta, :inline))
        muladd(x2, muladd(x, $(chain(3)), $(chain(2))), muladd(x, $(chain(1)), $(chain(0))))
    end
end

# The Maclaurin form in a type of runtime precision: each coefficient is summed until the next term
# is below eps(T)/16 of the sum and the terms decrease (the terms alternate in sign and, for
# y₀ ≤ y_s, decrease in magnitude after their first few). It is evaluated at min(y₀, y_s): above
# y_s the series is not used, and at y₀ ≥ 1 it does not converge.
function _b88_h_maclaurin(y0::T, ::Val{K}) where {T, K}
    x = min(y0, convert(T, _B88_H_SWITCH))
    return ntuple(Val(K + 1)) do jp
        j = jp - 1
        s, a, b, p = zero(T), one(T), one(T), one(T)
        for k in 1:j
            a *= -T(2k - 1)^2 / (T(2k) * T(2k + 1))
        end
        i = 0
        while true
            t = a * b * p
            s += t
            i += 1
            k = j + i
            a *= -T(2k - 1)^2 / (T(2k) * T(2k + 1))
            b *= T(k) / T(i)
            p *= x
            next = a * b * p
            i > 4 && abs(next) <= eps(T) / 16 * abs(s) && abs(next) <= abs(t) && break
        end
        s
    end
end

# c₀ = log1p(t + y₀/(1 + √(1 + y₀)))/t with t = √y₀, c₁ = ((1 + y₀)^(−1/2) − c₀)/(2y₀), and for
# j ≥ 0 the forward recurrence of 4y(1 + y)h'' + (6 + 8y)h' + h = 0 at y₀:
# 4y₀(1 + y₀)(j + 1)(j + 2)·c_{j+2} = −(j + 1)(4j(1 + 2y₀) + 6 + 8y₀)·c_{j+1} − (2j + 1)²·c_j.
@generated function _b88_h_recurrence(y0::T, ::Val{K}) where {T, K}
    c = [Symbol(:c, j) for j in 0:K]
    body = Expr(:block, Expr(:meta, :inline))
    push!(
        body.args, quote
            t = fast_sqrt(y0)
            r = fast_sqrt(1 + y0)
            $(c[1]) = fast_log1p(t + y0 / (1 + r)) / t
        end
    )
    K >= 1 && push!(body.args, :($(c[2]) = (inv(r) - $(c[1])) / (2 * y0)))
    K >= 2 && push!(body.args, :(d = 4 * y0 * (1 + y0)))
    for j in 0:(K - 2)
        push!(
            body.args,
            :($(c[j + 3]) = (-$(T(j + 1)) * ($(T(4j)) * (1 + 2 * y0) + 6 + 8 * y0) * $(c[j + 2]) - $(T((2j + 1)^2)) * $(c[j + 1])) / ($(T((j + 1) * (j + 2))) * d))
        )
    end
    push!(body.args, Expr(:tuple, c...))
    return body
end

# Measured per entry by `test/scans/point_float32_order.jl`: in pure Float32 every entry of orders 0
# to 2 stays within its bound (at most 0.19 of it) up to n_max = 2^45 and each order's s²_max. Order 3
# accepts s² up to 2^127, the limit of its evaluation in Float64, and there y = x_σ² overflows in
# Float32: at (n_α, n_β) = (0, 1.78e-15), σ_ββ = 2.39 (s_β² near 2^126) e is NaN. Orders 3 and
# above are evaluated in Float64.
_float32_max_order(::Type{<:B88Exchange}) = 2

"""
    _b88_x_s2_max(R, Val(K))

s²_max(R, K), the largest PBE reduced gradient s_σ² of a channel (restricted: s²) that `b88_x`
accepts at order `K` in the type `R`, a power of two: `2^_B88_X_S2_EXPONENT_FLOAT32[K + 1]` in
Float32, `2^_B88_X_S2_EXPONENT_FLOAT64[K + 1]` in Float64 and the other types. Each is measured by
`test/scans/gga_domain.jl` as the largest power of two at which every output at order `K` is
within the bound of the tests against BigFloat (per entry against the largest normalized Taylor
coefficient of its order) at every power of two up to it, restricted, and at every eighth power of
two over four polarized splits, at densities from 2.5e-15 to n_max. Float32 above
`_float32_max_order` is evaluated in Float64. At orders 1 to 10 in Float64 each limit is 1 to 4
powers of two above the largest s² at which the coefficient c_K ≈ h(y₀)·y₀^(−K) of `_b88_h` is at
least floatmin (2^680, 405, 287, 222, 180, 151, 130, 114, 101, 91; `gga_domain.jl underflow`).
There x_σ² is above `_b88_large_y` (y_l, and 2^640 in Float64 at order 1), where the derivatives
take the form of `_b88_large`, which has no coefficient of `_b88_h`, so c_K does not limit the
outputs, and the limits stay as measured. At order 0 the limit 2^1018 is the largest at which y = 4(6π²)^(2/3)·s² is finite. Orders
above 10 are not measured and take the order-10 value.
"""
_b88_x_s2_max(::Type{R}, ::Val{K}) where {R, K} = ldexp(one(R), _B88_X_S2_EXPONENT_FLOAT64[min(K, 10) + 1])
_b88_x_s2_max(::Type{Float32}, ::Val{K}) where {K} = ldexp(1.0f0, _B88_X_S2_EXPONENT_FLOAT32[min(K, 10) + 1])

const _B88_X_S2_EXPONENT_FLOAT32 = (122, 85, 48, 127, 127, 127, 127, 127, 116, 103, 92)
const _B88_X_S2_EXPONENT_FLOAT64 = (1018, 684, 408, 289, 223, 181, 153, 131, 115, 102, 92)

_exchange_s2_max(::B88Exchange, ::Type{R}, k::Val) where {R} = _b88_x_s2_max(R, k)
_check_gga_domain(f::B88Exchange, k::Val, ρ::Real, σ::Real) = _check_exchange_domain(f, k, ρ, σ)
_check_gga_domain(f::B88Exchange, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) = _check_exchange_domain(f, k, ρ, σ)
@inline _gga_domain_ok(f::B88Exchange, k::Val, ρ::Real, σ::Real) = _exchange_domain_ok(f, k, ρ, σ)
@inline _gga_domain_ok(f::B88Exchange, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) = _exchange_domain_ok(f, k, ρ, σ)
@inline _gga_domain_excess(f::B88Exchange, k::Val, ρ::Real, σ::Real) = _exchange_domain_excess(f, k, ρ, σ)
@inline _gga_domain_excess(f::B88Exchange, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) = _exchange_domain_excess(f, k, ρ, σ)
