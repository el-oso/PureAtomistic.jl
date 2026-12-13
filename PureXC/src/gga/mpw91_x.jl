# Modified Perdew–Wang 1991 exchange of Adamo and Barone, from the spec `gga/gga_x_mpw91.md`.
# Equation labels (E1)–(E5) are those of the spec.

"""
    MPW91Exchange{T}(b, c, d, β, thresholds)

Modified Perdew–Wang 1991 exchange, Libxc's `gga_x_mpw91`, with the enhancement factor (E2a)

    F = [1 + 6b·g(p) + N(p)/C_x] / [1 + 6b·g(p) + 10⁻⁶·p^(d/2)/C_x],
    N(p) = β·p + (b − β)·p·(1 − exp(−c·p)),  g(p) = x·sinh⁻¹x,  p = x² = σ_σσ/n_σ^(8/3),

per spin channel. `b`, `c` and `β` are in the number type `T`; the exponent `d` and the thresholds
are in its value type `V` (`T` itself, or the coefficient type of a `Taylor` number type, so that
`b`, `c` or `β` can be a series variable; a plain parameter given for a `Taylor` number type is a
constant series), as is `C_x` = (3/4)(6/π)^(1/3). Built by [`mpw91_x`](@ref).
"""
struct MPW91Exchange{T, V} <: AbstractGGA{T}
    b::T
    c::T
    d::V
    β::T
    thresholds::Thresholds{V}
    MPW91Exchange{T}(b, c, d, β, thresholds) where {T} = new{T, _value_type(T)}(
        _to_number_type(T, b), _to_number_type(T, c), convert(_value_type(T), d), _to_number_type(T, β), thresholds
    )
end

"""
    mpw91_x(T = Float64)

mPW91 exchange, Libxc's `gga_x_mpw91`: b = 0.00426, d = 3.72, c = 100·X_s² = 25/(6π²)^(2/3) and
β = 5(36π)^(−5/3), with the default thresholds, in the number type `T`. In BigFloat b and d are these
decimals (to 256 bits), in other types their Float64 values converted; c and β are computed in
BigFloat and rounded once to the value type of `T`.
"""
mpw91_x(::Type{T} = Float64) where {T} = MPW91Exchange{T}(
    _mpw91_params(_value_type(T))..., default_thresholds(T, 1.0e-15, 1.0000000000000027e-20, 2.220446049250313e-16)
)

# b, c, d and β of spec section 5.
_mpw91_params(::Type{V}) where {V} = (0.00426, _mpw91_c(V), 3.72, _mpw91_beta(V))
_mpw91_params(::Type{BigFloat}) = (big"0.00426", _MPW91_C_BIG, big"3.72", _MPW91_BETA_BIG)
# c = 25/(6π²)^(2/3) and β = 5(36π)^(−5/3) to 90 digits (computed at 1024 bits) as BigFloat
# constants, and those rounded once to V; named constants in Float32 and Float64, so that building
# the functional (`_widened` in the point loop) does not compute in BigFloat.
const _MPW91_C_BIG = big"1.64553078460205575070979849964175539816475183817148584808984191148467735725153912947552417"
const _MPW91_BETA_BIG = big"0.00189038116669992621307212706745150178431801199119256750274157423003797422472658584559976641"
_mpw91_c(::Type{V}) where {V} = convert(V, _MPW91_C_BIG)
_mpw91_beta(::Type{V}) where {V} = convert(V, _MPW91_BETA_BIG)
_mpw91_c(::Type{Float64}) = _MPW91_C64
_mpw91_c(::Type{Float32}) = _MPW91_C32
_mpw91_beta(::Type{Float64}) = _MPW91_BETA64
_mpw91_beta(::Type{Float32}) = _MPW91_BETA32
const _MPW91_C64 = Float64(_MPW91_C_BIG)
const _MPW91_C32 = Float32(_MPW91_C_BIG)
const _MPW91_BETA64 = Float64(_MPW91_BETA_BIG)
const _MPW91_BETA32 = Float32(_MPW91_BETA_BIG)

# A named constant: a trait method whose body is a literal records no coverage count.
kind(::MPW91Exchange) = _MPW91_KIND
const _MPW91_KIND = :exchange

_with_number_type(f::MPW91Exchange, ::Type{S}) where {S} =
    MPW91Exchange{S}(convert(S, f.b), convert(S, f.c), convert(_value_type(S), f.d), convert(S, f.β), _thresholds_in(S, f.thresholds))
# `mpw91_x` built in S where `f` holds its parameters (`_widened`).
@inline function _widened(f::MPW91Exchange, ::Type{S}) where {S}
    d = mpw91_x(_number_type(f))
    (f.b, f.c, f.d, f.β) === (d.b, d.c, d.d, d.β) || return _with_number_type(f, S)
    w = mpw91_x(S)
    return MPW91Exchange{S}(w.b, w.c, w.d, w.β, _thresholds_in(S, f.thresholds))
end

# Rule 2: restricted input is n_α = n_β = n/2, so a channel at or below n_thr leaves nothing; this
# includes rule 1 (n < n_thr).
@inline _cutoff(f::MPW91Exchange, ρ::Real, σ::Real) = ρ / 2 <= f.thresholds.density
# Rule 1: the exact sum n_α + n_β below n_thr (`_sum_below`).
@inline _cutoff(f::MPW91Exchange, ρ::Tuple, σ::Tuple) = _sum_below(ρ[1], ρ[2], f.thresholds.density)

# 10⁻⁶/C_x, the coefficient of p^(d/2) in the denominator of (E2a): in Float32 and Float64 the value
# computed in 1024-bit BigFloat and rounded once; in other types computed in the type.
@inline _mpw91_cp(::Type{R}) where {R} = inv(convert(R, 1000000) * _lda_x_cx(R))
@inline _mpw91_cp(::Type{Float64}) = _MPW91_CP64
@inline _mpw91_cp(::Type{Float32}) = _MPW91_CP32
const _MPW91_CP_BIG = setprecision(() -> inv(1000000 * (3 / big(4)) * cbrt(6 / big(π))), BigFloat, 1024)
const _MPW91_CP64 = Float64(_MPW91_CP_BIG)
const _MPW91_CP32 = Float32(_MPW91_CP_BIG)

# Whether `R` selects among the forms of a channel term (`_mpw91_term`): the IEEE types. In a type of
# runtime precision (BigFloat) every input takes the form of `_mpw91_small` with `_mpw91_pow`.
@inline _mpw91_forms(::Type{T}) where {T} = _MPW91_NO_FORMS
@inline _mpw91_forms(::Type{<:Union{Float32, Float64}}) = _MPW91_FORMS
# Named constants, as `_FLOAT32_MAX_ORDER` (driver.jl), so that these lines record a coverage count.
const _MPW91_FORMS = true
const _MPW91_NO_FORMS = false

# p_l(K): a channel with p = σ_σσ/n_σ^(8/3) above it takes, at order K, the form of `_mpw91_large`.
# Below 2^38, p^(d/2) ≤ 2^70.7 is finite in Float32 and Float64 and the coefficient
# c_K ≈ h(p₀)·p₀^(−K) of `_b88_h` stays above 2^(−400) to order 10; `_mpw91_large` has no coefficient
# that leaves the range up to s²_max, and needs exp(−cp) below eps (p ≥ 52). From order 3 the
# coefficients of `_mpw91_small` lose digits as p grows (at n = 1 and 1e-10, the largest relative
# error of an entry in Float64 against BigFloat at p = 2^6 to 2^40: 5e-13 at order 4, 8e-10 at 7,
# 6e-8 at 10; `_mpw91_large` at the same points 2e-14, 3e-11, 2e-9), so there p_l is 2^6.
@inline _mpw91_large_p(::Type{R}, ::Val{K}) where {R, K} = convert(R, K <= 2 ? 0x1p38 : 0x1p6)

# Whether a channel at the raised values n and σ_σσ takes the form of `_mpw91_large` at order K.
@inline _mpw91_large_at(::Val{K}, n::R, σ::R) where {K, R} = _mpw91_forms(R) & (σ > _mpw91_large_p(R, Val(K)) * _pow8(fast_cbrt(n)))

# Whether a channel at the raised values n and σ_σσ takes, at order K ≥ 2, the scaled form of p^(d/2)
# (`_mpw91_pow_scaled`) and a σ seed below the default (`_mpw91_sigma_seed`). At the default seeds
# the order-k coefficient of p^(d/2) is about C(d/2, k)·p₀^(d/2 − k)·c₆^k (the σ coefficient of p at
# the default seed is at most c₆ = 4(6π²)^(2/3) < 2^6 where p₀ < 1), which reaches e multiplied by
# about 10⁻⁶·n^(4/3); with log₂ p₀ ≥ e_σ − (8/3)(e_n + 1) from the exponents e of the values, the
# test is that the log₂ of that size can exceed 2^880, or that p₀ can be below 2^(−950), where its
# value has lost bits to underflow; and that p₀ is below 2^(−30) (log₂ p₀ < −30 − 8/3), where the
# form of `_mpw91_low` neglects only terms below 2^(−70) of those it keeps. Above that p₀ the size is
# at most 2^(4/3·382 + 8.14·33 + 60) < 2^840 at n_max. Free of calls, for `_seeds_raised`.
@inline function _mpw91_low_at(f::MPW91Exchange, ::Val{K}, n::R, σ::R) where {K, R}
    (_mpw91_forms(R) & (K >= 2)) || return false
    en = _exponent2(n)
    lp = _exponent2(σ) - (8 * en + 8) / 3
    h = convert(R, f.d) / 2
    lc = (4 * en + 4) / 3 - (K - h) * lp + 6 * K
    return (lp < -33) & ((lc > 880) | (lp < -950))
end

# The term n_σ^(4/3)·C_x·F of a channel, e_σ = −(this). With `Val(true)` the form is chosen per
# channel (`_mpw91_large_at`, `_mpw91_low_at` on the values); with `Val(false)` (the default path of
# `_energy_density_default`) every channel takes the form of `_mpw91_small` with `_mpw91_pow`.
@inline function _mpw91_term(f::MPW91Exchange, n::Taylor{N, K}, σ::Taylor{N, K}, form::Val) where {N, K}
    R = typeof(value(n))
    p = _reduced_gradient2(n, σ, one(R))
    if form isa Val{true}
        _mpw91_large_at(Val(K), value(n), value(σ)) && return _mpw91_large(f, n, σ)
        _mpw91_low_at(f, Val(K), value(n), value(σ)) && return _mpw91_low(f, n, p, σ)
    end
    return _mpw91_small(f, n, p, _mpw91_pow(f, p))
end

# Plain inputs (`energy_density` of a functional with a `Taylor` parameter).
@inline function _mpw91_term(f::MPW91Exchange, n::Real, σ::Real, ::Val)
    _mpw91_large_at(Val(0), n, σ) && return _mpw91_large(f, n, σ)
    return _mpw91_small(f, n, _reduced_gradient2(n, σ, one(typeof(n))), _mpw91_pow(f, _reduced_gradient2(n, σ, one(typeof(n)))))
end

# (E2a) times C_x·n^(4/3), with P = p^(d/2): n^(4/3)·(C_x·A + N)/(A + (10⁻⁶/C_x)·P), A = 1 + 6b·p·h(p),
# N = p·(β − (b − β)·expm1(−cp)). g = p·h(p) with h = `_b88_h`, so no series passes through √σ_σσ.
# The numerator and the denominator are sums of nonnegative terms.
@inline function _mpw91_small(f::MPW91Exchange, n, p, P)
    R = typeof(value(p))
    b, β = f.b, f.β
    A = 1 + (6 * b) * (p * _b88_h(p))
    N = p * (β - (b - β) * _mpw91_expm1(-(f.c * p)))
    return _pow43(n) * ((_lda_x_cx(R) * A + N) / (A + _mpw91_cp(R) * P))
end

# expm1(a) for a = −cp, and the constant −1 for a < −85 (spec section 7: exp(−cp) and every
# derivative taken as 0 where cp > 85; there (cp)^k·exp(−cp)/k!, k ≤ 10, is below 2.4e-18, under eps
# of the term β·p that remains). The argument of `fast_expm1` is raised to −85, inside its domain in
# Float32 and Float64.
@inline function _mpw91_expm1(a)
    lo = convert(typeof(value(a)), -85)
    far = value(a) < lo
    t = fast_expm1(ifelse(far, zero(a) + lo, a))
    return ifelse(far, zero(t) - 1, t)
end

# p^(d/2) as a power series in p whose coefficients C(d/2, k)·p₀^(d/2 − k) are formed from
# t = p₀^(d/2 − 1) = exp((d/2 − 1)·log p₀): p₀·t, (d/2)·t and the recurrence by 1/p₀ from order 2. The
# logarithm takes p₀ raised to floatmin, where p₀ underflows (Float32 at the σ floor): there the
# value and the order-1 coefficient are below eps of the terms of order 0 and 1 they enter, and
# orders from 2 take `_mpw91_pow_scaled` or are evaluated in Float64.
@inline function _mpw91_pow(f::MPW91Exchange, p::Taylor{N, K, M, T}) where {N, K, M, T}
    p0 = value(p)
    h = convert(T, f.d) / 2
    t = fast_exp((h - 1) * fast_log(max(p0, floatmin(T))))
    return compose(p, _mpw91_pow_coefficients(t, p0, h, Val(K)), one(T))
end
@inline function _mpw91_pow(f::MPW91Exchange, p::Real)
    h = convert(typeof(p), f.d) / 2
    return ifelse(p > 0, fast_exp(h * fast_log(max(p, floatmin(typeof(p))))), zero(p))
end

@generated function _mpw91_pow_coefficients(t::T, p0::T, h::T, ::Val{K}) where {T, K}
    d = [Symbol(:d, k) for k in 0:K]
    body = Expr(:block, Expr(:meta, :inline), :($(d[1]) = t * p0))
    K >= 1 && push!(body.args, :($(d[2]) = h * t))
    K >= 2 && push!(body.args, :(r = inv(p0)))
    for k in 2:K
        push!(body.args, :($(d[k + 1]) = $(d[k]) * ((h - $(k - 1)) / $k) * r))
    end
    push!(body.args, Expr(:tuple, d...))
    return body
end

# The term of `_mpw91_small` where p₀ < 2^(−30) (`_mpw91_low_at`): with Q = (C_x·A + N)/A and
# ε = (10⁻⁶/C_x)·P/A < 2^(−70), n^(4/3)·Q/(1 + ε) = Q·(n^(4/3) − (10⁻⁶/C_x)·W/A) + O(ε²) with
# W = n^(4/3)·P (`_mpw91_pow_scaled`), the O(ε²) part below 2^(−70) of the ε part in every
# coefficient. P alone may underflow where W, and the entries it reaches, do not.
@inline function _mpw91_low(f::MPW91Exchange, n::Taylor{N, K, M, T}, p, σ) where {N, K, M, T}
    b, β = f.b, f.β
    A = 1 + (6 * b) * (p * _b88_h(p))
    N′ = p * (β - (b - β) * _mpw91_expm1(-(f.c * p)))
    iA = inv(A)
    return ((_lda_x_cx(T) * A + N′) * iA) * (_pow43(n) - (_mpw91_cp(T) * _mpw91_pow_scaled(f, n, σ)) * iA)
end

# W = n^(4/3)·p^(d/2) = n^(4/3)·(σ/n^(8/3))^(d/2) of a channel as the series
# σ^(d/2)·(n/n₀)^(4/3 − 4d/6), with the value n₀^(4/3)·p₀^(d/2) in the σ factor: its coefficients
# C(d/2, k)·n₀^(4/3)·p₀^(d/2)·(s/σ₀)^k, s the σ coefficient of the variable, are formed as
# exp(log(n₀^(4/3)·p₀^(d/2)) + k·log(s/σ₀)), each in range wherever the coefficient itself is,
# although p₀, s/σ₀ or p₀^(d/2) alone may not be (a σ at the floor at a large density).
@inline function _mpw91_pow_scaled(f::MPW91Exchange, n::Taylor{N, K, M, T}, σ::Taylor{N, K}) where {N, K, M, T}
    h = convert(T, f.d) / 2
    lσ = fast_log(value(σ))
    ln = fast_log(value(n))
    s = _mpw91_linear(σ)
    lr = fast_log(s) - lσ
    l0 = h * (lσ - 8 * ln / 3) + 4 * ln / 3
    d = ntuple(i -> _mpw91_binomial(h, i - 1) * _mpw91_exp(l0 + (i - 1) * lr), Val(K + 1))
    return compose(σ, d, inv(s)) * power_series(n, convert(T, 4) / 3 - 8 * h / 3, one(T))
end

# The coefficient of the one variable of a seeded input (its seed scale).
@inline function _mpw91_linear(a::Taylor{N, K, M}) where {N, K, M}
    count_ones(M) == 1 || throw(ArgumentError("PureXC: _mpw91_linear needs a series in one variable"))
    return abs(a.c[2])
end

# C(h, k) = h(h − 1)⋯(h − k + 1)/k!.
@inline function _mpw91_binomial(h::T, k::Int) where {T}
    c = one(T)
    for j in 1:k
        c *= (h - (j - 1)) / j
    end
    return c
end

# exp(x), with 0 below −D and Inf above D (D of `_seed_exp_bound`).
@inline function _mpw91_exp(x::T) where {T}
    D = _seed_exp_bound(T)
    return ifelse(x > D, convert(T, Inf), ifelse(x < -D, zero(T), fast_exp(clamp(x, -D, D))))
end

# The form for large p (spec section 7, "Large p"): (E2a) with numerator and denominator divided by
# p, every power written in the per-channel s² = y = p/c₆ (c₆ = 4(6π²)^(2/3) = 1/X_s²), which stays
# finite up to s²_max where p does not:
#     C_x·F = [C_x·(1/p + 6b·h) + b] / [1/p + 6b·h + (10⁻⁶/C_x)·c₆^(d/2 − 1)·y^(d/2 − 1)],
# with 1/p = 1/(c₆·y), h = h(p) and N/p = b (exp(−cp) = 0 above p = 85/c). The series are those of
# ŷ = y/y₀ = (σ/σ₀)·(n/n₀)^(−8/3), whose coefficients stay of the size of the seeds' relative
# steps where those of y would exceed floatmax (y₀ near s²_max), and every coefficient of h is
# formed relative to y₀ (`_mpw91_h_scaled`), so none underflows where h's own coefficients would.
@inline function _mpw91_large(f::MPW91Exchange, n::Taylor{N, K, M, T}, σ::Taylor{N, K}) where {N, K, M, T}
    c6 = _pbe_x_c6(T)
    n0, σ0 = value(n), value(σ)
    y0 = _reduced_gradient2(n0, σ0, c6)
    yr = (σ * inv(σ0)) * power_series(n, -convert(T, 8) / 3, one(T))
    h = convert(T, f.d) / 2
    ly = fast_log(y0)
    q = inv(c6) / y0
    ip = compose(yr, ntuple(i -> isodd(i) ? q : -q, Val(K + 1)), one(T))
    H = compose(yr, _mpw91_h_scaled(q, ly, c6, Val(K)), one(T))
    Y = power_series(yr, h - 1, fast_exp((h - 1) * ly))
    return _pow43(n) * _mpw91_large_ratio(f, T, ip, H, Y)
end

@inline function _mpw91_large(f::MPW91Exchange, n::R, σ::R) where {R <: Real}
    c6 = _pbe_x_c6(R)
    y = _reduced_gradient2(n, σ, c6)
    h = convert(R, f.d) / 2
    ly = fast_log(y)
    q = inv(c6) / y
    H = _mpw91_h_scaled(q, ly, c6, Val(0))[1]
    return _pow43(n) * _mpw91_large_ratio(f, R, q, H, fast_exp((h - 1) * ly))
end

@inline function _mpw91_large_ratio(f::MPW91Exchange, ::Type{R}, ip, H, Y) where {R}
    c6 = _pbe_x_c6(R)
    h = convert(R, f.d) / 2
    G = ip + (6 * f.b) * H
    return (_lda_x_cx(R) * G + f.b) / (G + (_mpw91_cp(R) * fast_exp((h - 1) * fast_log(c6))) * Y)
end

# The coefficients ĥ_j = c_j·p₀^j, j = 0, …, K, of h at p₀ = c₆·y₀ (c_j of `_b88_h`), from q = 1/p₀ and
# log y₀: ĥ₀ = sinh⁻¹(√p₀)/√p₀ with sinh⁻¹(√p₀) = log y₀/2 + log √c₆ + log1p(√(1 + q)),
# ĥ₁ = (1/(√p₀·√(1 + q)) − ĥ₀)/2, and the recurrence of `_b88_h_recurrence` multiplied by p₀^(j+1):
# 4(1 + q)(j + 1)(j + 2)·ĥ_{j+2} = −(j + 1)(4j(2 + q) + 8 + 6q)·ĥ_{j+1} − (2j + 1)²·ĥ_j.
@generated function _mpw91_h_scaled(q::T, ly::T, c6::T, ::Val{K}) where {T, K}
    c = [Symbol(:c, j) for j in 0:K]
    body = Expr(:block, Expr(:meta, :inline))
    push!(
        body.args, quote
            r = fast_sqrt(1 + q)
            sp = fast_sqrt(c6) * fast_exp(ly / 2)
            $(c[1]) = (ly / 2 + fast_log(c6) / 2 + fast_log1p(r)) / sp
        end
    )
    K >= 1 && push!(body.args, :($(c[2]) = (inv(sp * r) - $(c[1])) / 2))
    K >= 2 && push!(body.args, :(dd = 4 * (1 + q)))
    for j in 0:(K - 2)
        push!(
            body.args,
            :($(c[j + 3]) = (-$(j + 1) * ($(4j) * (2 + q) + 8 + 6 * q) * $(c[j + 2]) - $((2j + 1)^2) * $(c[j + 1])) / ($((j + 1) * (j + 2)) * dd))
        )
    end
    push!(body.args, Expr(:tuple, c...))
    return body
end

# (E3): e(n, σ) = 2·e_σ(n/2, σ/4), with σ raised to the floor σ_thr² first (rule 3). The channel n/2
# is raised to n_thr only to keep fast_cbrt in its domain; every point that the raise moves is cut
# off. Halving n and quartering σ are exact.
@inline _energy_density(f::MPW91Exchange, ρ, σ) = _mpw91_energy(f, ρ, σ, Val(true))
@inline function _mpw91_energy(f::MPW91Exchange, ρ, σ, form::Val)
    g = _raise(σ, f.thresholds.sigma_floor)
    return -2 * _mpw91_term(f, _raise(ρ / 2, f.thresholds.density), g / 4, form)
end

# (E4): e = e_α(n_α, σ_αα) + e_β(n_β, σ_ββ); σ_αβ does not enter.
@inline _mpw91_energy(f::MPW91Exchange, ρ::Tuple, σ::Tuple, form::Val) =
    -(_mpw91_channel(f, ρ[1], σ[1], form) + _mpw91_channel(f, ρ[2], σ[3], form))

# The term of a channel, or zero for n_σ ≤ n_thr (rule 2), with σ_σσ raised to the floor (rule 3).
# The channel is raised to n_thr first so that fast_cbrt stays in its domain where the term is
# discarded.
@inline function _mpw91_channel(f::MPW91Exchange, ρσ, σσ, form::Val)
    thr = f.thresholds
    t = _mpw91_term(f, _raise(ρσ, thr.density), _raise(σσ, thr.sigma_floor), form)
    return ifelse(value(ρσ) <= thr.density, zero(t), t)
end

# The default path of `xc_evaluate!` (`_derivatives_default`) evaluates every channel at
# `_mpw91_small` with `_mpw91_pow` and the default seeds; `_seeds_raised` is true wherever a channel
# above n_thr takes another form or seed (`_mpw91_large_at`, `_mpw91_low_at`), which those points
# reach again through `_derivatives_at`.
@inline _may_raise(::MPW91Exchange, ::Type{<:Union{Float32, Float64}}, ::Val) = _MPW91_FORMS
@inline _default_seed_scales(f::MPW91Exchange, k::Val, ρ, σ) = _exchange_seed_scales(f, k, ρ, σ)
@inline _derivatives_default(f::MPW91Exchange, k::Val, ρ, σ) = _gga_derivatives_default(f, k, ρ, σ)
@inline _energy_density_default(f::MPW91Exchange, ρ, σ) = (_mpw91_energy(f, ρ, σ, Val(false)), false)

# At the points where `_seeds_raised` holds, `_mpw91_term` chooses among three forms per channel,
# which keeps a loop over those points scalar from order 1; at order 0 the vector test pass of the
# raised pass costs less than the test in the scalar loop (measured on all-raised arrays).
@inline _raised_scalar(::MPW91Exchange, ::Val{K}, ::Type) where {K} = K >= 1

# The raised values of the restricted channel and of the polarized channels, as `_mpw91_energy`
# forms them.
@inline _mpw91_values(f::MPW91Exchange, ρ::R, σ::R) where {R} =
    (max(ρ / 2, convert(R, f.thresholds.density)), max(σ, convert(R, f.thresholds.sigma_floor)) / 4)
@inline _mpw91_values(f::MPW91Exchange, ρ::R, σ::R, ::Val{:channel}) where {R} =
    (max(ρ, convert(R, f.thresholds.density)), max(σ, convert(R, f.thresholds.sigma_floor)))

@inline _mpw91_flag(f::MPW91Exchange, k::Val, v::NTuple{2}) = _mpw91_large_at(k, v...) | _mpw91_low_at(f, k, v...)

@inline function _seeds_raised(f::MPW91Exchange, k::Val, ρ::Real, σ::Real)
    R = _result_type(f, ρ, σ)
    return _mpw91_flag(f, k, _mpw91_values(f, convert(R, ρ), convert(R, σ)))
end
@inline function _seeds_raised(f::MPW91Exchange, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real})
    R = _result_type(f, ρ, σ)
    t = f.thresholds.density
    a, b = convert(R, ρ[1]), convert(R, ρ[2])
    fa = _mpw91_flag(f, k, _mpw91_values(f, a, convert(R, σ[1]), Val(:channel)))
    fb = _mpw91_flag(f, k, _mpw91_values(f, b, convert(R, σ[3]), Val(:channel)))
    return ((a > t) & fa) | ((b > t) & fb)
end

# The seeds of `_exchange_seed_scales`, with the σ seed of a channel that `_mpw91_low_at` selects
# lowered by `_mpw91_sigma_seed`.
@inline function _seed_scales(f::MPW91Exchange, k::Val, ρ::R, σ::R) where {R}
    s = _exchange_seed_scales(f, k, ρ, σ)
    return (s[1], _mpw91_sigma_seed(f, k, _mpw91_values(f, ρ, σ)..., s[2], convert(R, 4)))
end
@inline function _seed_scales(f::MPW91Exchange, k::Val, ρ::NTuple{2, R}, σ::NTuple{3, R}) where {R}
    s = _exchange_seed_scales(f, k, ρ, σ)
    t = f.thresholds.density
    sa = ifelse(ρ[1] > t, _mpw91_sigma_seed(f, k, _mpw91_values(f, ρ[1], σ[1], Val(:channel))..., s[3], one(R)), s[3])
    sb = ifelse(ρ[2] > t, _mpw91_sigma_seed(f, k, _mpw91_values(f, ρ[2], σ[3], Val(:channel))..., s[5], one(R)), s[5])
    return (s[1], s[2], sa, s[4], sb)
end

# Float32 at the orders evaluated in Float32: a point where a channel above n_thr takes the form of
# `_mpw91_large` is evaluated in Float64 (the functional `_widened`) and each output rounded once.
# There e varies as n^(4/3)·y^(1 − d/2), so at a small density its normalized coefficients fall below
# floatmin(Float32) where the entries are normal, and y^(d/2 − 1) = exp((d/2 − 1)·log y) carries the
# rounding of its argument, up to 0.86·log(2^127) = 76 eps(Float32).
@inline function _derivatives_at(f::MPW91Exchange{Float32}, ::Val{K}, ρ::Real, σ::Real) where {K}
    R = _result_type(f, ρ, σ)
    n, g = convert(R, ρ), convert(R, σ)
    _mpw91_large_at(Val(K), _mpw91_values(f, n, g)...) &&
        return _outputs_in(R, _derivatives_at(_widened(f, Float64), Val(K), Float64(n), Float64(g)))
    return _derive(f, Val(K), Val(1), Val(1), (n, g), _seed_scales(f, Val(K), n, g))
end

@inline function _derivatives_at(f::MPW91Exchange{Float32}, ::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) where {K}
    R = _result_type(f, ρ, σ)
    r = (convert(R, ρ[1]), convert(R, ρ[2]))
    g = (convert(R, σ[1]), convert(R, σ[2]), convert(R, σ[3]))
    t = f.thresholds.density
    wa = (r[1] > t) & _mpw91_large_at(Val(K), _mpw91_values(f, r[1], g[1], Val(:channel))...)
    wb = (r[2] > t) & _mpw91_large_at(Val(K), _mpw91_values(f, r[2], g[3], Val(:channel))...)
    (wa | wb) && return _outputs_in(R, _derivatives_at(_widened(f, Float64), Val(K), Float64.(r), Float64.(g)))
    return _derive(f, Val(K), Val(2), Val(3), (r..., g...), _seed_scales(f, Val(K), r, g))
end

# The σ seed of a channel at the raised values n and σ_σσ, with the default seed s; `w` is the
# factor between the input σ and σ_σσ (4 restricted, 1 polarized). Where `_mpw91_low_at` holds, the
# seed is lowered to at most the one at which the order-K coefficient of the p^(d/2) term of e,
# about C_x·(10⁻⁶/C_x)·|C(d/2, K)|·n^(4/3)·p₀^(d/2)·(s/(w·σ₀))^K, is 2^600, and to at least floatmin;
# the coefficients of lower orders are smaller, and those of the other terms of e, which vary with σ
# through p, fall with the seed. Elsewhere it is s.
@inline function _mpw91_sigma_seed(f::MPW91Exchange, k::Val{K}, n::R, σ::R, s::R, w::R) where {K, R}
    _mpw91_low_at(f, k, n, σ) || return s
    h = convert(R, f.d) / 2
    ln, lσ = fast_log(n), fast_log(σ)
    lw = 600 * log(convert(R, 2)) - fast_log(abs(_mpw91_binomial(h, K)) * inv(convert(R, 1000000))) - 4 * ln / 3 - h * (lσ - 8 * ln / 3)
    cap = w * σ * fast_exp(clamp(lw / K, -_seed_exp_bound(R), _seed_exp_bound(R)))
    return max(min(s, cap), floatmin(R))
end

# Measured per entry by `test/scans/point_float32_order.jl`: in pure Float32 every entry of orders 0
# and 1 stays within its bound (at most 0.66 of it). At order 2 v2rho2 at n = 2, σ = 0 is −Inf against
# −0.207, from the coefficients of p^(d/2) at p₀ formed from σ at the Float32 floor (spec section 7,
# "Float32 at the σ floor"). Orders from 2 are evaluated in Float64, where p₀ and those coefficients
# stay in range. A named constant, as `_FLOAT32_MAX_ORDER` (driver.jl).
_float32_max_order(::Type{<:MPW91Exchange}) = _MPW91_FLOAT32_MAX_ORDER
const _MPW91_FLOAT32_MAX_ORDER = 1

"""
    _mpw91_x_s2_max(R, Val(K))

s²_max(R, K), the largest PBE reduced gradient s_σ² of a channel (restricted: s²) that `mpw91_x`
accepts at order `K` in the type `R`, a power of two: `2^_MPW91_X_S2_EXPONENT_FLOAT32[K + 1]` in
Float32, `2^_MPW91_X_S2_EXPONENT_FLOAT64[K + 1]` in Float64 and the other types: the largest power
of two below floatmax(R), as for `pbe_x`. Measured by `test/scans/gga_domain.jl` (modes `mpw91-…`):
at every order 0 to 10, every output is within its bound (1e-6 in Float64, `float32_bound` in
Float32) against BigFloat at s² = 2^q for q from −64 to exponent(floatmax(R)) in steps of 8, at
densities from 1e-15 to n_max, restricted and at (3n/4, n/4); the largest error over its bound is
6.3e-4 in Float64 (order 10) and 0.998 in Float32 (a once-rounded Float64 evaluation). Orders above
10 take the order-10 value.
"""
_mpw91_x_s2_max(::Type{R}, ::Val{K}) where {R, K} = ldexp(one(R), _MPW91_X_S2_EXPONENT_FLOAT64[min(K, 10) + 1])
_mpw91_x_s2_max(::Type{Float32}, ::Val{K}) where {K} = ldexp(1.0f0, _MPW91_X_S2_EXPONENT_FLOAT32[min(K, 10) + 1])

const _MPW91_X_S2_EXPONENT_FLOAT32 = (127, 127, 127, 127, 127, 127, 127, 127, 127, 127, 127)
const _MPW91_X_S2_EXPONENT_FLOAT64 = (1023, 1023, 1023, 1023, 1023, 1023, 1023, 1023, 1023, 1023, 1023)

_exchange_s2_max(::MPW91Exchange, ::Type{R}, k::Val) where {R} = _mpw91_x_s2_max(R, k)
_check_gga_domain(f::MPW91Exchange, k::Val, ρ::Real, σ::Real) = _check_exchange_domain(f, k, ρ, σ)
_check_gga_domain(f::MPW91Exchange, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) = _check_exchange_domain(f, k, ρ, σ)
@inline _gga_domain_ok(f::MPW91Exchange, k::Val, ρ::Real, σ::Real) = _exchange_domain_ok(f, k, ρ, σ)
@inline _gga_domain_ok(f::MPW91Exchange, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) = _exchange_domain_ok(f, k, ρ, σ)

# The interleave count of the polarized order-0 loop in Float64 on vectors wider than 128 bits: the
# plain loop. This kernel's plain loop already spills vector registers, and four interleaved chains
# cost 1.6 to 2.8 % more time on AVX-512 (the Float32 loop gains from them).
_wide_interleave(::MPW91Exchange{Float64}, ::Val{0}, ::Val{2}) = Val(1)
