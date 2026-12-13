# Perdew 1986 gradient-corrected correlation, from the spec `gga/gga_c_p86.md`. Equation labels
# (E1)–(E6) are those of the spec.

"""
    P86Correlation{T}(a, b, α, β, γ, δ, ftilde, pz, thresholds)

Perdew 1986 correlation, Libxc's `gga_c_p86`: the uniform-gas correlation `pz` (a
[`PZ81Correlation`](@ref)) plus the gradient term exp(−Φ)·C(n)·σ_tot/(d(ζ)·n^(4/3)) of (E1), with
C(n) = a + (b + α r_s + β r_s²)/(1 + γ r_s + δ r_s² + 10⁴β r_s³) and Φ = f̃_P·(a + b)/C·√σ_tot/n^(7/6),
`ftilde` = f̃_P. The seven parameters are in the number type `T`; `pz` and the thresholds are in its
value type `V` (`T` itself, or the coefficient type of a `Taylor` number type, so that a parameter
can be a series variable; a plain parameter given for a `Taylor` number type is a constant series).
The ε_ζ of rule 4, in f(ζ) and in d(ζ), is `thresholds.zeta`; the thresholds of `pz` are not used.
Built by [`p86_c`](@ref).
"""
struct P86Correlation{T, V} <: AbstractGGA{T}
    a::T
    b::T
    α::T
    β::T
    γ::T
    δ::T
    ftilde::T
    pz::PZ81Correlation{V}
    thresholds::Thresholds{V}
    P86Correlation{T}(a, b, α, β, γ, δ, ftilde, pz, thresholds) where {T} = new{T, _value_type(T)}(
        _to_number_type(T, a), _to_number_type(T, b), _to_number_type(T, α), _to_number_type(T, β),
        _to_number_type(T, γ), _to_number_type(T, δ), _to_number_type(T, ftilde), pz, thresholds,
    )
end

"""
    p86_c(T = Float64)

P86 correlation, Libxc's `gga_c_p86`: a = 0.001667, b = 0.002568, α = 0.023266, β = 7.389e-6,
γ = 8.723, δ = 0.472 and `f̃_P` = 1.745·0.11 = 0.19195, on [`lda_c_pz`](@ref), with the default
thresholds, in the number type `T`. In BigFloat the parameters are these decimals (to 256 bits),
in other types their Float64 values converted.
"""
p86_c(::Type{T} = Float64) where {T} = P86Correlation{T}(
    _p86_params(T)..., lda_c_pz(T),
    default_thresholds(T, 1.0e-15, 1.0000000000000027e-20, 2.220446049250313e-16),
)

# a, b, α, β, γ, δ and f̃_P of spec section 5.
_p86_params(::Type{T}) where {T} = (0.001667, 0.002568, 0.023266, 7.389e-6, 8.723, 0.472, 0.19195)
_p86_params(::Type{BigFloat}) =
    (big"0.001667", big"0.002568", big"0.023266", big"7.389e-6", big"8.723", big"0.472", big"0.19195")

# Measured per entry by `test/scans/point_float32_order.jl`: in pure Float32 every entry of orders 0
# and 1 stays within its bound (at most 0.51 of it). At order 2 an entry is far outside: v2sigma2 at
# (2.1474836f9, 2.1474837f8), σ = 0 (raised to the floor), 1.2e7 eps(Float32) against its bound of 72,
# where the gradient term itself, about 1e-53, is below floatmin(Float32). Orders from 2 are
# evaluated in Float64. A named constant, as `_FLOAT32_MAX_ORDER` (driver.jl).
_float32_max_order(::Type{<:P86Correlation}) = _P86_FLOAT32_MAX_ORDER
const _P86_FLOAT32_MAX_ORDER = 1

# A named constant, as `_FLOAT32_MAX_ORDER` (driver.jl).
kind(::P86Correlation) = _P86_KIND
const _P86_KIND = :correlation

_with_number_type(f::P86Correlation, ::Type{S}) where {S} = P86Correlation{S}(
    convert(S, f.a), convert(S, f.b), convert(S, f.α), convert(S, f.β), convert(S, f.γ), convert(S, f.δ),
    convert(S, f.ftilde), _with_number_type(f.pz, S), _thresholds_in(S, f.thresholds),
)
# `p86_c` built in S where `f` holds its parameters, those of its `lda_c_pz` included (`_widened`);
# the thresholds of `f` are kept.
@inline function _widened(f::P86Correlation, ::Type{S}) where {S}
    d = p86_c(_number_type(f))
    ((f.a, f.b, f.α, f.β, f.γ, f.δ, f.ftilde) === (d.a, d.b, d.α, d.β, d.γ, d.δ, d.ftilde) && (f.pz.U, f.pz.P) === (d.pz.U, d.pz.P)) ||
        return _with_number_type(f, S)
    w = p86_c(S)
    return P86Correlation{S}(w.a, w.b, w.α, w.β, w.γ, w.δ, w.ftilde, w.pz, _thresholds_in(S, f.thresholds))
end

# Rule 1: the total density below n_thr (strict), restricted and polarized; polarized, the exact sum
# n_α + n_β (`_sum_below`). Restricted input is not raised and has no per-channel cutoff.
@inline _cutoff(f::P86Correlation, ρ::Real, σ::Real) = ρ < f.thresholds.density
@inline _cutoff(f::P86Correlation, ρ::Tuple, σ::Tuple) = _sum_below(ρ[1], ρ[2], f.thresholds.density)

"""
    _p86_C(f, rs)

C(n) of (E2) at the Seitz radius `rs` (a number or a `Taylor`).
"""
@inline _p86_C(f::P86Correlation, rs) = ((q, D) = _p86_C_parts(f, rs); q * inv(D))

# C = q/D of (E2): q = a·D + (b + α r_s + β r_s²) and D = 1 + γ r_s + δ r_s² + 10⁴β r_s³, so that
# C and C(∞)/C each take one inverse of a series.
@inline function _p86_C_parts(f::P86Correlation, rs)
    rs2 = rs * rs
    D = ((1 + f.γ * rs) + f.δ * rs2) + (10000 * f.β) * (rs2 * rs)
    return f.a * D + ((f.b + f.α * rs) + f.β * rs2), D
end

# x^(5/3), with the value x·∛x², as one power series for a `Taylor`.
@inline _pow53(x::Real) = x * _pow23(x)
@inline _pow53(x::Taylor) = power_series(x, convert(typeof(value(x)), 5) / 3, _pow53(value(x)))

# (1 + x)^(5/3) for d(ζ), or the constant ε_ζ^(5/3) with no series part where the value of 1 + x, a
# u± of `_zeta_parts`, is below ε_ζ (rule 4, strict: at u± == ε_ζ the factor is kept). The argument
# is raised to ε_ζ first so that fast_cbrt stays in its domain where the result is discarded.
@inline function _p86_pow53(y, εζ)
    x = _raise(y, εζ)
    t = _pow53(x)
    return ifelse(value(y) < εζ, zero(t) + _pow53(εζ), t)
end

# d(ζ)² = (u₊^(5/3) + u₋^(5/3))/2 of (E4), with the factors `p` = 1 + ζ and `m` = 1 − ζ of
# `_zeta_factors` and rule 4 at the threshold εζ.
@inline _p86_d2(p, m, εζ) = (_p86_pow53(p, εζ) + _p86_pow53(m, εζ)) / 2

"""
    _p86_d(up, um, εζ)

d(ζ) = [(u₊^(5/3) + u₋^(5/3))/2]^(1/2) of (E4) at the factors `up` = 1 + ζ and `um` = 1 − ζ
(numbers, or `Taylor`s whose values are u± of `_zeta_parts`), each u±^(5/3) replaced by the
constant ε_ζ^(5/3) where u± < εζ (rule 4).
"""
@inline _p86_d(up, um, εζ) = fast_sqrt(_p86_d2(up, um, εζ))

# x^(−1/2), with the value 1/√x, as one power series for a `Taylor`.
@inline _p86_invsqrt(x::Real) = inv(fast_sqrt(x))
@inline _p86_invsqrt(x::Taylor) = power_series(x, -inv(convert(typeof(value(x)), 2)), _p86_invsqrt(value(x)))

# x times 1/d(ζ), or x itself restricted (d = 1, `nothing`).
@inline _p86_times_dinv(x, ::Nothing) = x
@inline _p86_times_dinv(x, dinv) = x * dinv

# The split of the gradient term between its two forms (spec section 7, Limits): exp(−Φ) as in (E1)
# for Φ ≤ 50, the exponential of its logarithm above.
@inline _p86_phi_split(::Type{R}) where {R} = convert(R, 50)

# 1/√c₀ with c₀ = (3/(4π))^(1/3), the factor of n^(−7/6) = m³·√r_s/√c₀, m = n^(−1/3), r_s = c₀·m.
@inline _p86_isqrt_c0(::Type{R}) where {R} = inv(sqrt(cbrt(3 / (4 * convert(R, π)))))

# The parts of (E1) at the raised total density `n`, its Seitz radius `rs`, the series `nε` of
# n·ε_c^PZ, 1/d(ζ) (`nothing` restricted) and the raised σ_tot `g`: n·ε_c^PZ, the factors K = C·m⁴/d
# and σ_tot of the gradient term, C and 1/d for its logarithm, and Φ. n^(−4/3) = m⁴ and n^(−7/6) =
# m³·√r_s/√c₀ come from m = n^(−1/3), the cube root of r_s, and √r_s, the square root of (E1) of
# `lda_c_pz`; √σ_tot is taken only in Φ, and σ_tot itself is the prefactor of the term: a prefactor
# (√σ_tot)² makes the second σ-derivative a difference of terms of size 1/σ_tot.
@inline function _p86_parts(f::P86Correlation, n, rs, nε, dinv, g)
    R = typeof(value(n))
    m = fast_invcbrt(n)
    r = fast_sqrt(rs)
    q, D = _p86_C_parts(f, rs)
    C = q * inv(D)
    Ci = D * inv(q)
    m2 = m * m
    m3 = m2 * m
    Φ = (((f.ftilde * (f.a + f.b)) * _p86_isqrt_c0(R)) * Ci) * (fast_sqrt(g) * (m3 * r))
    K = _p86_times_dinv(C * (m2 * m2), dinv)
    return (; nε, K, g, C, m, dinv, Φ)
end

# The gradient term σ_tot·K·exp(−Φ) of (E1), form 1, with the exponential's argument raised to
# −50 so that `fast_exp` stays in its domain; where Φ > 50 the result is not used (see
# `_p86_flag`).
@inline function _p86_term(p)
    R = typeof(value(p.Φ))
    return p.g * (p.K * fast_exp(_raise(-p.Φ, -_p86_phi_split(R))))
end

# The parts at a restricted point: the density ρ (n of (E6)), raised to n_thr only to keep the fast
# functions in their domains (every point that the raise moves is cut off), and the raised σ `g`.
@inline function _p86_restricted(f::P86Correlation, ρ, g)
    n = _raise(ρ, f.thresholds.density)
    rs = _seitz_radius(n)
    return _p86_parts(f, n, rs, n * _eps_c(f.pz, rs), nothing, g)
end

# The parts at a polarized point (rule 2): the channels raised to n_thr, r_s, ζ and u± formed from
# them (rule 4 on u± of the raised channels), n_r their sum, and the raised σ_tot `g`; returns the
# parts and n_r.
@inline function _p86_polarized(f::P86Correlation, ρa, ρb, g)
    thr = f.thresholds
    a = _raise(ρa, thr.density)
    b = _raise(ρb, thr.density)
    nr = a + b
    ζ, up, um = _zeta_parts(a, b)
    R = typeof(value(nr))
    εζ = convert(R, thr.zeta)
    rs = _seitz_radius(nr)
    ε = _eps_c(f.pz, rs, ζ, value(up), value(um), εζ)
    p, mm = _zeta_factors(ζ, value(up), value(um))
    dinv = _p86_invsqrt(_p86_d2(p, mm, εζ))
    return _p86_parts(f, nr, rs, nr * ε, dinv, g), nr
end

# σ_tot = σ_αα + 2σ_αβ + σ_ββ with σ_αα, σ_ββ raised to the floor (rule 3), raised to the floor
# (rule 5); numbers or `Taylor`s.
@inline function _p86_sigma_total(f::P86Correlation, σ::Tuple)
    fl = f.thresholds.sigma_floor
    return _raise(_sigma_total(_raise(σ[1], fl), σ[2], _raise(σ[3], fl)), fl)
end

# The gradient term in the form its Φ selects: (E1) where Φ ≤ 50; exp(L) above, L = ln σ_tot + ln C
# − ln d − (4/3) ln n − Φ (spec section 7, Limits, form 2 with M = 0). The array path forms the
# term with its scaling 2^(−M) in `_p86_scaled`.
@inline function _p86_term_either(p)
    R = typeof(value(p.Φ))
    value(p.Φ) <= _p86_phi_split(R) && return p.g * (p.K * fast_exp(-p.Φ))
    return fast_exp(_p86_log_term(p))
end

# L = ln T of the gradient term: ln σ_tot + ln C + ln(1/d) + 4 ln m − Φ, m = n^(−1/3).
@inline _p86_log_term(p) = _p86_plus_log_dinv(fast_log(p.g) + fast_log(p.C), p.dinv) + 4 * fast_log(p.m) - p.Φ
@inline _p86_plus_log_dinv(x, ::Nothing) = x
@inline _p86_plus_log_dinv(x, dinv) = x + fast_log(dinv)

# (E1) and (E6) at a restricted point, rules 1 and 3; the energy of `energy_density` and of the
# generic series path.
@inline function _energy_density(f::P86Correlation, ρ, σ)
    p = _p86_restricted(f, ρ, _raise(σ, f.thresholds.sigma_floor))
    return p.nε + _p86_term_either(p)
end

# (E1) at a polarized point, rules 1 to 5: every derivative is that of n_r·ε at the raised channels,
# and the value is n·ε with the caller's n = n_α + n_β (ε = e/n_r).
@inline function _energy_density(f::P86Correlation, ρ::Tuple, σ::Tuple)
    p, nr = _p86_polarized(f, ρ[1], ρ[2], _p86_sigma_total(f, σ))
    e = p.nε + _p86_term_either(p)
    return _p86_caller_value(e, value(ρ[1]) + value(ρ[2]), value(nr))
end

# e with its value n·(e/n_r) for the caller's total density n (the value of e itself where n = n_r).
@inline _p86_caller_value(e::Taylor, n, nr) = _with_value(e, ifelse(n == nr, value(e), n * (value(e) / nr)))
@inline _p86_caller_value(e::Real, n, nr) = ifelse(n == nr, e, n * (e / nr))

# Whether a point takes the second evaluation of `_p86_scaled`: Φ > 50 (form 2), or, from order 1,
# the gradient term T at the total density n is so small that its derivatives are not formed in
# range by `derivatives`. The coefficients of T are of the size of T and, where Φ < 1, those of
# order 2 and above of the size of T·Φ; `derivatives` applies the factors 1/n of the densities
# before those of σ_tot, so for n > 1 a coefficient is first divided by up to n^K. The point is
# flagged where log₂ T + log₂ min(Φ, 1) − K·log₂ max(n, 1), from the exponents, is below that of
# `_coefficient_floor` plus `_P86_FLAG_MARGIN`. A T or Φ of zero or below floatmin has the smallest
# exponent, so it is flagged. Only Float32 and Float64 form the test; other types flag Φ > 50
# alone.
@inline function _p86_flag(::Val{K}, T::R, Φ::R, n::R) where {K, R <: Union{Float32, Float64}}
    lo = _exponent2(abs(T)) + _exponent2(min(Φ, one(R))) - K * _exponent2(max(n, one(R)))
    low = (K >= 1) & (lo < _exponent2(_coefficient_floor(R)) + _P86_FLAG_MARGIN)
    return (Φ > _p86_phi_split(R)) | low
end
@inline _p86_flag(::Val, T::R, Φ::R, n::R) where {R} = Φ > _p86_phi_split(R)
const _P86_FLAG_MARGIN = 16

# The 3-variable derivatives in (n_α, n_β, σ_tot), or (n, σ), as the derivative tuple of the
# five inputs (n_α, n_β, σ_αα, σ_αβ, σ_ββ) in `PureTaylor.multi_indices` order: e depends on the σ
# components only through σ_tot, so each σ_αβ index of a partial derivative contributes the exact
# factor 2 and the σ_αα and σ_ββ indices the factor 1.
@generated function _p86_expand(::Val{K}, d::NTuple{L}) where {K, L}
    pos = Dict(α => j for (j, α) in enumerate(PureTaylor.multi_indices(Val(3), Val(K))))
    length(pos) == L || error("PureXC: $L derivatives given for 3 variables at order $K")
    terms = Any[]
    for α in PureTaylor.multi_indices(Val(5), Val(K))
        j = pos[(α[1], α[2], α[3] + α[4] + α[5])]
        push!(terms, α[4] == 0 ? :(d[$j]) : :($(2^α[4]) * d[$j]))
    end
    return Expr(:block, Expr(:meta, :inline), Expr(:tuple, terms...))
end

# The seeds of the three variables (n_α, n_β, σ_tot) at the inputs ρ in R and the raised σ_tot `g`:
# each density as the ζ-LDAs seed it (`_seed_scales` of zeta_lda.jl: the larger channel at the total
# n_r of the raised channels, the smaller at max(min(2n_σ, n_r), ε_ζ·n_r, m)), and σ_tot at its own
# value, at which the coefficients of √σ_tot and exp(−Φ) are of the size of the term times powers of
# Φ.
@inline function _p86_seeds(f::P86Correlation, ρ::NTuple{2, R}, g::R) where {R}
    t = convert(R, f.thresholds.density)
    a, b = max(ρ[1], t), max(ρ[2], t)
    m = _seed_minimum(R)
    s = max(a + b, m)
    small = max(min(2 * min(a, b), s), s * convert(R, f.thresholds.zeta), m)
    sg = max(g, m)
    return a >= b ? (s, small, sg) : (small, s, sg)
end

@inline function _seed_scales(f::P86Correlation, ::Val, ρ::R, σ::R) where {R}
    n = max(ρ, convert(R, f.thresholds.density), _seed_minimum(R))
    return (n, max(σ, convert(R, f.thresholds.sigma_floor), _seed_minimum(R)))
end

@inline function _seed_scales(f::P86Correlation, ::Val, ρ::NTuple{2, R}, σ::NTuple{3, R}) where {R}
    s = _p86_seeds(f, ρ, _p86_sigma_total(f, σ))
    return (s[1], s[2], s[3], s[3], s[3])
end

@inline _default_seed_scales(f::P86Correlation, k::Val, ρ, σ) = _seed_scales(f, k, ρ, σ)

# The derivatives and the flag of `_p86_flag`, restricted: the energy in (n, σ) at the seeds of
# `_seed_scales`, form 1 of the gradient term.
@inline function _derivatives_default(f::P86Correlation, ::Val{K}, ρ::Real, σ::Real) where {K}
    R = _result_type(f, ρ, σ)
    x = (convert(R, ρ), max(convert(R, σ), convert(R, f.thresholds.sigma_floor)))
    s = _seed_scales(f, Val(K), x...)
    v = _seed(Val(K), x, s)
    p = _p86_restricted(f, v[1], v[2])
    t = _p86_term(p)
    d = derivatives(p.nε + t, map(inv, s))
    cut = _cutoff(f, x...)
    out = _outputs(Val(K), Val(1), Val(1), ntuple(i -> ifelse(cut, zero(d[i]), d[i]), Val(length(d))))
    return out, _p86_flag(Val(K), value(t), value(p.Φ), max(x[1], convert(R, f.thresholds.density)))
end

# The same, polarized: the energy in (n_α, n_β, σ_tot), with σ_tot formed from the inputs (rules 3
# and 5) before it is seeded, its derivatives mapped to the five inputs by `_p86_expand`.
@inline function _derivatives_default(f::P86Correlation, ::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) where {K}
    R = _result_type(f, ρ, σ)
    r = (convert(R, ρ[1]), convert(R, ρ[2]))
    g = _p86_sigma_total(f, (convert(R, σ[1]), convert(R, σ[2]), convert(R, σ[3])))
    s = _p86_seeds(f, r, g)
    v = _seed(Val(K), (r..., g), s)
    p, nr = _p86_polarized(f, v[1], v[2], v[3])
    t = _p86_term(p)
    e = _p86_caller_value(p.nε + t, r[1] + r[2], value(nr))
    d = _p86_expand(Val(K), derivatives(e, map(inv, s)))
    cut = _cutoff(f, r, σ)
    out = _outputs(Val(K), Val(2), Val(3), ntuple(i -> ifelse(cut, zero(d[i]), d[i]), Val(length(d))))
    return out, _p86_flag(Val(K), value(t), value(p.Φ), value(nr))
end

# The derivatives: those of `_derivatives_default` where its flag is false, and otherwise those of
# `_p86_scaled`.
@inline function _derivatives_at(f::P86Correlation, k::Val, ρ::Real, σ::Real)
    out, flag = _derivatives_default(f, k, ρ, σ)
    flag || return out
    return _p86_scaled_restricted(f, k, ρ, σ)
end

@inline function _derivatives_at(f::P86Correlation, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real})
    out, flag = _derivatives_default(f, k, ρ, σ)
    flag || return out
    return _p86_scaled_polarized(f, k, ρ, σ)
end

@noinline function _p86_scaled_restricted(f::P86Correlation, ::Val{K}, ρ::Real, σ::Real) where {K}
    R = _result_type(f, ρ, σ)
    x = (convert(R, ρ), max(convert(R, σ), convert(R, f.thresholds.sigma_floor)))
    s = _seed_scales(f, Val(K), x...)
    v = _seed(Val(K), x, s)
    p = _p86_restricted(f, v[1], v[2])
    d = _p86_scaled(p, map(inv, s), one(R), one(R))
    cut = _cutoff(f, x...)
    return _outputs(Val(K), Val(1), Val(1), ntuple(i -> ifelse(cut, zero(d[i]), d[i]), Val(length(d))))
end

@noinline function _p86_scaled_polarized(f::P86Correlation, ::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) where {K}
    R = _result_type(f, ρ, σ)
    r = (convert(R, ρ[1]), convert(R, ρ[2]))
    g = _p86_sigma_total(f, (convert(R, σ[1]), convert(R, σ[2]), convert(R, σ[3])))
    s = _p86_seeds(f, r, g)
    v = _seed(Val(K), (r..., g), s)
    p, nr = _p86_polarized(f, v[1], v[2], v[3])
    d = _p86_expand(Val(K), _p86_scaled(p, map(inv, s), r[1] + r[2], value(nr)))
    cut = _cutoff(f, r, σ)
    return _outputs(Val(K), Val(2), Val(3), ntuple(i -> ifelse(cut, zero(d[i]), d[i]), Val(length(d))))
end

# The derivatives of n_r·ε_c^PZ + T at the inverse seeds `is`, with the gradient term formed as
# T' = 2^M·T (spec section 7, Limits): for Φ ≤ 50 as 2^M·σ_tot·K·exp(−Φ), above as exp(L + M ln 2)
# with L of `_p86_log_term`. The integer M ≥ 0 brings the coefficients of T' that the flag of
# `_p86_flag` tests to about 2^(`_P86_FLAG_MARGIN` + 8) times `_coefficient_floor`: from the
# exponents of the factors of T and of min(Φ, 1) for Φ ≤ 50, and from L above, so that L + M ln 2
# lies inside the domain of `fast_exp`; the target is raised by K times the spread of the exponents
# of the two density seeds (`_p86_seed_spread`), since a coefficient of order j in the smaller
# channel is smaller by its seed ratio to the power j. Each derivative of T' is formed with the factor 2^(−M) by
# `_p86_shifted_derivatives` and added to that of n_r·ε_c^PZ. Where M would exceed `_P86_MAX_SHIFT`
# the term is below floatmin in every entry and is left out. The value is that of the caller's
# total density `n` (`_p86_caller_value`), with n_r = `nr` (`one(R)` restricted, where n = n_r).
@inline function _p86_scaled(p, is, n, nr)
    T, M = _p86_shifted_term(p, _p86_seed_spread(is, _p86_order(p.Φ)))
    dp = derivatives(p.nε, is)
    dt = _p86_shifted_derivatives(T, is, M)
    d = ntuple(i -> dp[i] + dt[i], Val(length(dp)))
    e = _p86_caller_value(d[1], n, nr)
    return ntuple(i -> i == 1 ? e : d[i], Val(length(d)))
end
const _P86_MAX_SHIFT = 4000

# The derivatives of the series `a`, as `derivatives(a, is)`, times 2^(−shift): each entry
# α!·c_α·Π isᵢ^αᵢ is formed as the significand of α!·c_α times the significands of the factors
# isᵢ, with the exponents summed apart and applied once by `ldexp`, so that no partial product
# leaves the range where the entry is in it.
@generated function _p86_shifted_derivatives(a::Taylor{N, K, M, T, L}, is::NTuple{N, Real}, shift::Int) where {N, K, M, T, L}
    terms = Any[]
    for α in PureTaylor.multi_indices(Val(N), Val(K))
        fac = prod(i -> factorial(α[i]), 1:N)
        push!(terms, :(_p86_shifted_entry(PureTaylor.coefficient(a, $α) * $fac, $α, is, shift)))
    end
    return Expr(:block, Expr(:meta, :inline), Expr(:tuple, terms...))
end

@inline function _p86_shifted_entry(c::T, α::NTuple{N, Int}, is::NTuple{N, Real}, shift::Int) where {N, T}
    v, e = frexp(c)
    for i in 1:N
        m, k = frexp(convert(T, is[i]))
        for _ in 1:α[i]
            v *= m
            e += k
        end
    end
    return ldexp(v, e - shift)
end

# T' and M of `_p86_scaled`, with the target raised by `spread` (in log₂).
@inline function _p86_shifted_term(p, spread)
    R = typeof(value(p.Φ))
    Φ = value(p.Φ)
    ln2 = log(convert(R, 2))
    target = _p86_shift_target(R) + spread
    if Φ > _p86_phi_split(R)
        L = _p86_log_term(p)
        Mf = clamp(ceil(target - value(L) / ln2), zero(R), convert(R, _P86_MAX_SHIFT + 1))
        M = isnan(Mf) ? _P86_MAX_SHIFT + 1 : unsafe_trunc(Int, Mf)
        x = L + M * ln2
        keep = (M <= _P86_MAX_SHIFT) & (value(x) >= -_seed_exp_bound(R))
        return ifelse(keep, fast_exp(_raise(x, -_seed_exp_bound(R))), zero(x)), M
    end
    M, Mg = _p86_shift_form1(value(p.g), value(p.K), Φ, target)
    return (p.g * ldexp(one(R), Mg)) * ((p.K * ldexp(one(R), M - Mg)) * fast_exp(-p.Φ)), M
end

# M for form 1 (Φ ≤ 50) from the exponents of σ_tot, K, exp(−Φ) and min(Φ, 1), at most the largest
# exponent of R, and the part Mg ≤ M of it that multiplies σ_tot: as much of M as brings σ_tot up to
# [1, 2), the rest multiplying K. Neither partial product leaves the range: at σ_tot near floatmin and
# Φ near 0, M is near the largest exponent, so that K·2^M alone exceeds floatmax. (0, 0) for a type
# other than Float32 and Float64, which is not flagged for it.
@inline function _p86_shift_form1(g::R, k::R, Φ::R, target::R) where {R <: Union{Float32, Float64}}
    lt = _exponent2(g) + _exponent2(abs(k)) - Φ / log(convert(R, 2)) + _exponent2(min(Φ, one(R)))
    M = unsafe_trunc(Int, clamp(ceil(target - lt), zero(R), convert(R, exponent(floatmax(R)))))
    return M, clamp(-unsafe_trunc(Int, _exponent2(g)), 0, M)
end
@inline _p86_shift_form1(g, k, Φ, target) = (_P86_NO_SHIFT, _P86_NO_SHIFT)

# K times the difference of the exponents of the inverse density seeds `is[1]` and `is[2]`
# (polarized), and 0 restricted or for a type other than Float32 and Float64.
@inline _p86_seed_spread(is::NTuple{2}, K) = _P86_NO_SHIFT
@inline _p86_seed_spread(is::NTuple{3, R}, K) where {R <: Union{Float32, Float64}} =
    K * (_exponent2(max(is[1], is[2])) - _exponent2(min(is[1], is[2])))
@inline _p86_seed_spread(is::NTuple{3}, K) = _P86_NO_SHIFT

# The order K of a series, 0 for a number.
@inline _p86_order(::Taylor{N, K}) where {N, K} = K
@inline _p86_order(::Real) = _P86_NO_SHIFT

# The 0 those of the methods above return that have no other value: a named constant, as
# `_FLOAT32_MAX_ORDER` (driver.jl), so that their lines record a coverage count.
const _P86_NO_SHIFT = 0

# log₂ of the size M brings the tested coefficients to: `_coefficient_floor` times
# 2^(`_P86_FLAG_MARGIN` + 8); for other types than Float32 and Float64, the same in Float64.
@inline _p86_shift_target(::Type{R}) where {R <: Union{Float32, Float64}} = convert(R, _exponent2(_coefficient_floor(R)) + _P86_FLAG_MARGIN + 8)
@inline _p86_shift_target(::Type{R}) where {R} = convert(R, _exponent2(_coefficient_floor(Float64)) + _P86_FLAG_MARGIN + 8)

# The array layer tests the points by the flag of the default path (`_p86_flag`).
@inline _may_raise(::P86Correlation, ::Type{S}, ::Val) where {S} = S <: Union{Float32, Float64}
@inline _raise_flagged(::P86Correlation) = _P86_RAISE_FLAGGED
const _P86_RAISE_FLAGGED = true
@inline _seeds_raised(f::P86Correlation, ::Val, ρ, σ) = _raise_flagged(f)
# Its evaluation calls `_p86_scaled_restricted` or `_p86_scaled_polarized`, not inlined, which keeps
# a loop over the points scalar.
@inline _raised_scalar(::P86Correlation, ::Val, ::Type) = _P86_RAISED_SCALAR
const _P86_RAISED_SCALAR = true

# The domain is the GGA family's n_max with no limit on σ: every output at orders 0 to 4, Float32 and
# Float64, restricted and at (3n/4, n/4), is within its per-entry bound at the four largest powers
# of two up to n_max and at 1e-15, 2^−20 and 1, at σ = 0 and at every eighth power of two of s² from
# 2^−64 up to where σ overflows (`test/scans/gga_domain.jl`, modes `p86-run` and `p86-summary`; at
# most 0.99 of the bound in Float32 above `_float32_max_order` and 2.6e-6 of it in Float64).
function _check_gga_domain(f::P86Correlation, ::Val{K}, ρ::Real, σ::Real) where {K}
    R = _domain_type(f, (ρ, σ))
    _check_gga_density_max(f, Val(K), convert(R, ρ))
    return nothing
end

function _check_gga_domain(f::P86Correlation, ::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) where {K}
    R = _domain_type(f, (ρ..., σ...))
    _check_gga_density_max(f, Val(K), convert(R, ρ[1]) + convert(R, ρ[2]))
    return nothing
end

@inline function _gga_domain_ok(f::P86Correlation, ::Val{K}, ρ::Real, σ::Real) where {K}
    R = _domain_type(f, (ρ, σ))
    return !(convert(R, ρ) > _gga_density_max(f, R, Val(K)))
end

@inline function _gga_domain_ok(f::P86Correlation, ::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) where {K}
    R = _domain_type(f, (ρ..., σ...))
    return !(convert(R, ρ[1]) + convert(R, ρ[2]) > _gga_density_max(f, R, Val(K)))
end
