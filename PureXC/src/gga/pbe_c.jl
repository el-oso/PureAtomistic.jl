# Perdew–Burke–Ernzerhof correlation, from the spec `gga/gga_c_pbe.md`. Equation labels (E1)–(E5)
# are those of the spec.

"""
    PBECorrelation{T}(β, γ, B, pw, thresholds)

Perdew–Burke–Ernzerhof correlation, Libxc's `gga_c_pbe`, in the number type `T`: the gradient
coefficient `β`, `γ`, the multiplier `B` of the A·t² term of the numerator and the A²t⁴ term of the
denominator of the bracket of H, and the uniform-gas correlation `pw`
(a [`PW92Correlation`](@ref)). The `ε_ζ` of rule 4, in f(ζ) and in φ(ζ), is `thresholds.zeta`; the
thresholds of `pw` are not used. Built by [`pbe_c`](@ref).
"""
struct PBECorrelation{T} <: AbstractGGA{T}
    β::T
    γ::T
    B::T
    pw::PW92Correlation{T}
    thresholds::Thresholds{T}
    # log((β/γ)·c) with c = π/(16(3π²)^(1/3)) in the value type of T, the constant term of
    # `_pbe_H`'s logarithm, formed once (see `_pbe_log_βγc`).
    log_βγc::T
    function PBECorrelation{T}(β, γ, B, pw, thresholds) where {T}
        β, γ, B = convert(T, β), convert(T, γ), convert(T, B)
        # The evaluation of H in `_pbe_H` holds for B ≥ 0 (section 7 of the spec).
        B >= 0 || throw(ArgumentError("xc: PBE correlation requires B ≥ 0, got B = $B"))
        return new{T}(β, γ, B, pw, thresholds, log(β / γ * _pbe_c_t2_coefficient(_value_type(T))))
    end
end

# γ = (1 − ln 2)/π² in 256-bit BigFloat, and rounded to Float64 (0.031090690869654894, the double
# nearest the exact value) and Float32 once at load.
const _PBE_GAMMA_EXACT = (1 - log(big(2))) / big(π)^2
const _PBE_GAMMA_EXACT_FLOAT64 = Float64(_PBE_GAMMA_EXACT)
const _PBE_GAMMA_EXACT_FLOAT32 = Float32(_PBE_GAMMA_EXACT)
@inline _pbe_gamma(::Type{T}) where {T} = convert(T, _PBE_GAMMA_EXACT)
@inline _pbe_gamma(::Type{Float64}) = _PBE_GAMMA_EXACT_FLOAT64
@inline _pbe_gamma(::Type{Float32}) = _PBE_GAMMA_EXACT_FLOAT32

"""
    pbe_c(T = Float64)

PBE correlation, Libxc's `gga_c_pbe`: β = 0.06672455060314922, γ = (1 − ln 2)/π² rounded to `T`
and B = 1, on [`lda_c_pw_mod`](@ref), with the default thresholds, in the number type `T`.
"""
pbe_c(::Type{T} = Float64) where {T} = PBECorrelation{T}(
    convert(T, 0.06672455060314922), _pbe_gamma(T), one(T), lda_c_pw_mod(T),
    default_thresholds(T, 1.0e-12, 1.0000000000000021e-16, 2.220446049250313e-16),
)

kind(::PBECorrelation) = :correlation

_with_number_type(f::PBECorrelation, ::Type{S}) where {S} = PBECorrelation{S}(
    convert(S, f.β), convert(S, f.γ), convert(S, f.B), _with_number_type(f.pw, S), _thresholds_in(S, f.thresholds)
)
# `pbe_c` built in S where `f` holds its parameters, those of its `lda_c_pw_mod` included
# (`_widened`); the thresholds of `f` and of `f.pw` are kept.
@inline function _widened(f::PBECorrelation, ::Type{S}) where {S}
    d = pbe_c(_number_type(f))
    ((f.β, f.γ, f.B) === (d.β, d.γ, d.B) && _same_pw92(f.pw, d.pw)) || return _with_number_type(f, S)
    w = pbe_c(S)
    return PBECorrelation{S}(w.β, w.γ, w.B, _pw92_in(f.pw, w.pw), _thresholds_in(S, f.thresholds))
end

# Measured: in pure Float32 orders 0 to 3 stay within their bounds up to n_max and t² = 2^19, the
# limit at order 2 (orders 0 to 2 are always evaluated in Float32); at order 4 pure Float32 fails
# from t² = 2^14, so orders from 4 are evaluated in Float64.
_float32_max_order(::Type{<:PBECorrelation}) = 3

# Rule 1: the total density below n_thr (strict), restricted and polarized; polarized, the exact sum
# n_α + n_β (`_sum_below`).
@inline _cutoff(f::PBECorrelation, ρ::Real, σ::Real) = ρ < f.thresholds.density
@inline _cutoff(f::PBECorrelation, ρ::Tuple, σ::Tuple) = _sum_below(ρ[1], ρ[2], f.thresholds.density)

# x^(−7/6), with the value 1/(x·√∛x), as one power series for a `Taylor`.
@inline _powm76(x::Real) = inv(x * fast_sqrt(fast_cbrt(x)))
@inline _powm76(x::Taylor) = power_series(x, -convert(typeof(value(x)), 7) / 6, _powm76(value(x)))

# x^(2/3), with the value ∛x², as one power series for a `Taylor`.
@inline _pow23(x::Real) = fast_cbrt(x)^2
@inline _pow23(x::Taylor) = power_series(x, convert(typeof(value(x)), 2) / 3, _pow23(value(x)))

# π/(16(3π²)^(1/3)): t² = c·σ/(φ² n^(7/3)) of (E1).
@inline _pbe_c_t2_coefficient(::Type{R}) where {R} = convert(R, π) / (16 * cbrt(3 * convert(R, π)^2))

# (1 + x)^(2/3) for φ, or the constant ε_ζ^(2/3) with no series part where the value of 1 + x, a
# u± of `_zeta_parts`, is below ε_ζ (rule 4, strict: at u± == ε_ζ the factor is kept). The argument
# is raised to ε_ζ first so that fast_cbrt stays in its domain where the result is discarded.
@inline function _pbe_pow23(y, εζ)
    x = _raise(y, εζ)
    t = _pow23(x)
    return ifelse(value(y) < εζ, zero(t) + _pow23(εζ), t)
end

# φ(ζ) = [(1 + ζ)^(2/3) + (1 − ζ)^(2/3)]/2 of (E1), with 1 ± ζ of `_zeta_factors` (values `up` and
# `um` formed from the channels) and rule 4.
@inline function _pbe_phi(ζ, up, um, εζ)
    p, m = _zeta_factors(ζ, up, um)
    return (_pbe_pow23(p, εζ) + _pbe_pow23(m, εζ)) / 2
end

# H of (E2) at the density n, the spin factor φ, the total σ and ε_c, with A of (E3), as
# γφ³·log(1 + X). t² = (σ·q)·q/φ² with q = n^(−7/6)·√c, so that no power of n beyond n^(±7/6) is
# formed. With y = A·t² and the multiplier B of the numerator's A·t² and the denominator's A²t⁴,
#     X = (β/γ)·t²·(1 + By)/(1 + y + By²) = E·(1 − 1/(1 + y(1 + By))),   E = exp(−ε_c/(γφ³)) − 1,
# since y(1 + By) = (1 + y + By²) − 1. Each form below is chosen by the values of y and X so that
# no series coefficient is a difference of nearly equal terms:
# - X is formed as (β/γ)·t²/(1 + w), w = y(1 − B + By)/(1 + By) (y²/(1 + y) at B = 1), for y ≤ 1
#   and as the second form above: at large y, t² times the ratio cancels to relative order 1/y²,
#   and at small y, 1 − 1/(1 + y + By²) cancels in its second-order coefficients.
# - log(1 + X) is fast_log1p(X) for X ≤ 1. Above, it is log X + log(1 + 1/X) with log X a sum of
#   the logarithms of its factors, log(β/γ) + log σ − (7/3)·log n + log c − 2·log φ − log(1 + w)
#   for y ≤ 1 and log E + log(1 − 1/(1 + y(1 + By))) above. The logarithm of a product separates
#   its variables, so its mixed coefficients in n and σ come from the small corrections alone;
#   composed with the series of X they would be differences of terms larger by the factor 1/y² or
#   X. The value is fast_log1p of the value of X.
# - For z > 1, y > 1 and X > 1, log(1 + X) is instead z + log(1 − (1 − e^(−z))·v), since
#   1 + X = e^z·(1 − (1 − e^(−z))·v), whose log1p argument lies in (−1/(2 + B), 0]. The split form
#   log X + log(1 + 1/X) is not used there: at high order its two terms are much larger than their
#   sum (measured at full polarization, n = 2^21: by about 25 times at order 9 and 40 times at
#   order 10), so their roundings remain in the sum.
# - For z = −ε_c/(γφ³) > 1, 1/E = e^(−z)/(1 − e^(−z)) and log E = z + log(1 − e^(−z)): the series of
#   1/E or log E composed with that of E would be differences of terms of the size of the powers
#   of its first coefficient.
# Returns H, D = γφ³·log(1 + (e^(−z) − 1)·v), whether y > 1 and the value of 1/t². D equals ε_c + H
# for every y: with γφ³·z = −ε_c and 1 + X = e^z − (e^z − 1)·v,
# log(1 + X) − z = log(1 + (e^(−z) − 1)·v). Where y > 1, H approaches −ε_c as t grows and the sum
# ε_c + H is a difference of nearly equal terms, while D has none: there (e^(−z) − 1)·v lies in
# (−1/(2 + B), 0]. Where y ≤ 1, v approaches 1 and D is itself the difference of −γφ³·z and the
# small H, so it is not used there.
@inline function _pbe_H(f::PBECorrelation, n, φ, σ, ε)
    R = typeof(value(n))
    φ2 = φ * φ
    φ3 = φ2 * φ
    c = _pbe_c_t2_coefficient(R)
    q = _powm76(n) * sqrt(c)
    t2 = (σ * q) * q / φ2
    βγ = f.β / f.γ
    B = f.B
    z = -ε / (f.γ * φ3)
    E = fast_expm1(z)
    em = fast_exp(-z)
    emm1 = fast_expm1(-z)
    zlarge = value(z) > 1
    rE = ifelse(zlarge, em / (-emm1), inv(E))
    logE = ifelse(zlarge, z + fast_log1p(-em), fast_log(E))
    y = (βγ * rE) * t2
    # 1/t² and 1/y from their factors, φ²·n^(7/3)/(c·σ) and (E/(β/γ))·(1/t²): the inverse of the
    # series of t² or y would be a difference of terms larger by the ratio of the coefficients of
    # n^(−7/3) and n^(7/3). 1/σ is formed as (1/σ₀)·(σ₀/σ) with σ₀ the value of σ, the factor 1/σ₀
    # applied to n^(7/3) first: the coefficients of the series 1/σ itself are smaller than 1/σ₀ by
    # the factor 1/t², and underflow at large t².
    qi = _pow76(n) * inv(sqrt(c))
    rt2 = φ2 * (((qi * qi) * inv(value(σ))) * inv(σ / value(σ)))
    iy = E / βγ * rt2
    w = y * ((1 - B + B * y) / (1 + B * y))
    # v = 1/(1 + y(1 + By)) = (1/y)²/(B + (1/y)(1 + 1/y)).
    v = iy * iy / (B + iy * (1 + iy))
    small = βγ * t2 / (1 + w)
    large = E * (1 - v)
    X = ifelse(value(y) <= 1, small, large)
    # 1/X: (1 + w)/(β/γ·t²), or (1/E)·(1 + 1/(y(1 + By))) with 1/(y(1 + By)) = (1/y)²/(B + 1/y).
    rsmall = (1 + w) * rt2 / βγ
    rlarge = rE * (1 + iy * (iy / (B + iy)))
    logsmall = _pbe_log_βγc(f, R) + fast_log(σ) - convert(R, 7) / 3 * fast_log(n) - 2 * fast_log(φ) - fast_log1p(w)
    loglarge = logE + fast_log1p(-v)
    split = ifelse(value(y) <= 1, logsmall, loglarge) + fast_log1p(ifelse(value(y) <= 1, rsmall, rlarge))
    whole = z + fast_log1p((em - 1) * v)
    above = ifelse(zlarge & (value(y) > 1), whole, split)
    L = ifelse(value(X) <= 1, fast_log1p(X), _series_with_value(above, fast_log1p(value(X))))
    γφ3 = f.γ * φ3
    return (γφ3 * L, γφ3 * fast_log1p(emm1 * v), value(y) > 1, value(rt2))
end

# combine(ε_c, H) from ε_c and the result (H, D, y > 1, 1/t²) of `_pbe_H`; for `+`, D where
# y > 1.
@inline _pbe_combine(combine, ε, (H, _, _, _)) = combine(ε, H)
@inline _pbe_combine(::typeof(+), ε, (H, D, ylarge, _)) = ifelse(ylarge, D, ε + H)

# log((β/γ)·c) of `_pbe_H` in the type R: the stored value where R is the number type of `f`, the
# same expression formed in R otherwise.
@inline _pbe_log_βγc(f::PBECorrelation, ::Type{R}) where {R} = log(f.β / f.γ * _pbe_c_t2_coefficient(R))
@inline _pbe_log_βγc(f::PBECorrelation{R}, ::Type{R}) where {R} = f.log_βγc

# x^(7/6), with the value x·√∛x, as one power series for a `Taylor`.
@inline _pow76(x::Real) = x * fast_sqrt(fast_cbrt(x))
@inline _pow76(x::Taylor) = power_series(x, convert(typeof(value(x)), 7) / 6, _pow76(value(x)))

# `x` with its value replaced by `v`, for a `Taylor`; `v` for a number.
@inline _series_with_value(x::Taylor, v) = _with_value(x, v)
@inline _series_with_value(::Real, v) = v

# (E5) with (E1): e = n[ε_c(r_s, 0) + H] at φ = 1, with σ raised to the floor σ_thr² (rule 3). The
# density is raised to n_thr only to keep the fast functions in their domains; every point that
# the raise moves is cut off.
@inline _energy_density(f::PBECorrelation, ρ, σ) = _pbe_c_energy(f, ρ, σ, +)

# n·combine(ε_c, H) (`_pbe_combine`): `+` for the energy; the terms alone serve to measure the
# cancellation in ε_c + H.
# `adjust` is applied to the series of ε_c before H is formed: `identity` for the energy; a change of
# its coefficients by one ulp measures the sensitivity of the outputs to the rounding of ε_c.
# `combine::C`: Julia does not specialize on a function argument that is only passed on, and the
# call then allocates.
@inline _pbe_c_energy(f::PBECorrelation, ρ, σ, combine::C, adjust::A = identity) where {C, A} =
    first(_pbe_c_energy_parts(f, ρ, σ, combine, adjust))

# The energy of `_pbe_c_energy` with the density n and σ raised to their floors and the result
# (H, D, y > 1, 1/t²) of `_pbe_H`.
@inline function _pbe_c_energy_parts(f::PBECorrelation, ρ, σ, combine::C, adjust::A) where {C, A}
    n = _raise(ρ, f.thresholds.density)
    g = _raise(σ, f.thresholds.sigma_floor)
    ε = adjust(_pw92_eps(f.pw, _seitz_radius(n)))
    h = _pbe_H(f, n, one(typeof(value(n))), g, ε)
    return n * _pbe_combine(combine, ε, h), n, g, h
end

# The energy at the default seeds (`_default_seed_scales`: the σ seed is the t-scale) and the flag
# `_pbe_c_raise_flag` at the density n raised to n_thr and the D and 1/t² of `_pbe_H`.
@inline function _energy_density_default(f::PBECorrelation, ρ::Taylor{N, K}, σ::Taylor{N, K}) where {N, K}
    e, n, g, h = _pbe_c_energy_parts(f, ρ, σ, +, identity)
    return e, _pbe_c_raise_flag(Val(K), value(n), value(h[2]), h[4])
end

# The t-scale 16φ²k_F n²/π, the σ at which t² = 1, at the density n and the spin factor φ.
@inline _pbe_t_scale(n::R, φ::R) where {R} = 16 * φ^2 * cbrt(3 * convert(R, π)^2) * fast_cbrt(n) * n^2 / convert(R, π)

# (E1) with rules 2 to 5: r_s, ζ and φ are formed from the channels raised to n_thr (rule 2), each
# σ_σσ is raised to the floor (rule 3) and so is the total σ_αα + 2σ_αβ + σ_ββ (rule 5), and the
# total density n_r of the raised channels multiplies ε_c + H, so every derivative is that of
# n_r(ε_c + H) at the raised densities. The value is n(ε_c + H) with the caller's n = n_α + n_β.
# ε_c + H is expanded in its own variables (n, ζ, σ), seeded at the scales max(n_r, m), 1 and the
# t-scale, with m of `_seed_minimum`, and composed with the series of n_r, ζ and the total σ in
# the input variables. 1 ± ζ take their values u± from the channels (rule 4).
#
# The composition is formed in (n, μ, σ) with μ = n·(ζ − ζ₀) = u₋·n_α − u₊·n_β (ζ₀ the expansion
# point, u± its 1 ± ζ₀), which is linear in the channels: with w = Σⱼ wⱼ(n, σ)·(ζ − ζ₀)ʲ,
#     n·w = Σⱼ wⱼ(n, σ)·μʲ·n^(1−j)   (`_pbe_c_mu_series`).
# Composed in (n, ζ), the mixed entries in n_α and n_β of the part of n·w that is homogeneous of
# degree 1 in the channels, n·w₀(ζ), come out as the sum of w₁·(ζ_α + ζ_β) and n·w₁·ζ_αβ, which are
# equal and opposite: where rule 4 replaces the minority factors, σ enters ε_c + H at large t²
# almost only through γφ³·log t², and ∂ρα∂ρβ∂σ is a remainder 1e10 to 1e21 times smaller than
# those two terms. In (n, μ) that part has no mixed coefficient in n and μ, and the outer series of
# n_r and μ are linear, so the remainder is formed directly.
@inline _energy_density(f::PBECorrelation, ρ::Tuple{Taylor, Taylor}, σ::NTuple{3, Taylor}) = _pbe_c_energy(f, ρ, σ, +)
# The same at the default seed, the t-scale, not raised, with the flag `_pbe_c_raise_flag`.
@inline _energy_density_default(f::PBECorrelation, ρ::Tuple{Taylor, Taylor}, σ::NTuple{3, Taylor}) = _pbe_c_energy_flagged(f, ρ, σ, +, identity, Val(false))

@inline _pbe_c_energy(f::PBECorrelation, ρ::Tuple{Taylor, Taylor}, σ::NTuple{3, Taylor}, combine::C, adjust::A = identity) where {C, A} =
    first(_pbe_c_energy_flagged(f, ρ, σ, combine, adjust, Val(true)))

# The energy, with the σ seed of `_pbe_c_sigma_seed` (`raise`) or the t-scale, and the flag
# `_pbe_c_raise_flag` at the total density n_r of the raised channels and the D and 1/t² of
# `_pbe_H`.
@inline function _pbe_c_energy_flagged(f::PBECorrelation, ρ::Tuple{Taylor{N, K}, Taylor{N, K}}, σ::NTuple{3, Taylor{N, K}}, combine::C, adjust::A, raise::Val) where {N, K, C, A}
    thr = f.thresholds
    a = _raise(ρ[1], thr.density)
    b = _raise(ρ[2], thr.density)
    nr = a + b
    ζ, up, um = _zeta_parts(value(a), value(b))
    gt = _raise(_raise(σ[1], thr.sigma_floor) + 2 * σ[2] + _raise(σ[3], thr.sigma_floor), thr.sigma_floor)
    R = typeof(value(nr))
    εζ = convert(R, thr.zeta)
    up₀, um₀ = up, um
    sn = max(value(nr), _seed_minimum(R))
    φ₀ = _pbe_phi(ζ, up₀, um₀, εζ)
    st0 = _pbe_t_scale(value(nr), φ₀)
    st = raise isa Val{true} ? _pbe_c_sigma_seed(f, Val(K), value(nr), φ₀, () -> _pw92_eps(f.pw, _seitz_radius(value(nr)), ζ, up₀, um₀, εζ), value(gt), st0) : st0
    n = variable(Val(3), Val(K), Val(1), sn, sn)
    z = variable(Val(3), Val(K), Val(2), ζ)
    g = variable(Val(3), Val(K), Val(3), value(gt), st)
    ε = adjust(_pw92_eps(f.pw, _seitz_radius(n), z, up₀, um₀, εζ))
    h = _pbe_H(f, n, _pbe_phi(z, up₀, um₀, εζ), g, ε)
    w = _pbe_combine(combine, ε, h)
    μ = um₀ * a - up₀ * b
    e = substitute(_pbe_c_mu_series(w, sn), (nr / sn, μ / sn, gt / st))
    return _with_value(e, (value(ρ[1]) + value(ρ[2])) * value(w)), _pbe_c_raise_flag(Val(K), value(nr), value(h[2]), h[4])
end

# n·w as a series in (n, μ, σ) from the series w in (n, ζ, σ) of `_pbe_c_energy_flagged`: the
# variable n (the first) is n = s·(1 + t) (value and seed s), ζ (the second) is seeded at scale 1,
# and μ = n·(ζ − ζ₀) takes its place at scale s. With w = Σⱼ Wⱼ(t, σ)·(ζ − ζ₀)ʲ,
#     n·w = Σⱼ Wⱼ·μʲ·n^(1−j) = s·Σⱼ Wⱼ·(μ/s)ʲ·(1 + t)^(1−j),
# so the coefficient of tⁱ(μ/s)ʲσᵏ is s·Σₗ C(1 − j, i − l)·w_(l,j,k), with the binomial
# coefficients exact integers: (1 + t)·W₀, W₁, and W_j times the alternating series of
# (1 + t)^(1−j) for j ≥ 2.
@generated function _pbe_c_mu_series(w::Taylor{N, K, M, T, L}, s) where {N, K, M, T, L}
    idx = filter(α -> all(i -> α[i] == 0 || isodd(M >> (i - 1)), 1:N), PureTaylor.multi_indices(Val(N), Val(K)))
    length(idx) == L || error("PureXC: $L coefficients for the mask $M")
    pos = Dict(α => p for (p, α) in enumerate(idx))
    binom(a, m) = prod((a - q) // (q + 1) for q in 0:(m - 1); init = 1 // 1)
    function coefficient_expr(α)
        terms = Any[]
        for l in 0:α[1]
            c = binom(1 - α[2], α[1] - l)
            iszero(c) && continue
            β = (l, Base.tail(α)...)
            push!(terms, c == 1 ? :(w.c[$(pos[β])]) : :($(T(Integer(c))) * w.c[$(pos[β])]))
        end
        return :(s * $(Expr(:call, :+, terms...)))
    end
    return Expr(:block, Expr(:meta, :inline), :($(Taylor{N, K, M, T, L})($(Expr(:tuple, (coefficient_expr(α) for α in idx)...)))))
end

# The lowest order at which `_pbe_c_sigma_seed` may raise the σ seed: 1, and 5 in Float64. In
# Float64 at orders up to 4 the σ coefficients at the t-scale seed stay above L at every point of
# the domain: they fall as n falls and as t² grows, and at n = n_thr and t² = t²_max they are above
# 1e33·L at order 4 and below L at order 5 ("pbe_c σ seed at the corner of the domain",
# `pbe_tests.jl`).
@inline _pbe_c_raised_order(::Type{R}) where {R} = 1
@inline _pbe_c_raised_order(::Type{Float64}) = 5

# ε_c + H is a function of the total density, ζ and the total σ, smooth in each channel on the
# scale of the total: both densities are seeded at max(n_r, m), with n_r the total of the raised
# channels, and every σ component at the t-scale 16φ²k_F n_r²/π at the raised channels, raised by
# `_pbe_c_sigma_seed`.
@inline function _seed_scales(f::PBECorrelation, k::Val, ρ::R, σ::R) where {R}
    t = convert(R, f.thresholds.density)
    n = max(ρ, t)
    st = _pbe_t_scale(n, one(R))
    g = max(σ, convert(R, f.thresholds.sigma_floor))
    return (max(n, _seed_minimum(R)), _pbe_c_sigma_seed(f, k, n, one(R), () -> _pw92_eps(f.pw, _seitz_radius(n)), g, st))
end

@inline function _seed_scales(f::PBECorrelation, k::Val, ρ::NTuple{2, R}, σ::NTuple{3, R}) where {R}
    thr = f.thresholds
    t = convert(R, thr.density)
    a, b = max(ρ[1], t), max(ρ[2], t)
    n = a + b
    s = max(n, _seed_minimum(R))
    ζ, up, um = _zeta_parts(a, b)
    εζ = convert(R, thr.zeta)
    φ = _pbe_phi(ζ, up, um, εζ)
    fl = convert(R, thr.sigma_floor)
    g = max(max(σ[1], fl) + 2 * σ[2] + max(σ[3], fl), fl)
    st = _pbe_c_sigma_seed(f, k, n, φ, () -> _pw92_eps(f.pw, _seitz_radius(n), ζ, up, um, εζ), g, _pbe_t_scale(n, φ))
    return (s, s, st, st, st)
end

# The default seeds, those of `_seed_scales` where `_pbe_c_sigma_seed` returns the t-scale.
@inline function _default_seed_scales(f::PBECorrelation, k::Val, ρ::R, σ::R) where {R}
    n = max(ρ, convert(R, f.thresholds.density))
    return (max(n, _seed_minimum(R)), _pbe_t_scale(n, one(R)))
end

@inline function _default_seed_scales(f::PBECorrelation, k::Val, ρ::NTuple{2, R}, σ::NTuple{3, R}) where {R}
    thr = f.thresholds
    t = convert(R, thr.density)
    a, b = max(ρ[1], t), max(ρ[2], t)
    n = a + b
    s = max(n, _seed_minimum(R))
    st = _pbe_t_scale(n, _pbe_phi(_zeta_parts(a, b)..., convert(R, thr.zeta)))
    return (s, s, st, st, st)
end

@inline _may_raise(::PBECorrelation, ::Type{S}, ::Val{K}) where {S, K} = (S <: Union{Float32, Float64}) && K >= _pbe_c_raised_order(S)
@inline _derivatives_default(f::PBECorrelation, k::Val, ρ, σ) = _gga_derivatives_default(f, k, ρ, σ)

# The default path tests its own points (`_raise_flagged`): the flag of `_energy_density_default`
# is `_pbe_c_raise_flag`, and `_seeds_raised` is true at every point.
@inline _raise_flagged(::PBECorrelation) = true
@inline _seeds_raised(::PBECorrelation, ::Val, ρ, σ) = true

# Whether `_pbe_c_sigma_seed` may raise the σ seed, from the default path: at the density n it is
# given (restricted, ρ raised to n_thr; polarized, the total n_r of the raised channels), the
# value D of `_pbe_H` and the value r of 1/t² there, at the default seeds. With L of
# `_coefficient_floor` and a = 2 of the seed's test, false below `_pbe_c_raised_order(R)` and
# otherwise
#     (n·D·r > −L) | ((K + 1)/2 · n·D·r^K > −L),
# which, for D ≤ 0, is the test of `_coefficients_low` at the ratio r and the weight n·|D|/2:
# the bounds of orders 1 and K are w·a·r and w·r^K·(K + 1). It is true wherever the seed's test
# is. The seed is raised only where σ > st and y > 1, and its test is that of `_coefficients_low`
# at r = st/σ and the weight M = n·|D| with the same n and with D formula for formula that of
# `_pbe_H`: γφ³·log1p((e^(−z) − 1)/(1 + y(1 + By))). The default path's 1/t² is st/σ, and its D
# is M/n, up to their roundings; where y > 1 the argument of log1p lies in (−1/(2 + B), 0], where
# log1p has a condition number of at most 1.45, so the two evaluations differ far less than by the
# factor 2 the weight n·|D|/2 leaves (the `missed` count of "the loop at the default seeds tests
# every point that differs" checks it). σ > st and y > 1 are not tested, which only adds flags;
# where D > 0 (ε_c > 0) the flag is true.
@inline function _pbe_c_raise_flag(::Val{K}, n::R, D::R, r::R) where {K, R}
    K < _pbe_c_raised_order(R) && return false
    L = _coefficient_floor(R)
    t = n * D * r
    u = t
    for _ in 2:K
        u *= r
    end
    return (t > -L) | (convert(R, K + 1) / 2 * u > -L)
end

# The σ seed at the total density n of the raised channels, the spin factor φ, ε_c at n and ζ (the
# value of `eps()`, formed only where it is used), and the total σ raised to the floor, with the
# default seed st, the t-scale. ε_c + H depends on σ through t² = σ/st; where t² > 1 and
# y = A·t² > 1, its σ-dependent part D = γφ³·log(1 + (e^(−z) − 1)/(1 + y(1 + By))) (`_pbe_H`) falls
# as 1/y², so its σ coefficients are those of `_coefficients_low` with a = 2, x = σ and w = n·|D|. At the t-scale seed they
# fall as t^(−2k) and leave the normal range at low density and large t², where the σ entries are
# normal but lose their digits or are 0. Where one of orders 1 to K is below L
# (`_coefficient_floor`), the seed is raised (`_raised_seed`) to at most the seed at which
# (K + 1)·B·y² times (s/σ)^K, the largest σ coefficient of order K in H, reaches
# H = floatmax/2^(p+2). Elsewhere (t² ≤ 1 or y ≤ 1 included, where the σ-dependent part is of the
# size of n·|H| at its natural scale) it is st, so those points are unchanged. Below the order `_pbe_c_raised_order(R)` it is st
# without the test, so that the loop over points stays free of branches and calls.
@inline function _pbe_c_sigma_seed(f::PBECorrelation, ::Val{K}, n::R, φ::R, eps::E, σ::R, st::R) where {K, R, E}
    K < _pbe_c_raised_order(R) && return st
    σ > st || return st
    ε = convert(R, eps())
    γφ3 = convert(R, value(f.γ)) * φ^3
    z = -ε / γφ3
    y = convert(R, value(f.β)) / convert(R, value(f.γ)) / fast_expm1(z) * (σ / st)
    y > 1 || return st
    B = convert(R, value(f.B))
    M = n * abs(γφ3 * fast_log1p(fast_expm1(-z) / (1 + y * (1 + B * y))))
    a = convert(R, 2)
    L = _coefficient_floor(R)
    _coefficients_low(Val(K), a, st / σ, M, L) || return st
    lH = fast_log(floatmax(R)) - (precision(R) + 2) * log(convert(R, 2))
    ly = fast_log((K + 1) * max(one(R), B * y * y))
    hi = σ * fast_exp(clamp((lH - ly) / K, -_seed_exp_bound(R), _seed_exp_bound(R)))
    return _raised_seed(Val(K), a, σ, fast_log(M), st, hi)
end

"""
    _pbe_c_t2_max(R, Val(K))

t²_max(R, K), the largest reduced gradient t² that `pbe_c` accepts at order `K` in the type `R`, a
power of two: `2^_PBE_C_T2_EXPONENT_FLOAT32[K + 1]` in Float32, `2^_PBE_C_T2_EXPONENT_FLOAT64[K + 1]`
in Float64 and the other types. Each is measured by `test/scans/pbe_c_t2_max.jl` as the largest
power of two at which every output at order `K` is within its bound against BigFloat at every power
of two up to the limit (step 1 in the exponent), restricted and over 21 polarized splits, at n_thr
and 2^p up to n_max for p = −39, −9, …, 381 (Float64) or −39, −33, …, 45 (Float32), at orders 0 to
10, with the errors and bounds of the tests: per entry against the largest normalized Taylor
coefficient of its order, plus for pbe_c the change of the outputs from rounding ε_c by one ulp.
Float32 from order 4 is evaluated in Float64. Above the limit outputs lose their accuracy: in
Float64 the total σ overflows at n_max (2^132 fails there, every other point passes to the end of
the scan, 2^140), and in Float32 an entry beyond floatmax comes out with the wrong sign or not
finite. Orders above 10 are not measured and take the order-10 value.
"""
_pbe_c_t2_max(::Type{R}, ::Val{K}) where {R, K} = ldexp(one(R), _PBE_C_T2_EXPONENT_FLOAT64[min(K, 10) + 1])
_pbe_c_t2_max(::Type{Float32}, ::Val{K}) where {K} = ldexp(1.0f0, _PBE_C_T2_EXPONENT_FLOAT32[min(K, 10) + 1])

const _PBE_C_T2_EXPONENT_FLOAT32 = (19, 19, 19, 19, 127, 127, 17, 17, 16, 14, 13)
const _PBE_C_T2_EXPONENT_FLOAT64 = (131, 131, 131, 131, 131, 131, 131, 131, 131, 131, 131)

function _check_gga_domain(f::PBECorrelation, ::Val{K}, ρ::Real, σ::Real) where {K}
    R = _domain_type(f, (ρ, σ))
    n = convert(R, ρ)
    _check_gga_density_max(f, Val(K), n)
    n < f.thresholds.density && return nothing
    g = max(convert(R, σ), convert(R, f.thresholds.sigma_floor))
    _check_reduced_gradient(:t², _pbe_c_t2(n, one(R), g), _pbe_c_t2_max(R, Val(K)), Val(K))
    return nothing
end

function _check_gga_domain(f::PBECorrelation, ::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) where {K}
    R = _domain_type(f, (ρ..., σ...))
    thr = _thresholds_in(R, f.thresholds)
    a, b = convert(R, ρ[1]), convert(R, ρ[2])
    _check_gga_density_max(f, Val(K), a + b)
    _sum_below(a, b, thr.density) && return nothing
    ar, br = max(a, thr.density), max(b, thr.density)
    n = ar + br
    φ = _pbe_phi(_zeta_parts(ar, br)..., thr.zeta)
    # t² of each component, so that the total σ is not formed: it can overflow where t² fits.
    fl = thr.sigma_floor
    s = convert(R, σ[2])
    t2 = _pbe_c_t2(n, φ, max(convert(R, σ[1]), fl)) + 2 * copysign(_pbe_c_t2(n, φ, abs(s)), s) +
        _pbe_c_t2(n, φ, max(convert(R, σ[3]), fl))
    _check_reduced_gradient(:t², max(t2, _pbe_c_t2(n, φ, fl)), _pbe_c_t2_max(R, Val(K)), Val(K))
    return nothing
end

# t² = σ/(16φ²k_F n²/π) as (√σ/√(16φ²(3π²)^(1/3) n^(7/3)/π))², for a density of at least n_thr.
function _pbe_c_t2(n::R, φ::R, σ::R) where {R}
    r = sqrt(σ) / sqrt(_pbe_t_scale(n, φ))
    return r * r
end

# `_pbe_c_t2` with the square roots of `abs` of their arguments, which throws for no input; it
# equals `_pbe_c_t2` where σ ≥ 0 and the t-scale is nonnegative.
@inline function _pbe_c_t2_unchecked(n::R, φ::R, σ::R) where {R}
    r = fast_sqrt(abs(σ)) / fast_sqrt(abs(_pbe_t_scale(n, φ)))
    return r * r
end

@inline function _gga_domain_ok(f::PBECorrelation, ::Val{K}, ρ::Real, σ::Real) where {K}
    R = _domain_type(f, (ρ, σ))
    n = convert(R, ρ)
    g = max(convert(R, σ), convert(R, f.thresholds.sigma_floor))
    t2 = _pbe_c_t2_unchecked(n, one(R), g)
    return !(n > _gga_density_max(f, R, Val(K))) & ((n < f.thresholds.density) | !(t2 > _pbe_c_t2_max(R, Val(K))))
end

@inline function _gga_domain_ok(f::PBECorrelation, ::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) where {K}
    R = _domain_type(f, (ρ..., σ...))
    thr = _thresholds_in(R, f.thresholds)
    a, b = convert(R, ρ[1]), convert(R, ρ[2])
    ar, br = max(a, thr.density), max(b, thr.density)
    n = ar + br
    φ = _pbe_phi(_zeta_parts(ar, br)..., thr.zeta)
    fl = thr.sigma_floor
    s = convert(R, σ[2])
    t2 = _pbe_c_t2_unchecked(n, φ, max(convert(R, σ[1]), fl)) + 2 * copysign(_pbe_c_t2_unchecked(n, φ, abs(s)), s) +
        _pbe_c_t2_unchecked(n, φ, max(convert(R, σ[3]), fl))
    t2ok = !(max(t2, _pbe_c_t2_unchecked(n, φ, fl)) > _pbe_c_t2_max(R, Val(K)))
    return !(a + b > _gga_density_max(f, R, Val(K))) & (_sum_below(a, b, thr.density) | t2ok)
end
