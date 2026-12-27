# The semilocal part of ωB97M-V of Mardirossian and Head-Gordon, from the spec
# `hyb/hyb_mgga_xc_wb97m_v.md`. Labels (E1)–(E12), R1–R4 and P1–P5 are those of that spec.

"""
    WB97MV{T}(cx, css, cos, ω, nlc_b, nlc_C, pw, thresholds, tau_threshold)

ωB97M-V semilocal part in the number type `T`: the coefficients `cx` (c₀₀, c₁₀, c₀₁), `css`
(c₀₀, c₁₀, c₂₀, c₄₃, c₀₄) and `cos` (c₀₀, c₁₀, c₂₀, c₆₀, c₂₁, c₆₁) of the short-range exchange,
same-spin and opposite-spin factors of (E5)–(E7), where cᵢⱼ multiplies wⁱuʲ, the range-separation
parameter `ω`, the VV10 parameters `nlc_b` and `nlc_C` (data only: no output includes the nonlocal
term), the uniform-gas correlation `pw` (a [`PW92Correlation`](@ref)), the thresholds and the τ
threshold. The short-range exact-exchange fraction is 1 − cx[1] ([`exact_exchange`](@ref)). Throws an
`ArgumentError` for a `Taylor` number type and unless the parameters are finite with ω > 0.
Built by [`wb97m_v`](@ref).
"""
struct WB97MV{T} <: AbstractMGGA{T}
    cx::NTuple{3, T}
    css::NTuple{5, T}
    cos::NTuple{6, T}
    ω::T
    nlc_b::T
    nlc_C::T
    pw::PW92Correlation{T}
    thresholds::Thresholds{T}
    tau_threshold::T
    function WB97MV{T}(cx, css, cos, ω, nlc_b, nlc_C, pw, thresholds, tau_threshold) where {T}
        T <: Taylor && _throw_input(lazy"xc: ωB97M-V needs a number type that is not a Taylor, got $T")
        c1 = map(x -> convert(T, x), Tuple(cx))::NTuple{3, T}
        c2 = map(x -> convert(T, x), Tuple(css))::NTuple{5, T}
        c3 = map(x -> convert(T, x), Tuple(cos))::NTuple{6, T}
        p = map(x -> convert(T, x), (ω, nlc_b, nlc_C))
        all(isfinite, (c1..., c2..., c3..., p...)) || _throw_input(lazy"xc: ωB97M-V parameters must be finite, got cx = $cx, css = $css, cos = $cos, ω = $ω, b = $nlc_b, C = $nlc_C")
        p[1] > 0 || _throw_input(lazy"xc: ωB97M-V needs ω > 0, got ω = $ω")
        return new{T}(c1, c2, c3, p..., pw, thresholds, convert(T, tau_threshold))
    end
end

# Table 3 of Mardirossian and Head-Gordon, J. Chem. Phys. 144, 214110 (2016), spec section 5.
_wb97m_v_params(::Type{T}) where {T} = (
    (0.85, 0.259, 1.007),
    (0.443, -4.535, -3.39, 4.278, -1.437),
    (1.0, 1.358, 2.924, -1.39, -8.812, 9.142),
    0.3, 6.0, 0.01,
)
_wb97m_v_params(::Type{BigFloat}) = (
    (big"0.85", big"0.259", big"1.007"),
    (big"0.443", big"-4.535", big"-3.39", big"4.278", big"-1.437"),
    (big"1.0", big"1.358", big"2.924", big"-1.39", big"-8.812", big"9.142"),
    big"0.3", big"6.0", big"0.01",
)

"""
    wb97m_v(T = Float64)

The semilocal part of ωB97M-V, Libxc's `hyb_mgga_xc_wb97m_v` without its VV10 term: short-range
meta-GGA exchange (c₀₀, c₁₀, c₀₁ = 0.85, 0.259, 1.007), same-spin correlation (0.443, −4.535, −3.39,
4.278, −1.437 on 1, w, w², w⁴u³, u⁴) and opposite-spin correlation (1, 1.358, 2.924, −1.39, −8.812,
9.142 on 1, w, w², w⁶, w²u, w⁶u) on [`lda_c_pw_mod`](@ref), ω = 0.3, VV10 b = 6 and C = 0.01 as data,
with the thresholds n_thr = 1e-13, σ_thr = 4.641588833612789e-18, ε_ζ = 2.220446049250313e-16 and
τ_thr = 1e-20, in the number type `T`. The exact exchange with the short-range fraction 0.15 and
ω = 0.3 that a caller adds, and the VV10 term, are not part of any output; the former is
[`exact_exchange`](@ref). In BigFloat the parameters are these decimals (to 256 bits), in other types
their Float64 values converted.
"""
wb97m_v(::Type{T} = Float64) where {T} = WB97MV{T}(
    _wb97m_v_params(T)..., lda_c_pw_mod(T),
    default_thresholds(T, 1.0e-13, 4.641588833612789e-18, 2.220446049250313e-16),
    convert(T, 1.0e-20),
)

kind(::WB97MV) = :exchange_correlation

exx_fraction(::WB97MV) = throw(ArgumentError("xc: exx_fraction: the functional is range-separated; use exact_exchange"))
exact_exchange(f::WB97MV{T}) where {T} = ExactExchange{T}(f.ω, 1 - f.cx[1], one(T))

_wb97m_v_parameters(f::WB97MV) = (f.cx, f.css, f.cos, f.ω, f.nlc_b, f.nlc_C)

_with_number_type(f::WB97MV, ::Type{S}) where {S} = WB97MV{S}(
    map(p -> p isa Tuple ? map(x -> convert(S, x), p) : convert(S, p), _wb97m_v_parameters(f))...,
    _with_number_type(f.pw, S), _thresholds_in(S, f.thresholds), convert(S, f.tau_threshold),
)

# `wb97m_v` built in S where `f` holds its parameters (`_widened`); the thresholds of `f` are kept.
@inline function _widened(f::WB97MV, ::Type{S}) where {S}
    _wb97m_v_parameters(f) === _wb97m_v_parameters(wb97m_v(_number_type(f))) || return _with_number_type(f, S)
    return WB97MV{S}(_wb97m_v_params(S)..., _pw92_in(f.pw, lda_c_pw_mod(S)), _thresholds_in(S, f.thresholds), convert(S, f.tau_threshold))
end

# Evaluated in Float64 at every order and rounded once, as ωB97X-D.
_float32_max_order(::Type{<:WB97MV}) = -1

# u = q/(1 + q) of (E5)–(E7) for q = γy, on a univariate series: q·w with w = 1/(1 + q) for q ≤ 1 and
# 1 − w above (the two-branch form of `_b97_g`).
@inline _wb97_u(γ, y) = _scan_through(
    @inline(
        function (v)
            x = γ * v
            w = inv(1 + x)
            return ifelse(value(x) > 1, 1 - w, x * w)
        end
    ), y
)

# w = (τ_unif − τ)/(τ_unif + τ) and p = τ/(τ_unif + τ) of (E8): the smaller of p and q = 1 − p is formed
# as a quotient, the larger as 1 minus it.
@inline function _wb97m_wp(τ, τu)
    d = inv(τu + τ)
    small = value(τ) <= value(τu)
    p = ifelse(small, τ * d, 1 - τu * d)
    w = ifelse(small, 1 - 2 * (τ * d), 2 * (τu * d) - 1)
    return w, p
end

# w_αβ = 1 − 4 p_s/(1 + p_s/p_l) of (E8), with p_s the smaller and p_l the larger of p_α and p_β; the
# form 1 − 4 p_α p_β/(p_α + p_β) is symmetric, so no channel is selected (the channels have different
# Taylor types).
@inline _wb97m_wab(pa, pb) = 1 - 4 * (pa / (pa + pb)) * pb

# g_x, g_c,ss and g_c,os of (E5)–(E7) from the coefficients of `wb97m_v`.
@inline _wb97m_gx(c, w, u) = c[1] + c[2] * w + c[3] * u
@inline function _wb97m_gss(c, w, u)
    w2 = w * w
    u2 = u * u
    return c[1] + c[2] * w + c[3] * w2 + c[4] * ((w2 * w2) * (u2 * u)) + c[5] * (u2 * u2)
end
# Δ·g_c,os of (E7): Δ·(c₁ + c₂w + c₃w² + c₄w⁶) + (Δ·u)·(c₅w² + c₆w⁶). The product with u is taken
# after Δ·u so that every factor of a product has few variables.
@inline function _wb97m_delta_gos(c, Δ, w, u)
    w2 = w * w
    w6 = (w2 * w2) * w2
    return Δ * (c[1] + c[2] * w + c[3] * w2 + c[4] * w6) + (Δ * u) * (c[5] * w2 + c[6] * w6)
end

# ∛n: at order 2 without spin polarization from `fast_cbrt_twostep`, with which that point loop is faster (Apple M-series).
@inline _wb97m_cbrt(n) = fast_cbrt(n)
@inline _wb97m_cbrt(n::Taylor{3, 2, M, T}) where {M, T <: Base.IEEEFloat} = power_series(n, inv(T(3)), fast_cbrt_twostep(value(n)))

# The exchange and same-spin terms of one channel at its density n, σ_σσ and τ_σ after the floors and
# the cap, (E2), with s², w and p of the channel. The channel is zero where `cut` holds (R3, P2).
@inline function _wb97m_v_channel(f::WB97MV, n, σ, τ, cut::Bool)
    R = typeof(value(n))
    k = _wb97_constants(R)
    γx, γss, _ = _wb97_gammas(R)
    c = _wb97m_cbrt(n)
    s2 = σ / _pow8(c)
    F = _scan_through(_attenuation, (k.kf / f.ω) * c)
    ex = -(k.cx * (n * c)) * F
    τu = (3 * k.kf^2 / 10) * (n * (c * c))
    w, p = _wb97m_wp(τ, τu)
    t = ex * _wb97m_gx(f.cx, w, _wb97_u(γx, s2)) + _ueg_same(f.pw, n) * _wb97m_gss(f.css, w, _wb97_u(γss, s2))
    return ifelse(cut, zero(t), t), s2, p
end

# (E2) at the channel densities na, nb with their σ and τ after the floors and the cap; the channels
# marked by `cuta` and `cutb` have no exchange or same-spin term and their same-spin energy stays in
# the opposite-spin energy (`_ueg_opposite`, (E7a)).
@inline function _wb97m_v_energy(f::WB97MV, na, nb, saa, sbb, τa, τb, cuta::Bool, cutb::Bool)
    R = typeof(value(na))
    ta, s2a, pa = _wb97m_v_channel(f, na, saa, τa, cuta)
    tb, s2b, pb = _wb97m_v_channel(f, nb, sbb, τb, cutb)
    _, _, γab = _wb97_gammas(R)
    ga, gb = _ueg_g1(f.pw, na), _ueg_g1(f.pw, nb)
    ea, eb = na * ga, nb * gb
    z = zero(ea + eb)
    Δ = _ueg_opposite(f.pw, na, nb, convert(R, f.thresholds.zeta), ga, gb) + (ifelse(cuta, ea, z) + ifelse(cutb, eb, z))
    return ta + tb + _wb97m_delta_gos(f.cos, Δ, _wb97m_wab(pa, pb), _wb97_u(γab, (s2a + s2b) / 2))
end

# Restricted (R1–R4): σ and τ floored and σ capped at 8nτ on the totals, then n_σ = n/2, σ_σσ = σ/4,
# τ_σ = τ/2; both channels are cut where n/2 ≤ n_thr (R3). The density is raised to n_thr only to keep
# the kernels in their domains: every point that moves is cut off (R1).
@inline function _energy_density(f::WB97MV, ρ, σ, τ)
    n = _raise(ρ, f.thresholds.density)
    g, t = _mgga_floors(f, n, σ, τ)
    cut = value(ρ) / 2 <= f.thresholds.density
    tc, s2, p = _wb97m_v_channel(f, n / 2, g / 4, t / 2, cut)
    eσ, eαβ = _ueg_restricted(f.pw, n)
    Δ = eαβ + ifelse(cut, eσ + eσ, zero(eσ))
    return (tc + tc) + _wb97m_delta_gos(f.cos, Δ, _wb97m_wab(p, p), _wb97_u(_wb97_gammas(typeof(value(n)))[3], s2))
end

# Polarized (P1–P5): each channel raised to n_thr, its σ and τ floored and σ capped at 8nτ with the
# raised n; the channels at or below n_thr are cut (P2). The derivatives are those of the energy at the
# raised channels and the value is n·zk with the caller's n (P4).
@inline function _energy_density(f::WB97MV, ρ::Tuple, σ::Tuple, τ::Tuple)
    thr = f.thresholds
    na, nb = _raise(ρ[1], thr.density), _raise(ρ[2], thr.density)
    ga, ta = _mgga_floors(f, na, σ[1], τ[1])
    gb, tb = _mgga_floors(f, nb, σ[3], τ[2])
    e = _wb97m_v_energy(f, na, nb, ga, gb, ta, tb, value(ρ[1]) <= thr.density, value(ρ[2]) <= thr.density)
    return _wb97_caller_density(e, value(ρ[1]) + value(ρ[2]), value(na) + value(nb))
end

# R1 and P1: the total density below n_thr (strict); polarized, the exact sum (`_sum_below`).
@inline _cutoff(f::WB97MV, ρ::Real, σ::Real, τ::Real) = ρ < f.thresholds.density
@inline _mgga_total_cut(f::WB97MV, ρ::Tuple) = _two_sum_below(ρ[1], ρ[2], f.thresholds.density)
@inline _cutoff(f::WB97MV, ρ::Tuple, σ::Tuple, τ::Tuple) = _mgga_total_cut(f, ρ)

# The output fields of `_derive` from the energy density `e`: `derivatives`, with the unrolled
# extraction inlined. The polarized series over six variables has 28 coefficients, more than
# PureTaylor inlines by itself, and a call to the extraction keeps the point loop from vectorizing.
@inline function _derived(f::WB97MV, ::Val{K}, gρ::Val, gσ::Val, gτ::Val, x::NTuple{N, Real}, s::NTuple{N, Real}, e) where {K, N}
    T = typeof(value(e))
    d = @inline PureTaylor._derivatives_unrolled(e, ntuple(i -> convert(T, inv(s[i])), Val(N)))
    cut = _cutoff(f, _group(gρ, gσ, gτ, x)...)
    return _outputs(Val(K), gρ, gσ, gτ, ntuple(i -> ifelse(cut, zero(d[i]), d[i]), Val(length(d))))
end
