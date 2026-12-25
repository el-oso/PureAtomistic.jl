# The ωB97X-D range-separated hybrid of Chai and Head-Gordon, from the spec
# `hyb/hyb_gga_xc_wb97x_d.md`. Labels (E1)–(E12) and the rules 1–5 of section 7 are those of that spec.

"""
    ExactExchange{T}(omega, short_range, long_range)

The exact (Hartree–Fock) exchange a caller adds to a functional: the operator
`[long_range·erf(ω·r) + short_range·erfc(ω·r)]/r` with `omega` = ω. A global hybrid with the fraction
`a` has `short_range = long_range = a` (any ω); a functional without exact exchange has both zero.
No output of a functional includes it. See [`exact_exchange`](@ref).
"""
struct ExactExchange{T}
    omega::T
    short_range::T
    long_range::T
    ExactExchange{T}(omega, short_range, long_range) where {T} = new{T}(omega, short_range, long_range)
end
ExactExchange(omega, short_range, long_range) = ExactExchange{promote_type(typeof(omega), typeof(short_range), typeof(long_range))}(omega, short_range, long_range)

"""
    exact_exchange(f)

The [`ExactExchange`](@ref) of the functional `f`: ω, and the fractions of the short-range (erfc) and
long-range (erf) parts of the Coulomb operator. A functional that is not range-separated gives its
[`exx_fraction`](@ref) for both fractions and ω = 0.
"""
exact_exchange(f::AbstractFunctional{T}) where {T} = ExactExchange{T}(zero(T), exx_fraction(f), exx_fraction(f))

"""
    WB97XD{T}(cx, css, cos, ω, pw, thresholds)

ωB97X-D semilocal part in the number type `T`: the coefficients `cx`, `css` and `cos` (c₀…c₄) of the
short-range exchange, same-spin and opposite-spin correlation factors of (E6)–(E8), the
range-separation parameter `ω`, the uniform-gas correlation `pw` (a [`PW92Correlation`](@ref)) and
the thresholds. The short-range exact-exchange fraction is 1 − cx[1] ((E12), [`exact_exchange`](@ref)).
Throws an `ArgumentError` for a `Taylor` number type and unless the parameters are finite with ω > 0.
Built by [`wb97x_d`](@ref).
"""
struct WB97XD{T} <: AbstractGGA{T}
    cx::NTuple{5, T}
    css::NTuple{5, T}
    cos::NTuple{5, T}
    ω::T
    pw::PW92Correlation{T}
    thresholds::Thresholds{T}
    function WB97XD{T}(cx, css, cos, ω, pw, thresholds) where {T}
        T <: Taylor && _throw_input(lazy"xc: ωB97X-D needs a number type that is not a Taylor, got $T")
        c = map(p -> map(x -> convert(T, x), Tuple(p))::NTuple{5, T}, (cx, css, cos))
        w = convert(T, ω)
        all(isfinite, (c[1]..., c[2]..., c[3]..., w)) || _throw_input(lazy"xc: ωB97X-D parameters must be finite, got cx = $cx, css = $css, cos = $cos, ω = $ω")
        w > 0 || _throw_input(lazy"xc: ωB97X-D needs ω > 0, got ω = $ω")
        return new{T}(c..., w, pw, thresholds)
    end
end

# The coefficients of Table 1 of Chai and Head-Gordon, PCCP 10, 6615 (2008), spec section 5.
_wb97x_d_params(::Type{T}) where {T} = (
    (0.777964, 0.66116, 0.574541, -5.25671, 11.6386),
    (1.0, -6.90539, 31.3343, -51.0533, 26.4423),
    (1.0, 1.79413, -12.0477, 14.0847, -8.50809),
    0.2,
)
_wb97x_d_params(::Type{BigFloat}) = (
    (big"0.777964", big"0.66116", big"0.574541", big"-5.25671", big"11.6386"),
    (big"1.0", big"-6.90539", big"31.3343", big"-51.0533", big"26.4423"),
    (big"1.0", big"1.79413", big"-12.0477", big"14.0847", big"-8.50809"),
    big"0.2",
)

"""
    wb97x_d(T = Float64)

The semilocal part of ωB97X-D, Libxc's `hyb_gga_xc_wb97x_d`: short-range B97 exchange (`cx` =
0.777964, 0.66116, 0.574541, −5.25671, 11.6386), B97 same-spin correlation (1, −6.90539, 31.3343,
−51.0533, 26.4423) and opposite-spin correlation (1, 1.79413, −12.0477, 14.0847, −8.50809) on
[`lda_c_pw`](@ref), ω = 0.2, with the thresholds `n_thr` = 1e-14, `σ_thr` = 2.1544346900318888e-19 and
`ε_ζ` = 2.220446049250313e-16, in the number type `T`. The exact exchange with the short-range
fraction 0.222036 and ω = 0.2 that a caller adds, and the dispersion term of ωB97X-D, are not part of
any output; the former is [`exact_exchange`](@ref). In BigFloat the parameters are these decimals
(to 256 bits), in other types their Float64 values converted.
"""
wb97x_d(::Type{T} = Float64) where {T} = WB97XD{T}(
    _wb97x_d_params(T)..., lda_c_pw(T),
    default_thresholds(T, 1.0e-14, 2.1544346900318888e-19, 2.220446049250313e-16),
)

kind(::WB97XD) = :exchange_correlation

# A range-separated functional has no single exact-exchange fraction (D2).
exx_fraction(::WB97XD) = throw(ArgumentError("xc: exx_fraction: the functional is range-separated; use exact_exchange"))
exact_exchange(f::WB97XD{T}) where {T} = ExactExchange{T}(f.ω, 1 - f.cx[1], one(T))

_wb97x_d_parameters(f::WB97XD) = (f.cx, f.css, f.cos, f.ω)

_with_number_type(f::WB97XD, ::Type{S}) where {S} = WB97XD{S}(
    map(p -> p isa Tuple ? map(x -> convert(S, x), p) : convert(S, p), _wb97x_d_parameters(f))...,
    _with_number_type(f.pw, S), _thresholds_in(S, f.thresholds),
)

# `wb97x_d` built in S where `f` holds its parameters (`_widened`); the thresholds of `f` are kept.
@inline function _widened(f::WB97XD, ::Type{S}) where {S}
    _wb97x_d_parameters(f) === _wb97x_d_parameters(wb97x_d(_number_type(f))) || return _with_number_type(f, S)
    return WB97XD{S}(_wb97x_d_params(S)..., _pw92_in(f.pw, lda_c_pw(S)), _thresholds_in(S, f.thresholds))
end

# Evaluated in Float64 at every order and rounded once: the cancellation-free forms leave opposite-spin
# terms that are differences of larger ones (as the M06 correlation).
_float32_max_order(::Type{<:WB97XD}) = -1

# γ_x, γ_ss and γ_ab of (E6)–(E8).
@inline _wb97_gammas(::Type{R}) where {R} = (convert(R, 0.004), convert(R, 0.2), convert(R, 0.006))

# (3/2)(3/(4π))^(1/3) of (E3) and (6π²)^(1/3) of k_Fσ = (6π² n_σ)^(1/3), in 256-bit BigFloat and rounded
# once to Float64 and Float32 at load.
const _WB97_EXACT = setprecision(BigFloat, 256) do
    (; cx = 3 * cbrt(3 / (4 * big(π))) / 2, kf = cbrt(6 * big(π)^2))
end
const _WB97_FLOAT64 = map(Float64, _WB97_EXACT)
const _WB97_FLOAT32 = map(Float32, _WB97_EXACT)
@inline _wb97_constants(::Type{R}) where {R} = map(x -> convert(R, x), _WB97_EXACT)
@inline _wb97_constants(::Type{Float64}) = _WB97_FLOAT64
@inline _wb97_constants(::Type{Float32}) = _WB97_FLOAT32

# The exchange and same-spin terms of one channel at its density n and σ_σσ after rules 2 and 4, with
# s² = σ_σσ/n^(8/3): e_xσ^SR(n)·g_x(s²) + e_c^PW(n, 0)·g_ss(s²), (E2), and s². The channel is zero where
# `cut` holds (rule 3).
@inline function _wb97x_d_channel(f::WB97XD, n, σ, cut::Bool)
    R = typeof(value(n))
    k = _wb97_constants(R)
    γx, γss, _ = _wb97_gammas(R)
    c = fast_cbrt(n)
    s2 = σ / _pow8(c)
    x = (k.kf / f.ω) * c
    F = _scan_through(_attenuation, x)
    ex = -(k.cx * (n * c)) * F
    t = ex * _b97_g(f.cx, γx, s2) + _ueg_same(f.pw, n) * _b97_g(f.css, γss, s2)
    return ifelse(cut, zero(t), t), s2
end

# (E2) at the channel densities `na`, `nb` and gradients `saa`, `sbb` after rules 2 and 4; `cuta` and
# `cutb` mark the channels of rule 3. Δ_c is the uniform-gas opposite-spin energy `_ueg_opposite`, with
# the same-spin energy of each cut channel added back (rule 3).
@inline function _wb97x_d_energy(f::WB97XD, na, nb, saa, sbb, cuta::Bool, cutb::Bool)
    R = typeof(value(na))
    ta, s2a = _wb97x_d_channel(f, na, saa, cuta)
    tb, s2b = _wb97x_d_channel(f, nb, sbb, cutb)
    _, _, γab = _wb97_gammas(R)
    ga, gb = _ueg_g1(f.pw, na), _ueg_g1(f.pw, nb)
    ea, eb = na * ga, nb * gb
    z = zero(ea + eb)
    Δ = _ueg_opposite(f.pw, na, nb, convert(R, f.thresholds.zeta), ga, gb) + (ifelse(cuta, ea, z) + ifelse(cutb, eb, z))
    return ta + tb + Δ * _b97_g(f.cos, γab, (s2a + s2b) / 2)
end

# Restricted (E11): n_σ = n/2 and σ_σσ = σ/4 after the floor of rule 4; both channels are cut where
# n/2 ≤ n_thr (rule 3). The density is raised to n_thr only to keep the kernels in their domains: every
# point that moves is cut off (rule 1).
@inline function _energy_density(f::WB97XD, ρ, σ)
    thr = f.thresholds
    n = _raise(ρ, thr.density)
    g = _raise(σ, thr.sigma_floor) / 4
    cut = value(ρ) / 2 <= thr.density
    t, s2 = _wb97x_d_channel(f, n / 2, g, cut)
    eσ, eαβ = _ueg_restricted(f.pw, n)
    Δ = eαβ + ifelse(cut, eσ + eσ, zero(eσ))
    return (t + t) + Δ * _b97_g(f.cos, _wb97_gammas(typeof(value(n)))[3], s2)
end

# Polarized: each channel raised to n_thr (rule 2), the channels at or below n_thr cut (rule 3) and σ_αα
# and σ_ββ floored (rule 4); the derivatives are those of the energy at the raised channels and the
# value is n·zk with the caller's n.
@inline function _energy_density(f::WB97XD, ρ::Tuple, σ::Tuple)
    thr = f.thresholds
    na, nb = _raise(ρ[1], thr.density), _raise(ρ[2], thr.density)
    saa, sbb = _raise(σ[1], thr.sigma_floor), _raise(σ[3], thr.sigma_floor)
    e = _wb97x_d_energy(f, na, nb, saa, sbb, value(ρ[1]) <= thr.density, value(ρ[2]) <= thr.density)
    return _wb97_caller_density(e, value(ρ[1]) + value(ρ[2]), value(na) + value(nb))
end

@inline _wb97_caller_density(e::Taylor, n, nr) = _with_value(e, ifelse(n == nr, value(e), n * (value(e) / nr)))
@inline _wb97_caller_density(e::Real, n, nr) = ifelse(n == nr, e, e * (n / nr))

# Rule 1: the total density below n_thr (strict); polarized, the exact sum (`_sum_below`).
@inline _cutoff(f::WB97XD, ρ::Real, σ::Real) = ρ < f.thresholds.density
@inline _cutoff(f::WB97XD, ρ::Tuple, σ::Tuple) = _two_sum_below(ρ[1], ρ[2], f.thresholds.density)
