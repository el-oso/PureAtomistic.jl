# Tao–Perdew–Staroverov–Scuseria correlation, from the spec `mgga/mgga_c_tpss.md`. Equation labels
# (E1)–(E7), forms 1–7 and rules 1–11 are those of the spec.

"""
    TPSSCorrelation{T}(β, d, C0, pbe, thresholds, tau_threshold)

Tao–Perdew–Staroverov–Scuseria correlation, Libxc's `mgga_c_tpss`, in the number type `T`: the PBE
gradient coefficient `β`, the coefficient `d` of (E1), the coefficients `C0 = (c₀, c₁, c₂, c₃)` of
C(ζ, 0), the PBE correlation `pbe` (a [`PBECorrelation`](@ref) with gradient coefficient `β`, whose
thresholds are those of this functional), the thresholds and the τ threshold. Throws an
`ArgumentError` for a `Taylor` number type, for `pbe.β ≠ β`, and for parameters that are not
finite. Built by [`tpss_c`](@ref).
"""
struct TPSSCorrelation{T} <: AbstractMGGA{T}
    β::T
    d::T
    C0::NTuple{4, T}
    pbe::PBECorrelation{T}
    thresholds::Thresholds{T}
    tau_threshold::T
    function TPSSCorrelation{T}(β, d, C0, pbe, thresholds, tau_threshold) where {T}
        T <: Taylor && _throw_input(lazy"xc: TPSS correlation needs a number type that is not a Taylor, got $T")
        β, d = convert(T, β), convert(T, d)
        c = map(x -> convert(T, x), Tuple(C0))::NTuple{4, T}
        all(isfinite, (β, d, c...)) || _throw_input(lazy"xc: TPSS correlation parameters must be finite, got β = $β, d = $d, C0 = $c")
        pbe.β == β || _throw_input(lazy"xc: TPSS correlation needs pbe.β == β, got $(pbe.β) and $β")
        return new{T}(β, d, c, pbe, thresholds, convert(T, tau_threshold))
    end
end

"""
    tpss_c(T = Float64)

TPSS correlation, Libxc's `mgga_c_tpss`: β = 0.06672455060314922, d = 2.8,
(c₀, c₁, c₂, c₃) = (0.53, 0.87, 0.50, 2.26), PBE correlation on [`lda_c_pw_mod`](@ref), with the
thresholds n_thr = 1e-15, σ_thr = 1.0000000000000027e-20, ε_ζ = 2.220446049250313e-16 and
τ_thr = 1e-20, in the number type `T`. In BigFloat the parameters are these decimals (to 256 bits),
in other types their Float64 values converted.
"""
function tpss_c(::Type{T} = Float64) where {T}
    thr = default_thresholds(T, 1.0e-15, 1.0000000000000027e-20, 2.220446049250313e-16)
    β = convert(T, _pbe_c_beta(T))
    pbe = PBECorrelation{T}(β, _pbe_gamma(T), one(T), lda_c_pw_mod(T), thr)
    d, c = _tpss_c_params(T)
    return TPSSCorrelation{T}(β, d, c, pbe, thr, convert(T, 1.0e-20))
end

# d and c₀…c₃ of spec section 5.
_tpss_c_params(::Type{T}) where {T} = (2.8, (0.53, 0.87, 0.5, 2.26))
_tpss_c_params(::Type{BigFloat}) = (big"2.8", (big"0.53", big"0.87", big"0.5", big"2.26"))

kind(::TPSSCorrelation) = :correlation

_with_number_type(f::TPSSCorrelation, ::Type{S}) where {S} = TPSSCorrelation{S}(
    convert(S, f.β), convert(S, f.d), map(x -> convert(S, x), f.C0), _with_number_type(f.pbe, S),
    _thresholds_in(S, f.thresholds), convert(S, f.tau_threshold),
)

# `tpss_c` built in S where `f` holds its parameters (`_widened`); the thresholds of `f` are kept.
@inline function _widened(f::TPSSCorrelation, ::Type{S}) where {S}
    d = tpss_c(_number_type(f))
    (f.β, f.d, f.C0) === (d.β, d.d, d.C0) || return _with_number_type(f, S)
    w = tpss_c(S)
    return TPSSCorrelation{S}(w.β, w.d, w.C0, _widened(f.pbe, S), _thresholds_in(S, f.thresholds), convert(S, f.tau_threshold))
end

# 2^(−1/3), φ(1) of (E6) (rule 8), 1/(3π²)^(2/3) of ξ² (E5), and 2^(2/3) and 2^(4/3) of form 7, in
# 256-bit BigFloat and rounded once to Float64 and Float32 at load.
const _TPSS_C_EXACT = setprecision(BigFloat, 256) do
    (inv(cbrt(big(2))), inv(cbrt(3 * big(π)^2)^2), cbrt(big(4)), cbrt(big(16)))
end
const _TPSS_C_FLOAT64 = map(Float64, _TPSS_C_EXACT)
const _TPSS_C_FLOAT32 = map(Float32, _TPSS_C_EXACT)
@inline _tpss_c_constants(::Type{R}) where {R} = map(x -> convert(R, x), _TPSS_C_EXACT)
@inline _tpss_c_constants(::Type{Float64}) = _TPSS_C_FLOAT64
@inline _tpss_c_constants(::Type{Float32}) = _TPSS_C_FLOAT32

# ε_c^PBE(n, 0, σ) per electron, (E6) at ζ = 0.
@inline function _tpss_c_pbe(pbe::PBECorrelation, n, σ)
    ε = _pw92_eps(pbe.pw, _seitz_radius(n))
    return _pbe_combine(+, ε, _pbe_H(pbe, n, one(typeof(value(n))), σ, ε))
end

# ε_σ = ε_c^PBE(n_σ, 0, σ_σσ) per electron, (E6) at ζ = 1 exactly (rule 8): φ = 2^(−1/3), f = 1, so
# the uniform-gas part is G(r_s; set 1) of PW92.
@inline function _tpss_c_channel(pbe::PBECorrelation, n, σ)
    rs = _seitz_radius(n)
    ε = _pw92_G(rs, fast_sqrt(rs), pbe.pw.params[2])
    return _pbe_combine(+, ε, _pbe_H(pbe, n, _tpss_c_constants(typeof(value(n)))[1], σ, ε))
end

# Form 7: ε_c^PBE(n_α, n_β, σ_tot) − ε_m, with ε_m = ε_c^PBE(n_m, 0, σ_mm) of the larger channel m,
# as a sum of differences, each formed from the smaller channel's share u = 2n_o/n (n = n_m + n_o,
# the raised channels): with l = log(n_m/n) = log1p(−u/2),
#     D_PW = [G₁(r_s) − G₁(r_s,m)] + (G₀ − G₁)(r_s)·(1 − f ζ⁴) + α_c(r_s)·f·(1 − ζ⁴)/f″(0),
#     1 − f = [−2^(4/3)·expm1(4l/3) − u^(4/3)]/(2^(4/3) − 2),   1 − ζ⁴ = u·(2 − u)·(1 + ζ²),
#     φ − φ_m = [2^(2/3)·expm1(2l/3) + u^(2/3)]/2,   φ_m = 2^(−1/3),
#     H − H_m = γ·[(φ³ − φ_m³)·log1p(X) + φ_m³·log1p((X − X_m)/(1 + X_m))],
# with X − X_m, y − y_m and t² − t_m² from their own differences (`_tpss_c_h_difference`), and
# u^(2/3), u^(4/3) replaced by ε_ζ^(2/3), ε_ζ^(4/3) for u < ε_ζ (rule 7). Near full polarization the
# plain difference subtracts two numbers of the size of ε_c that agree to a factor u^(2/3).
@inline function _tpss_c_major_difference(pbe::PBECorrelation, nm, no, n, gm, dS, εζ)
    R = typeof(value(n))
    pw = pbe.pw
    u = 2 * no / n
    half, third = inv(convert(R, 2)), inv(convert(R, 3))
    l = fast_log1p(u * -half)
    rsm = _seitz_radius(nm)
    rs = _seitz_radius(n)
    dx = rsm * fast_expm1(l * third)
    r, rm = fast_sqrt(rs), fast_sqrt(rsm)
    ε0 = _pw92_G(rs, r, pw.params[1])
    ε1 = _pw92_G(rs, r, pw.params[2])
    αc = -_pw92_G(rs, r, pw.params[3])
    εm = _pw92_G(rsm, rm, pw.params[2])
    dε1 = _tpss_c_g_difference(rs, r, rsm, rm, dx, pw.params[2])
    c23, c43 = _tpss_c_constants(R)[3], _tpss_c_constants(R)[4]
    omf = (-c43 * fast_expm1(l * (4 * third)) - _zeta_pow43(u, εζ)) * inv(c43 - 2)
    f = 1 - omf
    ζ = 1 - u
    omz4 = (u * (2 - u)) * (1 + ζ * ζ)
    dpw = dε1 + (ε0 - ε1) * (omf + f * omz4) + (αc * f) * omz4 * inv(pw.fz20)
    dφ = (c23 * fast_expm1(l * (2 * third)) + _pbe_pow23(u, εζ)) * half
    return dpw + _tpss_c_h_difference(pbe, n, nm, gm, dS, εm, dpw, dφ, l)
end

# G(x) − G(y) of PW92 (E1) at r_s = x and y (`rx`, `ry` their square roots, `dxy` = x − y), as
# −2A[α₁(x − y)L(x) + (1 + α₁y)(L(x) − L(y))], L = log1p(1/(2AQ)), with L(x) − L(y) a log1p of the
# difference 1/(2AQ(x)) − 1/(2AQ(y)) and Q(x) − Q(y) = (r_x − r_y)·[β₁ + β₂(r_x + r_y) + …].
@inline function _tpss_c_g_difference(x, rx, y, ry, dxy, (A, α₁, β₁, β₂, β₃, β₄))
    Qx = rx * (β₁ + rx * (β₂ + rx * (β₃ + rx * β₄)))
    Qy = ry * (β₁ + ry * (β₂ + ry * (β₃ + ry * β₄)))
    s = rx + ry
    dQ = (dxy / s) * (β₁ + β₂ * s + β₃ * (rx * rx + rx * ry + ry * ry) + β₄ * (s * (rx * rx + ry * ry)))
    dL = fast_log1p((-dQ / ((2A * Qx) * Qy)) / (1 + inv(2A * Qy)))
    return -2A * ((α₁ * dxy) * fast_log1p(inv(2A * Qx)) + (1 + α₁ * y) * dL)
end

# H − H_m of form 7 at the total density n and the larger channel n_m, σ_m = σ_mm and
# dS = σ_tot − σ_mm, from ε_m, ε − ε_m (`dpw`), φ − φ_m and l = log(n_m/n):
#     z − z_m = [−(ε − ε_m)φ_m³ + ε_m(φ³ − φ_m³)]/(γφ³φ_m³),   E − E_m = e^(z_m)·expm1(z − z_m),
#     A − A_m = −(β/γ)(E − E_m)/(E·E_m),   t² − t_m² = c·σ_tot·q²/φ² − c·σ_m·q_m²/φ_m²
#     y − y_m = (A − A_m)t² + A_m(t² − t_m²),
#     R(y) − R(y_m) = −(y − y_m)(1 − B + B(y + y_m) + B²y·y_m)/[(1 + y + By²)(1 + y_m + By_m²)],
#     X − X_m = (β/γ)[(t² − t_m²)R(y) + t_m²(R(y) − R(y_m))],   R(y) = (1 + By)/(1 + y + By²).
@inline function _tpss_c_h_difference(pbe::PBECorrelation, n, nm, gm, dS, εm, dpw, dφ, l)
    R = typeof(value(n))
    γ, βγ, B = pbe.γ, pbe.β / pbe.γ, pbe.B
    φm = _tpss_c_constants(R)[1]
    φm3 = φm * φm * φm
    φ = φm + dφ
    φ3 = φ * φ * φ
    dφ3 = dφ * (φ * φ + φ * φm + φm * φm)
    ε = εm + dpw
    z = -ε / (γ * φ3)
    zm = εm * -inv(γ * φm3)
    dz = (-dpw * φm3 + εm * dφ3) / ((γ * φ3) * φm3)
    E, Em = fast_expm1(z), fast_expm1(zm)
    dE = fast_exp(zm) * fast_expm1(dz)
    A, Am = βγ / E, βγ / Em
    dA = -βγ * dE / (E * Em)
    c = _pbe_c_t2_coefficient(R)
    q, qm = _powm76(n) * sqrt(c), _powm76(nm) * sqrt(c)
    S = gm + dS
    t2 = (S * q) * q / (φ * φ)
    tm2 = (gm * qm) * qm * inv(φm * φm)
    # t² − t_m² = (σ_tot − σ_m)·q²/φ² + t_m²·[(n_m/n)^(7/3)(φ_m/φ)² − 1], linear in the σ components:
    # a form through log(σ_tot/σ_m) has σ derivatives that grow as 1/σ_m, which at the σ floor are
    # differences of terms larger than the result by many orders of magnitude.
    dt2 = (dS * q) * q / (φ * φ) + tm2 * fast_expm1((convert(R, 7) / 3) * l - 2 * fast_log1p(dφ * inv(φm)))
    y, ym = A * t2, Am * tm2
    dy = dA * t2 + Am * dt2
    Dy, Dym = 1 + y + B * (y * y), 1 + ym + B * (ym * ym)
    Ry, Rym = (1 + B * y) / Dy, (1 + B * ym) / Dym
    dR = -dy * ((1 - B) + B * (y + ym) + (B * B) * (y * ym)) / (Dy * Dym)
    X, Xm = βγ * t2 * Ry, βγ * tm2 * Rym
    dX = βγ * (dt2 * Ry + tm2 * dR)
    return γ * (dφ3 * fast_log1p(X) + φm3 * fast_log1p(dX / (1 + Xm)))
end

# The share u = 2n_o/n of the smaller channel below which form 7 forms the larger channel's
# bracket.
const _TPSS_C_FORM7_SHARE = 0.015625

# Whether form 7 applies at the caller's channel densities a and b (`_TPSS_C_FORM7_SHARE`); the two
# forms are one function, so the switch may be decided on any inputs. The test reads no field of the
# functional: in the array layer's polarized point loop with Float32 inputs evaluated in Float64, a
# field load inside it becomes a value carried from one iteration to the next (load PRE), which
# keeps the loop from vectorizing.
@inline _tpss_c_form7(a::Real, b::Real) = 2 * min(a, b) < _TPSS_C_FORM7_SHARE * (a + b)

# ε_c^PBE − ε_α and ε_c^PBE − ε_β from P = ε_c^PBE at the raised channels a and b: the plain
# differences, and with Val(true) the larger channel's by form 7 where `f7` (`_tpss_c_form7`) holds.
@inline function _tpss_c_differences(f::TPSSCorrelation, ::Val{false}, P, a, b, n, ga, gab, gb, f7::Bool = false)
    return P - _tpss_c_channel(f.pbe, a, ga), P - _tpss_c_channel(f.pbe, b, gb)
end

@inline function _tpss_c_differences(f::TPSSCorrelation, ::Val{true}, P, a, b, n, ga, gab, gb, f7::Bool)
    pa, pb = _tpss_c_differences(f, Val(false), P, a, b, n, ga, gab, gb)
    alarger = value(a) >= value(b)
    nm, no = ifelse(alarger, _tpss_c_like(a, b), _tpss_c_like(b, a)), ifelse(alarger, _tpss_c_like(b, a), _tpss_c_like(a, b))
    gm = ifelse(alarger, _tpss_c_like(ga, gb), _tpss_c_like(gb, ga))
    go = ifelse(alarger, _tpss_c_like(gb, ga), _tpss_c_like(ga, gb))
    # σ_tot − σ_m of the σ_tot of rule 6: where σ_tot is raised to the floor (as `_tpss_c_pieces`
    # raises it, value only) the value is floor − σ_m, else the exact 2σ_αβ + σ_o.
    R = typeof(value(n))
    fl = convert(R, f.thresholds.sigma_floor)
    dS = 2 * gab + go
    dS = ifelse(value(_sigma_total(ga, gab, gb)) < fl, _series_with_value(dS, fl - value(gm)), dS)
    dm = _tpss_c_major_difference(f.pbe, nm, no, n, gm, dS, convert(R, f.thresholds.zeta))
    da = ifelse(f7 & alarger, _tpss_c_like(dm, pa), _tpss_c_like(pa, dm))
    db = ifelse(f7 & !alarger, _tpss_c_like(dm, pb), _tpss_c_like(pb, dm))
    return da, db
end

# `x` in the series type of x + y: `x` itself where the two types agree (so that no zero is added),
# x + zero(y) otherwise.
@inline _tpss_c_like(x::T, ::T) where {T} = x
@inline _tpss_c_like(x, y) = x + zero(y)

# The bracket min(ε_c^PBE − ε_σ, 0) of form 3, with the strict tie convention: ε_c^PBE − ε_σ where it
# is below 0, else the constant 0 (every derivative 0); also 0 for a screened channel (rule 9).
@inline _tpss_c_bracket(d, screened::Bool) = ifelse(screened | !(value(d) < 0), zero(d), d)

# The energy per volume from the pieces at the values after the rules: (E1) e = n·ε(1 + d·ε·z³), with
# n·ε^rev = E_P·(1 − z)(1 + z) + X·z² (form 3), E_P = n·ε_c^PBE, X = (1 + C)·Σ_σ n_σ·bracket_σ,
# z = σ/(8nτ). 1 − z² takes the value (1 − z)(1 + z) with 1 − z = `y` of form 6, and the series of
# 1 − z²: the series of (1 − z)·(1 + z) forms each derivative as a difference of terms larger than
# it by about 1/z.
@inline function _tpss_c_outer(f::TPSSCorrelation, EP, X, n, σ, τ, y)
    z = σ / ((8 * n) * τ)
    z2 = z * z
    w = _series_with_value(1 - z2, y * (1 + value(z)))
    nε = EP * w + X * z2
    ε = nε / n
    return nε * (1 + (f.d * ε) * (z * z2))
end

# (E7) restricted, after rules 3 and 4: ε_c^PBE(n, 0, σ), both channels ε_c^PBE(n/2, 1, σ/4), C = c₀,
# and both channels screened for n ≤ 2n_thr (rule 9). The density is raised to n_thr only to keep the
# fast functions in their domains; every point that the raise moves is cut off (rule 1).
@inline function _energy_density(f::TPSSCorrelation, ρ, σ, τ)
    thr = f.thresholds
    n = _raise(ρ, thr.density)
    g, t = _mgga_floors(f, n, σ, τ)
    P = _tpss_c_pbe(f.pbe, n, g)
    B = _tpss_c_bracket(P - _tpss_c_channel(f.pbe, n / 2, g / 4), value(ρ) <= 2 * thr.density)
    # Form 6: D = 8nτ − σ with one rounding, σ after the floor of rule 3.
    vn, vt = value(n), value(t)
    y = max(fma(8 * vn, vt, -max(value(σ), convert(typeof(vn), thr.sigma_floor))), zero(vn)) / ((8 * vn) * vt)
    return _tpss_c_outer(f, n * P, ((1 + f.C0[1]) * n) * B, n, g, t, y)
end

# The pieces of the polarized evaluation, at the inputs after rules 2–6: E_P = n·ε_c^PBE(n_α, n_β,
# σ_tot) (the series of `_pbe_c_energy_flagged`, σ seed raised by `raise`), X = (1 + C(ζ, ξ))·
# Σ_σ n_σ·bracket_σ, the total density n of the raised channels, σ_tot, τ = τ_α + τ_β after the τ
# floor, and the value of 1 − z of form 6.
@inline function _tpss_c_pieces(f::TPSSCorrelation, ρ::Tuple, σ::Tuple, τ::Tuple, raise::Val, form7::Val = Val(true))
    thr = f.thresholds
    a = _raise(ρ[1], thr.density)
    b = _raise(ρ[2], thr.density)
    n = a + b
    R = typeof(value(n))
    fl = convert(R, thr.sigma_floor)
    fa, fb = max(value(σ[1]), fl), max(value(σ[3]), fl)
    ga, ta = _mgga_floors(f, a, σ[1], τ[1])
    gb, tb = _mgga_floors(f, b, σ[3], τ[2])
    gab = _mgga_sigma_ab(σ[2], ga, fa, gb, fb)
    S = _raise(_sigma_total(ga, gab, gb), fl)
    EP = first(_pbe_c_energy_flagged(f.pbe, (a, b), (ga, gab, gb), +, identity, raise))
    P = EP / n
    da, db = _tpss_c_differences(f, form7, P, a, b, n, ga, gab, gb, _tpss_c_form7(value(ρ[1]), value(ρ[2])))
    Ba = _tpss_c_bracket(da, value(ρ[1]) <= thr.density)
    Bb = _tpss_c_bracket(db, value(ρ[2]) <= thr.density)
    # (E4)–(E5) with forms 1 and 2: u = n_α/n, v = n_β/n, ξ²·[(2u)^(−4/3) + (2v)^(−4/3)]/2 with
    # ξ² = (v²σ_αα − 2uvσ_αβ + u²σ_ββ)·n^(−8/3)/(3π²)^(2/3), no power of n beyond n^(−4/3) formed.
    u = a / n
    v = b / n
    ζ = u - v
    ζ2 = ζ * ζ
    c0, c1, c2, c3 = f.C0
    C0 = c0 + ζ2 * (c1 + ζ2 * (c2 + ζ2 * c3))
    q = fast_invcbrt(n)
    q2 = q * q
    q4 = q2 * q2
    num = (v * v) * ga - (2 * (u * v)) * gab + (u * u) * gb
    ma = fast_invcbrt(2 * u)
    mb = fast_invcbrt(2 * v)
    k = (num * q4) * (q4 * (_tpss_c_constants(R)[2] / 2))
    h = 1 + k * ((ma * ma) * (ma * ma) + (mb * mb) * (mb * mb))
    h2 = h * h
    C = C0 / (h2 * h2)
    X = (1 + C) * (a * Ba + b * Bb)
    t = ta + tb
    # Form 6: 1 − z = D/(8nτ), D = D_α + D_β + D_×, D_σ = max(fma(8n_σ, τ_σ, −σ_σσ), 0) from σ_σσ
    # after the floor, D_× = 8(n_α τ_β + n_β τ_α) − 2σ_αβ.
    va, vb, vta, vtb = value(a), value(b), value(ta), value(tb)
    Da = max(fma(8 * va, vta, -fa), zero(R))
    Db = max(fma(8 * vb, vtb, -fb), zero(R))
    Dx = 8 * (va * vtb + vb * vta) - 2 * value(gab)
    y = ((Da + Db) + Dx) / ((8 * value(n)) * value(t))
    return EP, X, n, S, t, y
end

# (E1)–(E7) polarized as one series in the input variables. zk = e/n is ε at the raised channels
# (rule 2): the value is the caller's n times it.
@inline function _energy_density(f::TPSSCorrelation, ρ::Tuple, σ::Tuple, τ::Tuple)
    EP, X, n, S, t, y = _tpss_c_pieces(f, ρ, σ, τ, Val(true))
    e = _tpss_c_outer(f, EP, X, n, S, t, y)
    return _series_with_value(e, value(e) * ((value(ρ[1]) + value(ρ[2])) / value(n)))
end

@inline _cutoff(f::TPSSCorrelation, ρ::Real, σ::Real, τ::Real) = ρ < f.thresholds.density
@inline _cutoff(f::TPSSCorrelation, ρ::Tuple, σ::Tuple, τ::Tuple) = _mgga_total_cut(f, ρ)

# Seeds. Densities at max(n, m) with n the total of the raised channels (restricted: the density
# raised); every σ component at max(min(st, 8nτ_r), m), the smaller of the t-scale of PBE (t² = 1)
# and the σ at which z = 1; τ (τα and τβ alike) at max(τ_r, m), the τ after the floor.
@inline function _tpss_c_seeds(f::TPSSCorrelation, n::R, φ::R, τr::R) where {R}
    m = _seed_minimum(R)
    return max(n, m), max(min(_pbe_t_scale(n, φ), (8 * n) * τr), m), max(τr, m)
end

@inline function _seed_scales(f::TPSSCorrelation, ::Val{K}, ρ::R, σ::R, τ::R) where {K, R}
    n = max(ρ, convert(R, f.thresholds.density))
    return _tpss_c_seeds(f, n, one(R), max(τ, convert(R, f.tau_threshold)))
end

@inline function _seed_scales(f::TPSSCorrelation, ::Val{K}, ρ::NTuple{2, R}, σ::NTuple{3, R}, τ::NTuple{2, R}) where {K, R}
    thr = f.thresholds
    a, b = max(ρ[1], convert(R, thr.density)), max(ρ[2], convert(R, thr.density))
    t = convert(R, f.tau_threshold)
    φ = _pbe_phi(_zeta_parts(a, b)..., convert(R, thr.zeta))
    sn, sσ, sτ = _tpss_c_seeds(f, a + b, φ, max(τ[1], t) + max(τ[2], t))
    return (sn, sn, sσ, sσ, sσ, sτ, sτ)
end

# Polarized derivatives (seven inputs). The pieces of `_tpss_c_pieces` are series in the input
# variables over at most the five of (ρα, ρβ, σαα, σαβ, σββ); the outer function of
# `_tpss_c_outer`, in which τ enters only through z, is a series in its own five variables
# (E_P, X, n, σ_tot, τ). The two are combined at the output (`_tpss_c_combine`).
@inline function _derivatives_at(f::TPSSCorrelation, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, τ::NTuple{2, Real})
    r, g, t = _mgga_point(_result_type(f, ρ, σ, τ), ρ, σ, τ)
    return _tpss_c_polarized(f, k, (r..., g..., t...), _seed_scales(f, k, r, g, t), Val(true))
end

# The array layer's point loop evaluates every polarized point without form 7 (`_tpss_c_pieces`
# with Val(false)), so that its cost falls only on the points near full polarization: those where
# form 7 applies (`_seeds_raised`, the same test on the inputs in the number type of `f`)
# are evaluated again by `_derivatives_at` in the raised pass.
@inline function _derivatives_default(f::TPSSCorrelation, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, τ::NTuple{2, Real})
    r, g, t = _mgga_point(_result_type(f, ρ, σ, τ), ρ, σ, τ)
    return _tpss_c_polarized(f, k, (r..., g..., t...), _seed_scales(f, k, r, g, t), Val(false)), false
end

@inline _may_raise(::TPSSCorrelation, ::Type{S}, ::Val) where {S} = S <: Union{Float32, Float64}
@inline _seeds_raised(f::TPSSCorrelation, ::Val, ρ::Real, σ::Real, τ::Real) = false
@inline function _seeds_raised(f::TPSSCorrelation, ::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, τ::NTuple{2, Real})
    R = _number_type(f)
    return _tpss_c_form7(convert(R, ρ[1]), convert(R, ρ[2]))
end

@inline function _tpss_c_polarized(f::TPSSCorrelation, ::Val{K}, x::NTuple{7, R}, s::NTuple{7, R}, form7::Val) where {K, R}
    v = _seed(Val(K), x, s)
    EP, X, n, S, t, y = _tpss_c_pieces(f, (v[1], v[2]), (v[3], v[4], v[5]), (v[6], v[7]), Val(K >= 3), form7)
    u = (EP, X, n, S, t)
    # G's seed scales: the magnitude of each piece's value; X (zero where both brackets are) takes
    # that of E_P, which it is added to.
    m = _seed_minimum(R)
    ce = max(abs(value(EP)), m)
    c = (ce, max(abs(value(X)), ce), max(value(n), m), max(value(S), m), max(value(t), m))
    G = _tpss_c_outer(f, _seed(Val(K), map(value, u), c)..., y)
    d = _tpss_c_combine(Val(K), G, ntuple(@inline(i -> u[i] * inv(c[i])), Val(5)), map(inv, s))
    cut = _mgga_total_cut(f, (x[1], x[2]))
    e = value(G) * ((x[1] + x[2]) / value(n))
    return _outputs(
        Val(K), Val(2), Val(3), Val(2),
        ntuple(i -> ifelse(cut, zero(d[i]), i == 1 ? e : d[i]), Val(length(d)))
    )
end

# The derivatives in the input variables of G(u), with G a series in its own variables seeded at
# the values of the series u (each u[a] divided by G's seed scale of variable a), and `is` the
# inverse seed scales of the input variables. From order 3 by `substitute`; at orders 0 to 2 by the
# chain rule written out over the stored coefficients (`_tpss_c_chain`), so that no series over
# more variables than G or one u[a] has is formed.
@inline _tpss_c_combine(k::Val{K}, G, u, is) where {K} = K <= 2 ? _tpss_c_chain(k, G, u, is) : derivatives(substitute(G, u), is)

# The chain rule of `_tpss_c_combine` at orders 0 to 2, over the stored coefficients of G and of each
# u[a] (a coefficient outside a mask is a structural zero and is left out): with G = Σ g_α h^α and
# h_a = u[a] − value(u[a]) = Σ_i u_a,i x_i + Σ_{i≤j} u_a,ij x_i x_j, the coefficient of x_i is
# Σ_a g_a u_a,i and that of x_i x_j is Σ_a g_a u_a,ij + Σ_{a≤b} g_ab·[x_i x_j](h_a h_b); each is
# scaled to the derivative as `derivatives` does.
@generated function _tpss_c_chain(::Val{K}, G::Taylor{NG, K, MG}, u::Tuple, is::NTuple{N}) where {K, NG, MG, N}
    stored(n, M) = filter(α -> all(i -> iszero(α[i]) || isodd(M >> (i - 1)), 1:n), PureTaylor.multi_indices(Val(n), Val(K)))
    posg = Dict(α => j for (j, α) in enumerate(stored(NG, MG)))
    posu = map(u.parameters) do P
        Dict(α => j for (j, α) in enumerate(stored(P.parameters[1], P.parameters[3])))
    end
    unit(n, i) = ntuple(k -> Int(k == i), n)
    gc(α) = haskey(posg, α) ? :(G.c[$(posg[α])]) : nothing
    uc(a, α) = haskey(posu[a], α) ? :(u[$a].c[$(posu[a][α])]) : nothing
    mul(x, y) = isnothing(x) || isnothing(y) ? nothing : :($x * $y)
    add(ts) = (ts = filter(!isnothing, ts); isempty(ts) ? nothing : length(ts) == 1 ? ts[1] : Expr(:call, :+, ts...))
    A = length(u.parameters)
    terms = map(PureTaylor.multi_indices(Val(N), Val(K))) do β
        iszero(sum(β)) && return :(G.c[1])
        i, j = findfirst(>(0), β), findlast(>(0), β)
        ts = Any[mul(gc(unit(NG, a)), uc(a, β)) for a in 1:A]
        if sum(β) == 2
            for a in 1:A, b in a:A
                ai, aj, bi, bj = uc(a, unit(N, i)), uc(a, unit(N, j)), uc(b, unit(N, i)), uc(b, unit(N, j))
                p = a == b ? (i == j ? mul(ai, aj) : mul(2, mul(ai, aj))) :
                    i == j ? mul(ai, bj) : add([mul(ai, bj), mul(aj, bi)])
                push!(ts, mul(gc(unit(NG, a) .+ unit(NG, b)), p))
            end
        end
        c = add(ts)
        isnothing(c) && return :(zero(eltype(G.c)))
        sum(β) == 1 && return :($c * is[$i])
        return i == j ? :($c * ((2 * is[$i]) * is[$i])) : :($c * (is[$i] * is[$j]))
    end
    return Expr(:block, Expr(:meta, :inline), Expr(:tuple, terms...))
end

# In pure Float32 an order-1 entry exceeds its per-entry bound at a polarized oracle-grid point (the
# item "tpss_c in Float32" asserts it), so orders from 1 are evaluated in Float64.
_float32_max_order(::Type{<:TPSSCorrelation}) = 0

# Restricted inputs never take form 7 (`_seeds_raised`), so the array layer tests no point of them.
@inline _tested_functionals(::TPSSCorrelation, ::Val, ::AbstractVector, ::AbstractVector, ::AbstractVector) = ()
