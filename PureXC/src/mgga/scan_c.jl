# SCAN correlation of Sun, Ruzsinszky and Perdew, from the spec `mgga/mgga_c_scan.md`. Equation
# labels (E1)–(E5) and rules 1–9 are those of the spec.

"""
    SCANCorrelation{T}(thresholds, tau_threshold)

SCAN correlation, Libxc's `mgga_c_scan`, in the number type `T`, with the thresholds and the τ
threshold. The functional has no parameters: its constants (spec section 5) are those of the
spec rounded once to `T`. Throws an `ArgumentError` for a `Taylor` number type. Built by
[`scan_c`](@ref).
"""
struct SCANCorrelation{T} <: AbstractMGGA{T}
    thresholds::Thresholds{T}
    tau_threshold::T
    function SCANCorrelation{T}(thresholds, tau_threshold) where {T}
        T <: Taylor && _throw_input(lazy"xc: SCAN correlation needs a number type that is not a Taylor, got $T")
        return new{T}(thresholds, convert(T, tau_threshold))
    end
end

"""
    scan_c(T = Float64)

SCAN correlation, Libxc's `mgga_c_scan`, on PW92 with the constants of [`lda_c_pw_mod`](@ref):
c₁c = 0.64, c₂c = 1.5, d_c = 0.7, b₁c = 0.0285764, b₂c = 0.0889, b₃c = 0.125541,
β₀ = 0.06672455060314922, β(r_s) = β₀(1 + 0.1r_s)/(1 + 0.1778r_s), γ = (1 − ln 2)/π²,
χ_∞ = 0.12802585262625815 and G = 2.363, with the thresholds n_thr = 1e-15,
σ_thr = 1.0000000000000027e-20, ε_ζ = 2.220446049250313e-16 and τ_thr = 1e-20, in the number type `T`.
"""
scan_c(::Type{T} = Float64) where {T} = SCANCorrelation{T}(
    default_thresholds(T, 1.0e-15, 1.0000000000000027e-20, 2.220446049250313e-16), convert(T, 1.0e-20)
)

kind(::SCANCorrelation) = :correlation

_with_number_type(f::SCANCorrelation, ::Type{S}) where {S} =
    SCANCorrelation{S}(_thresholds_in(S, f.thresholds), convert(S, f.tau_threshold))

# The constants of (E1)–(E5), in 256-bit BigFloat, and rounded once to Float64 and Float32 at load:
# the decimals of section 5 and the derived constants r_s = c_r·n^(−1/3) with c_r = (3/(4π))^(1/3),
# √c_r, s² = σ·n^(−8/3)/c_p with c_p = 4(3π²)^(2/3), t² = (c_t2/c_r)·s²·n^(1/3)/φ² with
# c_t2 = (3π²/16)^(2/3), τ_unif = c_u·n^(5/3) with c_u = (3/10)(3π²)^(2/3), τ_unif·d_s =
# c_u6·(n_α^(5/3) + n_β^(5/3)) with c_u6 = (3/10)(6π²)^(2/3), 2^(1/3), 1/(2^(4/3) − 2) of f(ζ), and
# the reciprocals the evaluation multiplies by.
const _SCAN_C_EXACT = setprecision(BigFloat, 256) do
    π2 = big(π)^2
    γ = (1 - log(big(2))) / π2
    b1c = big"0.0285764"
    cr = cbrt(3 / (4 * big(π)))
    cp = 4 * cbrt(3 * π2)^2
    cu = 3 * cbrt(3 * π2)^2 / 10
    k2 = cbrt(big(2))
    return (;
        c1 = big"0.64", c2 = big"1.5", d = big"0.7", b1c, b2c = big"0.0889", b3c = big"0.125541",
        β0 = big"0.06672455060314922", βa = big"0.1", βb = big"0.1778", γ, iγ = inv(γ), ib1c = inv(b1c),
        χ = big"0.12802585262625815", G = big"2.363",
        cr, scr = sqrt(cr), icp = inv(cp), t2r = cbrt(3 * π2 / 16)^2 / cr, cu,
        cu6 = 3 * cbrt(6 * π2)^2 / 10, k2, ifz = inv(2 * k2 - 2),
    )
end
const _SCAN_C_FLOAT64 = map(Float64, _SCAN_C_EXACT)
const _SCAN_C_FLOAT32 = map(Float32, _SCAN_C_EXACT)
@inline _scan_c_constants(::Type{R}) where {R} = map(x -> convert(R, x), _SCAN_C_EXACT)
@inline _scan_c_constants(::Type{Float64}) = _SCAN_C_FLOAT64
@inline _scan_c_constants(::Type{Float32}) = _SCAN_C_FLOAT32

# The PW92 parameters (the three sets of (E1) of `lda/lda_c_pw.md`) and f''(0) of `lda_c_pw_mod`
# in the value type R.
const _SCAN_C_PW_FLOAT64 = lda_c_pw_mod(Float64)
const _SCAN_C_PW_FLOAT32 = lda_c_pw_mod(Float32)
@inline _scan_c_pw(::Type{R}) where {R} = lda_c_pw_mod(R)
@inline _scan_c_pw(::Type{Float64}) = _SCAN_C_PW_FLOAT64
@inline _scan_c_pw(::Type{Float32}) = _SCAN_C_PW_FLOAT32


# 1 − (1 + x)^(−1/4) for x ≥ 0, which is 1 − g of (E3) and 1 − g_∞ of (E4): the value as
# x/((1 + x)(1 + q)(1 + q²)) with q = (1 + x)^(−1/4), from 1 − q⁴ = x/(1 + x), and the series part
# that of −(1 + x)^(−1/4), one composition. Neither has the cancellation of 1 − q at small x.
@inline function _scan_c_om14(x::Taylor)
    x0 = value(x)
    iu = inv(1 + x0)
    q = fast_sqrt(fast_sqrt(iu))
    v = (x0 * iu) / ((1 + q) * (1 + q * q))
    return _scan_value_as(-_scan_power(1 + x, -one(x0) / 4, q, iu), v)
end
@inline function _scan_c_om14(x::Real)
    iu = inv(1 + x)
    q = fast_sqrt(fast_sqrt(iu))
    return (x * iu) / ((1 + q) * (1 + q * q))
end

# (1 − (1 + y)^(−1/4))/y = q⁴/((1 + q)(1 + q²)) with q = (1 + y)^(−1/4), for y ≥ 0; on a series it is
# composed as one univariate function of y (`_scan_through`), so its coefficients carry no
# cancellation of y's own.
@inline function _scan_c_h14(y)
    iu = inv(1 + y)
    q = fast_sqrt(fast_sqrt(iu))
    return iu / ((1 + q) * (1 + q * q))
end

# ε_c of (E1) from ε_c^LSDA1, φ³ (with 1/φ³), t², s², r_s, √r_s, the factor
# G_c(ζ) of (E4) and α = t/u with its value α₀: (E2)–(E4) with the accurate forms of section 4, and (E1) as
# ε_c¹·(1 − f_c) + ε_c⁰·f_c (`_scan_switch_pair`). Near full polarization ε_c⁰ (∝ 1 − ζ¹²) is far
# below ε_c¹, and where f_c is near 1 the form ε_c¹ + f_c·(ε_c⁰ − ε_c¹) leaves a rounding of ε_c¹.
@inline function _scan_c_mix(c, εL, φ3, iφ3, t2, s2, rs, r, Gc, t, u, a0, X)
    # The argument is the z of `_pbe_y` in `pbe_c.jl`: inside the domain of `fast_expm1` by the largest accepted density.
    w1 = fast_expm1(-(εL * iφ3) * c.iγ)
    β = (c.β0 * (1 + c.βa * rs)) / (1 + c.βb * rs)
    y = (4 * β) * t2 / (c.γ * w1)
    # w₁(1 − g(y)) = (4β/γ)·t²·h(y), y = 4At², A = β/(γw₁): the product w₁·(1 − g) would cancel the
    # dependence on w₁ that 1/w₁ in A brings, in every derivative.
    ε1 = εL + (c.γ * φ3) * fast_log1p(((4 * c.iγ) * β) * (t2 * _scan_through(_scan_c_h14, y)))
    εL0 = -c.b1c / ((1 + c.b2c * r) + c.b3c * rs)
    w0 = fast_expm1(-εL0 * c.ib1c)
    ε0 = (εL0 + c.b1c * fast_log1p(w0 * _scan_c_om14((4 * c.χ) * s2))) * Gc
    fc, gc = _scan_switch_pair(t, u, a0, c.c1, c.c2, c.d, X)
    return ε1 * gc + ε0 * fc
end

# (E5), restricted, at the density n ≥ n_thr and σ, τ after rules 3–5: ζ = 0, so φ = d_x = d_s =
# G_c = 1 and ε_c^LSDA1 is the paramagnetic PW92 fit alone. r_s, √r_s, n^(1/3), n^(−4/3) and
# n^(−5/3) are compositions of n from one cube root (`_scan_power`); s² = ((σ·n^(−4/3))/c_p)·n^(−4/3)
# forms no n^(−8/3), whose leading coefficients exceed floatmax(Float32) near n_thr. α = t/u with
# t = τ − σ/(8n), whose value is D/(8n) with D = 8nτ − σ ≥ 0 given (`_scan_c_tau_excess`), and
# u = c_u·n^(5/3).
@inline function _scan_c_restricted(f::SCANCorrelation, n, σ, τ, D)
    R = typeof(value(n))
    c = _scan_c_constants(R)
    n0 = value(n)
    cn, y = _scan_cbrt(n0, Val(2))
    ix = inv(n0)
    i43 = inv(n0 * cn)
    rs = c.cr * _scan_power(n, -one(R) / 3, y, ix)
    r = c.scr * _scan_power(n, -one(R) / 6, fast_sqrt(y), ix)
    εL = _pw92_G(rs, r, _scan_c_pw(R).params[1])
    q43 = _scan_power(n, convert(R, -4) / 3, i43, ix)
    s2 = ((σ * q43) * c.icp) * q43
    t2 = (c.t2r * s2) * _scan_power(n, one(R) / 3, cn, ix)
    t = _scan_value_as(τ - (σ * _scan_power(n, -one(R), ix, ix)) / 8, D * ix / 8)
    u = c.cu * _scan_power(n, convert(R, 5) / 3, n0 * (cn * cn), ix)
    o = one(R)
    return n * _scan_c_mix(c, εL, o, o, t2, s2, rs, r, o, t, u, value(t) / value(u), _scan_cutoff(R))
end

# (E1)–(E4) polarized: n_r·ε_c at the raised channels a and b, σ_tot and τ_tot after rules 2–8.
# n_a^(1/3), n_b^(1/3) and n^(−1/3) are compositions from three cube roots, and every power of n from
# them. The smaller channel's u = 2n_σ/n_r and u^(1/3) are products of channel and total series; the
# larger channel's u is 2 minus the smaller one and its u^(1/3) a composition of that series, since
# its own product would cancel in the derivatives along the larger channel (1/(3n_σ) each, against
# an exact 2n_small/n_r²). u± take the values of one scalar division each, on which rule 7 is
# decided. Rule 7 replaces u±^p by ε_ζ^p where u± < ε_ζ in φ, d_x (in f(ζ) of PW92 and in
# G_c) and the factor u₋u₊ of 1 − ζ¹² = u₋u₊(1 + ζ²)(1 + ζ⁴ + ζ⁸); ζ and PW92's 1 − ζ⁴ = u₋u₊(1 + ζ²)
# use the unreplaced u±. τ_unif·d_s = c_u6·(n_a^(5/3) + n_b^(5/3)) has no u±.
@inline function _scan_c_piece(f::SCANCorrelation, a, b, σt, τt, D)
    R = typeof(value(a))
    c = _scan_c_constants(R)
    pw = _scan_c_pw(R)
    εζ = convert(R, f.thresholds.zeta)
    n = a + b
    a0, b0, n0 = value(a), value(b), value(n)
    ca, ya = _scan_cbrt(a0, Val(2))
    cb, yb = _scan_cbrt(b0, Val(2))
    cn, y = _scan_cbrt(n0, Val(2))
    ix = inv(n0)
    a13 = _scan_power(a, one(R) / 3, ca, (ya * ya) * ya)
    b13 = _scan_power(b, one(R) / 3, cb, (yb * yb) * yb)
    n13i = _scan_power(n, -one(R) / 3, y, ix)
    ni = _scan_power(n, -one(R), ix, ix)
    alarger = a0 >= b0
    # a and b are seeded along different directions, so they are of different series types; the
    # smaller channel is chosen after its product with n⁻¹, whose type covers both directions, so
    # that both branches return one concrete type.
    us = _scan_value_as(alarger ? (2 * b) * ni : (2 * a) * ni, 2 * ifelse(alarger, b0, a0) / n0)
    ul = _scan_value_as(2 - us, 2 * ifelse(alarger, a0, b0) / n0)
    up, um = ifelse(alarger, ul, us), ifelse(alarger, us, ul)
    up0, um0 = value(up), value(um)
    ζ = ifelse(alarger, 1 - um, up - 1)
    s13 = (c.k2 * ifelse(alarger, b13, a13)) * n13i
    l13 = _scan_power(ul, one(R) / 3, (c.k2 * ifelse(alarger, ca, cb)) * y, inv(value(ul)))
    p13, m13 = ifelse(alarger, l13, s13), ifelse(alarger, s13, l13)
    e13 = first(_scan_cbrt(εζ, Val(2)))
    pcut, mcut = up0 < εζ, um0 < εζ
    p23 = ifelse(pcut, zero(p13) + e13 * e13, p13 * p13)
    m23 = ifelse(mcut, zero(m13) + e13 * e13, m13 * m13)
    p43 = ifelse(pcut, zero(p13) + εζ * e13, up * p13)
    m43 = ifelse(mcut, zero(m13) + εζ * e13, um * m13)
    φ = (p23 + m23) / 2
    dx = (p43 + m43) / 2
    ζ2 = ζ * ζ
    ζ4 = ζ2 * ζ2
    pmr = ifelse(pcut, zero(up) + εζ, up) * ifelse(mcut, zero(um) + εζ, um)
    omz12 = (pmr * (1 + ζ2)) * ((1 + ζ4) + ζ4 * ζ4)
    rs = c.cr * n13i
    r = fast_sqrt(rs)
    g0, g1, g2 = _pw92_G(rs, r, pw.params[1]), _pw92_G(rs, r, pw.params[2]), _pw92_G(rs, r, pw.params[3])
    fz = (2 * dx - 2) * c.ifz
    εL = g0 + ((-g2) * fz * inv(pw.fz20)) * ((um * up) * (1 + ζ2)) + ((g1 - g0) * fz) * ζ4
    tud = c.cu6 * (a * (a13 * a13) + b * (b13 * b13))
    i43 = inv(n0 * cn)
    q43 = _scan_power(n, convert(R, -4) / 3, i43, ix)
    s2 = ((σt * q43) * c.icp) * q43
    iφ = inv(φ)
    iφ2 = iφ * iφ
    t2 = ((c.t2r * s2) * _scan_power(n, one(R) / 3, cn, ix)) * iφ2
    t = _scan_value_as(τt - (σt * ni) / 8, D * ix / 8)
    Gc = (1 - c.G * (dx - 1)) * omz12
    return n * _scan_c_mix(c, εL, (φ * φ) * φ, iφ2 * iφ, t2, s2, rs, r, Gc, t, tud, value(t) / value(tud), _scan_cutoff(R))
end

# Rules 3–5 restricted (`_mgga_floors`); the density is raised to n_thr only to keep the fast
# functions in their domains, and every point that the raise moves is cut off (rule 1).
@inline function _energy_density(f::SCANCorrelation, ρ, σ, τ)
    n = _raise(ρ, f.thresholds.density)
    g, t = _mgga_floors(f, n, σ, τ)
    vn, vt = value(n), value(t)
    return _scan_c_restricted(f, n, g, t, _scan_c_tau_excess(vn, vt, max(value(σ), convert(typeof(vn), f.thresholds.sigma_floor))))
end

# D = 8nτ − σ ≥ 0 at the density n and the τ after the τ floor, from the σ after the σ floor and before
# the cap, in one rounding: zero where the cap acts. α = D/(8n·τ_unif·d_s) has no cancellation where
# τ is near τ^W = σ/(8n), where τ − σ/(8n) from the capped σ would carry the rounding of 8nτ
# relative to τ.
@inline _scan_c_tau_excess(n, τ, σ) = max(fma(8 * n, τ, -σ), zero(n))

# Rule 1: the total density below n_thr (strict); polarized, the exact sum (`_mgga_total_cut`).
@inline _cutoff(f::SCANCorrelation, ρ::Real, σ::Real, τ::Real) = ρ < f.thresholds.density
@inline _mgga_total_cut(f::SCANCorrelation, ρ::Tuple) = _two_sum_below(ρ[1], ρ[2], f.thresholds.density)
@inline _cutoff(f::SCANCorrelation, ρ::Tuple, σ::Tuple, τ::Tuple) = _mgga_total_cut(f, ρ)

# Restricted seeds: the density at max(n, n_thr, m), σ at max(g, 4(3π²)^(2/3)n^(8/3), m) with g the
# σ after rules 3–5, and τ at max(τ_r, τ_unif, m) with τ_r the τ after rule 4. A capped point has
# the seeds of the point (8nτ_r, τ), so its outputs are those at the capped σ bit for bit.
@inline function _seed_scales(f::SCANCorrelation, ::Val{K}, ρ::R, σ::R, τ::R) where {K, R}
    m = _seed_minimum(R)
    n = max(ρ, convert(R, f.thresholds.density))
    t = max(τ, convert(R, f.tau_threshold))
    g = min(max(abs(σ), convert(R, f.thresholds.sigma_floor)), (8 * n) * t)
    return (max(n, m), max(g, _sigma_size(n), m), max(t, _tau_size(n), m))
end

# The variables of the polarized piece after rules 2–8, as values: the raised channels, σ_tot from
# the components after the floor and the cap with σ_αβ rescaled (`_mgga_sigma_ab`), raised to the σ
# floor, τ_tot = τ_α + τ_β after the τ floor, and D = 8nτ_tot − σ_tot as the sum of the channel
# terms D_σ = 8n_στ_σ − σ_σσ (`_scan_c_tau_excess`) and the cross term 8(n_ατ_β + n_βτ_α) − 2σ_αβ.
@inline function _scan_c_piece_values(f::SCANCorrelation, ρ::NTuple{2, R}, σ::NTuple{3, R}, τ::NTuple{2, R}) where {R}
    thr = f.thresholds
    a, b = _raise(ρ[1], thr.density), _raise(ρ[2], thr.density)
    fl = convert(R, thr.sigma_floor)
    fa, fb = max(σ[1], fl), max(σ[3], fl)
    ga, ta = _mgga_floors(f, a, σ[1], τ[1])
    gb, tb = _mgga_floors(f, b, σ[3], τ[2])
    gab = _mgga_sigma_ab(σ[2], ga, fa, gb, fb)
    D = (_scan_c_tau_excess(a, ta, fa) + _scan_c_tau_excess(b, tb, fb)) + (8 * (a * tb + b * ta) - 2 * gab)
    return (a, b, _raise(_sigma_total(ga, gab, gb), fl), ta + tb), max(D, zero(R))
end

# Polarized derivatives: the piece is one series in its four variables (n_α, n_β, σ_tot, τ_tot),
# seeded at the densities themselves, σ_tot at max(σ_tot, 4(3π²)^(2/3)n^(8/3), m) and τ_tot at
# max(τ_tot, τ_unif, m) with n the total of the raised channels, and its derivatives are replicated
# into the seven inputs (`_scan_c_merge`). zk = e/n is ε_c at the raised channels: the value is the
# caller's n times it.
@inline function _derivatives_at(f::SCANCorrelation, ::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, τ::NTuple{2, Real}) where {K}
    r, g, t = _mgga_point(_result_type(f, ρ, σ, τ), ρ, σ, τ)
    R = eltype(r)
    x, D = _scan_c_piece_values(f, r, g, t)
    m = _seed_minimum(R)
    n = x[1] + x[2]
    s = (max(x[1], m), max(x[2], m), max(x[3], _sigma_size(n), m), max(x[4], _tau_size(n), m))
    v = _seed(Val(K), x, s)
    d = _scan_c_mirrored(derivatives(_scan_c_piece(f, v..., D), map(inv, s)), Val(K), x[1] == x[2])
    cut = _mgga_total_cut(f, r)
    e = d[1] * ((r[1] + r[2]) / n)
    d4 = ntuple(i -> ifelse(cut, zero(d[i]), i == 1 ? e : d[i]), Val(length(d)))
    return _outputs(Val(K), Val(2), Val(3), Val(2), _scan_c_merge(Val(K), d4))
end

# Whether the evaluators of scan_x and scan_c, also in the sum scan, leave out the rule for equal channels at order 1: on aarch64 the loop of scan_c is 1.2
# times faster without it (Apple M-series), on x86-64 it is slower (AVX-512). At equal channels the outputs have the same bits either way;
# at equal densities with unequal σ or τ the two entries of vrho have equal bits only on aarch64, and differ by rounding elsewhere.
const _SCAN_UNRULED = Sys.ARCH === :aarch64

# The piece takes σ and τ only as their totals over the channels (σ_tot, τ_tot, and D formed from them), so that at equal densities its two
# density derivatives of order 1 are equal for any σ and τ of the channels; the forms of the smaller and the larger channel round them
# differently. The second takes the value of the first at equal densities, and the rule for equal channels (`_mirror_ties`), which
# compares σ and τ too, has nothing left to do. A piece that took σ or τ of one channel would need the rule.
@inline _scan_c_mirrored(d::Tuple, ::Val, tie::Bool) = d
@inline _scan_c_mirrored(d::NTuple{5, Real}, ::Val{1}, tie::Bool) = _SCAN_UNRULED ? (d[1], d[2], ifelse(tie, d[2], d[3]), d[4], d[5]) : d
@inline _ruled_fields(::Union{SCANExchange{<:Base.IEEEFloat}, SCANCorrelation{<:Base.IEEEFloat}}, ::Val{1}) = _SCAN_UNRULED ? Val(()) : nothing

# The derivatives over the seven inputs (ρα, ρβ, σαα, σαβ, σββ, τα, τβ), in
# `multi_indices(Val(7), Val(K))` order, from those over (n_α, n_β, σ_tot, τ_tot): with
# σ_tot = σαα + 2σαβ + σββ and τ_tot = τα + τβ, the entry of a multi-index is that of
# (α₁, α₂, α₃ + α₄ + α₅, α₆ + α₇) times 2^α₄, exact.
@generated function _scan_c_merge(::Val{K}, d::Tuple) where {K}
    return CodeGen._scan_c_merge(K)
end

# Measured in pure Float32 against the per-entry bound of the inputs' condition (`float32_bound` of
# the test module PerEntry) on 1500 restricted and 1500 polarized points of the oracle grid
# (`test/scans/point_float32_order.jl`, `scan_c`): the energy exceeds its bound at 2 points (at most
# 1.4 times), and at order 1 vtau by 27 times at n = 5.0e-10. Every order is evaluated in Float64.
_float32_max_order(::Type{<:SCANCorrelation}) = -1
