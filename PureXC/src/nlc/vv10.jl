# The VV10 nonlocal correlation of Vydrov and Van Voorhis, J. Chem. Phys. 133, 244103 (2010): the
# parameters of the term and its pointwise ingredients. Labels (V1)–(V10) are those of
# `docs/superpowers/specs/2026-12-05-purexc-vv10.md`. The per-point parameters are p = (κ, ω₀); the
# kernel Φ = −3/(2 g g′ (g + g′)) with g = ω₀ R² + κ is the pair function.

"""
    VV10Correlation{T}(b, C, density)

The VV10 nonlocal correlation of Vydrov and Van Voorhis in the number type `T`: the parameters `b`
and `C`, the density threshold `density`, and the derived constants `beta` = (1/32)(3/b²)^(3/4), the
uniform-gas constant β of the energy β N + E_nl, and `kb` = K_κ b with K_κ = (3π/2)(9π)^(-1/6), where
κ = K_κ b n^(1/6). Both constants are evaluated in 256-bit arithmetic and rounded once to `T`. Not an
[`AbstractFunctional`](@ref): it has no point evaluation, only the grid calls of
[`nlc_evaluate!`](@ref). Throws an `ArgumentError` for a `Taylor` number type, for `b` not finite
and positive, for `C` not finite and nonnegative, and for a density threshold not finite and
nonnegative; in `Float32` a threshold below `floatmin(Float32)` is raised to it. Built by
[`vv10`](@ref).
"""
struct VV10Correlation{T} <: NonlocalCorrelation{T}
    b::T
    C::T
    density::T
    beta::T
    kb::T
    function VV10Correlation{T}(b, C, density) where {T}
        T <: Taylor && _throw_input(lazy"xc: VV10 needs a number type that is not a Taylor, got $T")
        bt, Ct, dt = convert(T, b), convert(T, C), convert(T, density)
        (isfinite(bt) && bt > 0) || _throw_input(lazy"xc: VV10 needs b > 0 and finite, got b = $b")
        (isfinite(Ct) && Ct >= 0) || _throw_input(lazy"xc: VV10 needs C >= 0 and finite, got C = $C")
        (isfinite(dt) && dt >= 0) || _throw_input(lazy"xc: VV10 needs a finite density threshold >= 0, got $density")
        kb, beta = _vv10_constants(T, bt)
        return new{T}(bt, Ct, _vv10_floor(T, dt), beta, kb)
    end
end

VV10Correlation{T}(b, C) where {T} = VV10Correlation{T}(b, C, parse(T, "1e-15"))

_with_number_type(t::VV10Correlation, ::Type{S}) where {S} = VV10Correlation{S}(t.b, t.C, t.density)
VV10Correlation(b, C, density) = VV10Correlation{float(promote_type(typeof(b), typeof(C), typeof(density)))}(b, C, density)

# A threshold below floatmin of a hardware type is raised to it: n^(1/6) and 1/n² must not underflow.
_vv10_floor(::Type{T}, x) where {T <: Union{Float16, Float32, Float64}} = max(x, floatmin(T))
_vv10_floor(::Type{T}, x) where {T} = x

# κ = kb n^(1/6) and β = (1/32)(3/b²)^(3/4) in 256-bit arithmetic, rounded once to T. The constant
# K_κ = (3π/2)(9π)^(-1/6) = 2.6998671913905574 in Float64.
function _vv10_constants(::Type{T}, b) where {T}
    prec = T === BigFloat ? max(256, precision(b)) : 256
    p = BigFloat(pi; precision = prec)
    bb = BigFloat(b; precision = prec)
    kk = 3 * p / 2 * (9 * p)^(-BigFloat(1; precision = prec) / 6)
    beta = (3 / bb^2)^(BigFloat(3; precision = prec) / 4) / 32
    return convert(T, kk * bb), convert(T, beta)
end

# Float32 and Float64: the same two numbers from double-double arithmetic (about 2⁻¹⁰⁰ relative), which
# rounds to the 256-bit result unless the exact value lies within that distance of a rounding midpoint,
# and needs no heap-allocated number. K_κ and 3^(3/4)/32 as double-doubles (hi, lo).
const _VV10_KK = let p = BigFloat(pi; precision = 256), k = 3 * p / 2 * (9 * p)^(-BigFloat(1; precision = 256) / 6)
    (Float64(k), Float64(k - Float64(k)))
end
const _VV10_C3 = let c = BigFloat(3; precision = 256)^(BigFloat(3; precision = 256) / 4) / 32
    (Float64(c), Float64(c - Float64(c)))
end

function _vv10_constants(::Type{T}, b) where {T <: Union{Float32, Float64}}
    # b = m 4^k with m in [1, 4); kb = K_κ m 4^k and β = (3^(3/4)/32) m^(-3/2) 2^(-3k), so that no
    # intermediate overflows or underflows.
    bf = Float64(b)
    k = exponent(bf) >> 1
    m = ldexp(bf, -2k)
    kh = _VV10_KK[1] * m
    kl = fma(_VV10_KK[1], m, -kh) + _VV10_KK[2] * m
    s = sqrt(m)
    sl = fma(-s, s, m) / (2 * s)
    yh = m * s
    yl = fma(m, s, -yh) + m * sl
    q = _VV10_C3[1] / yh
    ql = (fma(-q, yh, _VV10_C3[1]) + _VV10_C3[2] - q * yl) / yh
    return _vv10_round(T, kh, kl, 2k), _vv10_round(T, q, ql, -3k)
end

# The double-double (h + l) 2^e rounded to T: the nearest of T((h + l) 2^e) and its two neighbors, compared
# at the scale of h, where h − c 2^(−e) is exact for each candidate c. A single rounding of (h + l) 2^e can
# differ from it when the result is a Float32 or a subnormal.
function _vv10_round(::Type{T}, h, l, e) where {T}
    r = T(ldexp(h + l, e))
    isfinite(r) || return r
    best = r
    for c in (prevfloat(r), nextfloat(r))
        abs((h - ldexp(Float64(c), -e)) + l) < abs((h - ldexp(Float64(best), -e)) + l) && (best = c)
    end
    return best
end

"""
    vv10(T = Float64; b = 5.9, C = 0.0093, density_threshold = 1e-15)

The VV10 nonlocal correlation term with parameters `b` and `C` in the number type `T`
(a [`VV10Correlation`](@ref)). The defaults are those of Libxc's `gga_xc_vv10` (b = 5.9, C = 0.0093);
ωB97M-V uses b = 6 and C = 0.01 with the density threshold 1e-13.
"""
vv10(; b = 5.9, C = 0.0093, density_threshold = 1.0e-15) = VV10Correlation{Float64}(b, C, density_threshold)
vv10(::Type{T}; b = _vv10_default(T, Val(:b)), C = _vv10_default(T, Val(:C)), density_threshold = _vv10_default(T, Val(:density))) where {T} =
    VV10Correlation{T}(b, C, density_threshold)

# The default parameters as the decimals of the documentation, in each number type.
_vv10_default(::Type{T}, ::Val{:b}) where {T} = parse(T, "5.9")
_vv10_default(::Type{T}, ::Val{:C}) where {T} = parse(T, "0.0093")
_vv10_default(::Type{T}, ::Val{:density}) where {T} = parse(T, "1e-15")

"""
    nlc_parameters(f)

The VV10 pair `(b, C)` of the term or functional `f`; `(0, 0)` where there is none (Libxc's
convention `nlc_b = nlc_C = 0`).
"""
nlc_parameters(f::VV10Correlation) = (f.b, f.C)
nlc_parameters(::AbstractFunctional{T}) where {T} = (zero(T), zero(T))

_nlc_nparams(::VV10Correlation) = 2
_nlc_beta(f::VV10Correlation) = f.beta

# 4π/3, rounded once.
const _FP3 = (Float32 = Float32(4 * big(pi) / 3), Float64 = Float64(4 * big(pi) / 3))
_vv10_fp3(::Type{Float64}) = _FP3.Float64
_vv10_fp3(::Type{Float32}) = _FP3.Float32
_vv10_fp3(::Type{T}) where {T} = convert(T, 4 * big(pi) / 3)

# κ(n) of (V4): one sixth power as a square root of a cube root, each correctly rounded.
@inline _vv10_kappa(f::VV10Correlation, n) = f.kb * sqrt(cbrt(n))

# ω₀(n, γ) of (V3): the gap term C (γ/n²)² forms γ/n² by two divisions by n, so that neither n⁴
# underflows nor γ² overflows where γ/n² is representable. Where y = √C γ/n² exceeds the fourth root of
# floatmax(T), the products y² and 2 y ∂y/∂n (∂y/∂n = −2y/n) of the series leave the range of T although
# ω₀ and its partials do not, so ω₀ = y √(1 + 4π n/(3 y²)) is used there, with the ratio formed by
# two divisions by y; the fourth root is never reached in Float64 for a physical γ/n².
@inline function _vv10_omega0(f::VV10Correlation{T}, n, g) where {T}
    x = g / n / n
    y = sqrt(f.C) * x
    if value(y) > _vv10_ycut(T)
        return y * sqrt(1 + _vv10_fp3(T) * n / y / y)
    end
    return sqrt(f.C * x * x + _vv10_fp3(T) * n)
end

@inline _vv10_ycut(::Type{T}) where {T} = sqrt(sqrt(floatmax(T)))

# The parameters (κ, ω₀) and, at order 1, their first partials with respect to n and γ, by a
# first-order series in (n, γ).
@inline _nlc_point(f::VV10Correlation, ::Val{0}, n, g) = (; p = (_vv10_kappa(f, n), _vv10_omega0(f, n, g)))

@inline function _nlc_point(f::VV10Correlation{T}, ::Val{1}, n, g) where {T}
    nv = variable(Val(2), Val(1), Val(1), n)
    gv = variable(Val(2), Val(1), Val(2), g)
    k = _vv10_kappa(f, nv)
    w = _vv10_omega0(f, nv, gv)
    one_t = one(T)
    dk = derivatives(k, (one_t, one_t))
    dw = derivatives(w, (one_t, one_t))
    return (; p = (value(k), value(w)), dn = (dk[2], dw[2]), dg = (dk[3], dw[3]))
end

# The kernel Φ = −3/(2 g g′ (g + g′)) with g = ω₀ R² + κ, g′ = ω₀′ R² + κ′: the pair function returns
# 1/(g g′ (g + g′)), one division, and `_nlc_scale` is the factor −3/2 applied once per row.
@inline _nlc_scale(::VV10Correlation{T}) where {T} = -convert(T, 3) / 2

@inline function _nlc_pair(::VV10Correlation{T}, ::Val{0}, R2, pi, pj) where {T}
    g = _vv10_g(T, pi, R2)
    gp = _vv10_g(T, pj, R2)
    return (; phi = inv(g * gp * (g + gp)))
end

# g = ω₀ R² + κ of a point pair member. In Float32 g is capped at 4e12 so that g g′ (g + g′) and its
# partials stay below floatmax; where the cap acts Φ < 1e-24 for g′ ≥ 0.1, below the Float32 rounding
# of any sum it enters. Other types are never capped: the product overflows only beyond g ≈ 1e102 in
# Float64.
@inline _vv10_g(::Type{T}, p, R2) where {T} = muladd(p[2], R2, p[1])
@inline _vv10_g(::Type{Float32}, p, R2) = min(muladd(p[2], R2, p[1]), 4.0f12)

# 1/D and the partials −∂D/D² of a first-order series D, with one division. In Float32 the factor 1/D² underflows to zero where g is
# capped, as it must: the parameters of such a point have partials up to 1e34 or more, so a partial of the size 1/D there would add a finite error to the potential.
@inline function _vv10_recip(D::Taylor{N, 1, M, T}) where {N, M, T}
    d = derivatives(D, ntuple(_ -> one(T), Val(N)))
    p = inv(d[1])
    s = -(p * p)
    return (p, map(x -> s * x, Base.tail(d))...)
end

# The partials of 1/(g g′ (g + g′)) with respect to the outer point's κ and ω₀ (U and W of (V10)),
# by a first-order series in g through the kernel; ∂g/∂κ = 1 and ∂g/∂ω₀ = R².
@inline function _nlc_pair(::VV10Correlation{T}, ::Val{1}, R2, pi, pj) where {T}
    g = variable(Val(2), Val(1), Val(1), _vv10_g(T, pi, R2))
    gp = _vv10_g(T, pj, R2)
    d = _vv10_recip(g * gp * (g + gp))
    return (; phi = d[1], dphi = (d[2], R2 * d[2]))
end

@inline _nlc_half_sum(::VV10Correlation, ::Val) = true

# ∂Φ/∂κ and ∂Φ/∂ω₀ of both points of a pair: a first-order series in g and g′ through the kernel
# 1/(g g′ (g + g′)); g = ω₀R² + κ is linear in the parameters of its point, so ∂/∂κ is the partial in
# g and ∂/∂ω₀ is R² times it.
@inline function _nlc_pair_both(::VV10Correlation{T}, ::Val{1}, R2, pi, pj) where {T}
    g = variable(Val(2), Val(1), Val(1), _vv10_g(T, pi, R2))
    gp = variable(Val(2), Val(1), Val(2), _vv10_g(T, pj, R2))
    d = _vv10_recip(g * gp * (g + gp))
    return (; phi = d[1], dphi_i = (d[2], R2 * d[2]), dphi_j = (d[3], R2 * d[3]))
end

# The VV10 term of ωB97M-V: b and C of the functional, with the density threshold 1e-13.
nlc_parameters(f::WB97MV) = (f.nlc_b, f.nlc_C)
nonlocal_term(f::WB97MV{T}) where {T} = vv10(T; b = f.nlc_b, C = f.nlc_C, density_threshold = convert(T, 1.0e-13))
