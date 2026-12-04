# The error function after W. J. Cody, "Rational Chebyshev approximations for the error function",
# Math. Comp. 23, 631 (1969). The coefficients are those of the public-domain netlib SPECFUN
# routine CALERF (W. J. Cody, Argonne National Laboratory).

"""
    QuantumEngine.Integrals.Special

The error function `erf` and the complementary error function `erfc` for Float64 and Float32,
within 1 ulp. The names are `public` but not exported, since they would clash with
SpecialFunctions in user code.
"""
module Special

using StrictMode: @strict_policy

public erf, erfc

# Cody's rational approximations, in Horner order (highest degree first). The coefficients of the
# first two intervals are double-double pairs: the leading part is CALERF's decimal coefficient
# rounded to Float64, the trailing part the remainder. With the leading parts alone, erf measures up
# to 1.4 ulp.

# erf(x) = x P(x²)/Q(x²) for |x| < 0.5; Q is monic. CALERF's (A5, A1, A2, A3, A4) and (B1, …, B4).
const ERF_P = (
    (1.85777706184603153e-1, 0x1.9946452d31c95p-68),
    (3.1611237438705656e0, 0x1.e673025aca379p-54),
    (1.13864154151050156e2, -0x1.43f5d904ed3fcp-49),
    (3.77485237685302021e2, -0x1.0387940caf40ep-48),
    (3.20937758913846947e3, 0x1.abb55561c5b97p-44),
)
const ERF_Q = (
    (2.36012909523441209e1, -0x1.9c926e3512582p-50),
    (2.44024637934444173e2, 0x1.0ecd5877ac21bp-50),
    (1.28261652607737228e3, -0x1.ac699feef115ap-45),
    (2.84423683343917062e3, -0x1.c95e4e3a23f2ep-43),
)

# erfc(x) = exp(−x²) P(x)/Q(x) for 0.5 ≤ x < 4; Q is monic. CALERF's (C9, C1, …, C8) and (D1, …, D8).
const ERFC_P = (
    (2.15311535474403846e-8, 0x1.710a6b27167b3p-80),
    (5.64188496988670089e-1, -0x1.75e8f3f971f3p-55),
    (8.88314979438837594e0, -0x1.fa877264e48b9p-51),
    (6.61191906371416295e1, 0x1.a777880e1ca5p-50),
    (2.98635138197400131e2, 0x1.e80c05abd0d25p-48),
    (8.8195222124176909e2, 0x1.51691fb0fbf02p-45),
    (1.71204761263407058e3, -0x1.a8213e18041e6p-44),
    (2.05107837782607147e3, -0x1.d2295f4823071p-44),
    (1.23033935479799725e3, 0x1.aa15a3b29abd4p-45),
)
const ERFC_Q = (
    (1.57449261107098347e1, -0x1.cc3a7bec072e1p-51),
    (1.17693950891312499e2, 0x1.421ed9030071fp-49),
    (5.37181101862009858e2, -0x1.b21a0508cd61dp-46),
    (1.62138957456669019e3, -0x1.6ddf6e89a65aep-44),
    (3.29079923573345963e3, -0x1.d28a4f8b8b703p-45),
    (4.36261909014324716e3, -0x1.e79de29cee29bp-43),
    (3.43936767414372164e3, 0x1.c061ab71e2417p-46),
    (1.23033935480374942e3, -0x1.ec4a06a21aa1fp-44),
)

# erfc(x) = exp(−x²)/x · (1/√π − t P(t)/Q(t)), t = 1/x², for x ≥ 4. The rational term is at
# most 2.9% of 1/√π (at x = 4), so Float64 coefficients suffice. Lowest degree first, as
# `evalpoly` takes them: CALERF's (P5, P4, P3, P2, P1, P6) and (Q5, Q4, Q3, Q2, Q1, 1).
const ERFC_PL = (6.58749161529837803e-4, 1.60837851487422766e-2, 1.25781726111229246e-1, 3.60344899949804439e-1, 3.05326634961232344e-1, 1.63153871373020978e-2)
const ERFC_QL = (2.33520497626869185e-3, 6.05183413124413191e-2, 5.27905102951428412e-1, 1.87295284992346047e0, 2.56852019228982242e0, 1.0)

# 1/√π as a double-double.
const RSQRTPI = (0.5641895835477563, 0x1.1ae3a914fed8p-57)

# ln 2 split so that k · LN2_HI is exact for |k| < 2^21; LN2_HI + LN2_LO is ln 2 to about 2^-86.
const LN2_HI = 0x1.62e42fee00000p-1
const LN2_LO = 0x1.a39ef35793c76p-33
const INV_LN2 = 1.4426950408889634

# 1/3!, …, 1/15!: the Taylor tail of exp(r) for |r| ≤ ln(2)/2, whose first omitted term is below
# 3e-21.
const EXP_TAIL = Tuple(1 ./ factorial.(3:15))

# Error-free transformations: a + b and a · b as an unevaluated sum of two Float64.
@inline function _two_sum(a::Float64, b::Float64)
    s = a + b
    t = s - a
    return s, (a - (s - t)) + (b - t)
end

# Exact when |a| ≥ |b| or a == 0.
@inline function _fast_two_sum(a::Float64, b::Float64)
    s = a + b
    return s, b - (s - a)
end

@inline function _two_prod(a::Float64, b::Float64)
    p = a * b
    return p, fma(a, b, -p)
end

# Horner's rule in double-double: `(h, l)` times `(yh, yl)` plus each coefficient pair in turn.
@inline function _dd_horner(c::Tuple, yh::Float64, yl::Float64, h::Float64, l::Float64)
    for ci in c
        p, pe = _two_prod(h, yh)
        s, se = _two_sum(p, ci[1])
        h, l = _fast_two_sum(s, fma(h, yl, fma(l, yh, pe + se + ci[2])))
    end
    return h, l
end

@inline function _dd_div(ah::Float64, al::Float64, bh::Float64, bl::Float64)
    q = ah / bh
    r = fma(-q, bh, ah) + (al - q * bl)
    return _fast_two_sum(q, r / bh)
end

# P(y)/Q(y) with monic Q, `p` and `q` in Horner order, at the double-double y = yh + yl.
@inline function _dd_rational(p::Tuple, q::Tuple, yh::Float64, yl::Float64)
    ph, pl = _dd_horner(Base.tail(p), yh, yl, p[1][1], p[1][2])
    qh, ql = _dd_horner(q, yh, yl, 1.0, 0.0)
    return _dd_div(ph, pl, qh, ql)
end

# exp(zh + zl) = 2^k (h + l) for −746 < zh ≤ 0: reduction by k ln 2 to |r| ≤ ln(2)/2, then
# 1 + r + r²/2 in double-double and the rest of the Taylor series in Float64. Measured
# relative error at most 5e-18 against BigFloat, for z = −y² with 0 ≤ y ≤ 27.29.
@inline function _exp_dd(zh::Float64, zl::Float64)
    k = round(zh * INV_LN2)
    r, c = _two_sum(fma(-k, LN2_HI, zh), fma(-k, LN2_LO, zl))
    a, ae = _two_sum(1.0, r)
    b, be = _two_prod(r, r)
    s, se = _two_sum(a, b / 2)
    lo = ae + se + be / 2 + fma(c, r, c) + r * r * r * evalpoly(r, EXP_TAIL)
    h, l = _fast_two_sum(s, lo)
    # |k| < 1100 is an integer, so the conversion is exact.
    return h, l, unsafe_trunc(Int, k)
end

# erf(y) as a double-double for 0 ≤ y < 0.5.
@inline function _erf_small(y::Float64)
    yh, yl = _two_prod(y, y)
    rh, rl = _dd_rational(ERF_P, ERF_Q, yh, yl)
    h, e = _two_prod(y, rh)
    return _fast_two_sum(h, fma(y, rl, e))
end

# erfc(y) = 2^k (h + l) for 0.5 ≤ y < 27.3. The exponent of exp(−y²) is the exact double-double
# −y², so no rounding of y² enters the exponential.
@inline function _erfc_large(y::Float64)
    zh, zl = _two_prod(y, y)
    eh, el, k = _exp_dd(-zh, -zl)
    if y < 4
        rh, rl = _dd_rational(ERFC_P, ERFC_Q, y, 0.0)
    else
        t = 1 / (y * y)
        sh, sl = _two_sum(RSQRTPI[1], -(t * evalpoly(t, ERFC_PL) / evalpoly(t, ERFC_QL)))
        sl += RSQRTPI[2]
        q = sh / y
        rh, rl = _fast_two_sum(q, (fma(-q, y, sh) + sl) / y)
    end
    h, e = _two_prod(eh, rh)
    h, l = _fast_two_sum(h, e + fma(eh, rl, el * rh))
    return h, l, k
end

"""
    erf(x::T) -> T, T ∈ (Float64, Float32)

The error function `erf(x) = 2/√π ∫₀ˣ e^{−u²} du`, within 1 ulp. Cody's rational approximations
are evaluated in double-double arithmetic: `x P(x²)/Q(x²)` for `|x| < 0.5`, and `1 − erfc(|x|)`
above, with the sign of `x`. `erf(x)` is `±1` for `|x| ≥ 6`, where `erfc(6) ≈ 2e-17` is below half
an ulp of 1. A Float32 `x` is evaluated in Float64 and rounded once. `erf(-x) == -erf(x)` exactly.
"""
function erf(x::Float64)
    y = abs(x)
    if y < 0.5
        h, l = _erf_small(y)
        return copysign(h + l, x)
    elseif y < 6
        h, l, k = _erfc_large(y)
        s, se = _two_sum(1.0, -ldexp(h, k))
        return copysign(s + (se - ldexp(l, k)), x)
    else
        return isnan(x) ? x : copysign(1.0, x)
    end
end

erf(x::Float32) = Float32(erf(Float64(x)))

"""
    erfc(x::T) -> T, T ∈ (Float64, Float32)

The complementary error function `erfc(x) = 1 − erf(x)`, within 1 ulp, including where it is far
below 1. Cody's rational approximations are evaluated in double-double arithmetic:
`1 − x P(x²)/Q(x²)` for `|x| < 0.5`, `exp(−x²) P(x)/Q(x)` for `0.5 ≤ x < 4` and
`exp(−x²)/x · (1/√π − x⁻² P(x⁻²)/Q(x⁻²))` for `x ≥ 4`, with `exp(−x²)` taken from the exact
double-double `x²`, and `2 − erfc(−x)` for `x ≤ −0.5`. The value is 0 for `x ≥ 27.3` (where
`erfc(x)` is below half the smallest subnormal) and 2 for `x ≤ −27.3`. A Float32 `x` is evaluated
in Float64 and rounded once.
"""
function erfc(x::Float64)
    y = abs(x)
    if y < 0.5
        h, l = _erf_small(y)
        h, l = x < 0 ? (-h, -l) : (h, l)
        s, se = _two_sum(1.0, -h)
        return s + (se - l)
    elseif y < 27.3
        h, l, k = _erfc_large(y)
        x > 0 && return ldexp(h + l, k)
        s, se = _two_sum(2.0, -ldexp(h, k))
        return s + (se - ldexp(l, k))
    else
        return isnan(x) ? x : (x > 0 ? 0.0 : 2.0)
    end
end

erfc(x::Float32) = Float32(erfc(Float64(x)))

# Last statement: the policy checks the methods defined above it. No function here ends in `!`,
# the names on which the package holds :noalloc.
@strict_policy (:typestable, :noboxing)

end
