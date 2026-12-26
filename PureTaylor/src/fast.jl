# Scalar elementary functions for Float32 and Float64 whose compiled code has no calls (other than
# LLVM intrinsics), no throws and no data-dependent branches, so that a loop over many points can be
# vectorized. Domains are documented and not checked; outside them the result is unspecified. Every
# other `Real` falls back to the Base function.

const _FastFloat = Union{Float32, Float64}

# p[1] + x·(p[2] + x·(…)) by Horner's rule with `_fma`, which rounds once at every call site (unlike
# the `muladd` of `evalpoly`, which LLVM may fuse or not).
@inline _fma_horner(x, p::Tuple{Any}) = p[1]
@inline _fma_horner(x, p::Tuple) = _fma(x, _fma_horner(x, Base.tail(p)), p[1])

_int(::Type{Float64}) = Int64
_int(::Type{Float32}) = Int32
_mantissa_bits(::Type{Float64}) = 52
_mantissa_bits(::Type{Float32}) = 23
_exponent_bias(::Type{Float64}) = 1023
_exponent_bias(::Type{Float32}) = 127

# ln 2 = LN2_HI + LN2_LO. LN2_HI has enough trailing zero bits that k·LN2_HI is exact for every
# exponent k of a finite float.
const LN2_HI64 = reinterpret(Float64, 0x3fe62e42fee00000)
const LN2_LO64 = Float64(log(big(2)) - big(LN2_HI64))
const LN2_HI32 = reinterpret(Float32, 0x3f317200)
const LN2_LO32 = Float32(log(big(2)) - big(LN2_HI32))
_ln2_hi(::Type{Float64}) = LN2_HI64
_ln2_lo(::Type{Float64}) = LN2_LO64
_ln2_hi(::Type{Float32}) = LN2_HI32
_ln2_lo(::Type{Float32}) = LN2_LO32
const INV_LN2_64 = Float64(1 / log(big(2)))
const INV_LN2_32 = Float32(1 / log(big(2)))
_inv_ln2(::Type{Float64}) = INV_LN2_64
_inv_ln2(::Type{Float32}) = INV_LN2_32
const SQRT_HALF64 = Float64(sqrt(big(0.5)))
const SQRT_HALF32 = Float32(sqrt(big(0.5)))
_sqrt_half(::Type{Float64}) = SQRT_HALF64
_sqrt_half(::Type{Float32}) = SQRT_HALF32

"""
    fast_sqrt(x)

`√x`. For `Float32` and `Float64` it is the correctly rounded hardware square root, without the
domain check of Base's `sqrt`. Domain: `x ≥ 0`. Other `Real`s use Base's `sqrt`.
"""
@inline fast_sqrt(x::_FastFloat) = Base.sqrt_llvm(x)
fast_sqrt(x::Real) = sqrt(x)

# x^(-1/3). Initial guess from the bits, bits(y) = M - bits(x)/3, with the division done in floating
# point so that no wide integer multiply is needed, then two iterations: of the third-order update
# y ← y·(1 + e/3 + 2e²/9), e = 1 - x·y³, for Float32, and of the fourth-order one for Float64.
const INVCBRT_M64 = Int64(round((4 / 3) * (1023 - 0.0450465) * 2.0^52))
const INVCBRT_M32 = Int32(round((4 / 3) * (127 - 0.0450465) * 2.0^23))
@inline _invcbrt_guess(x::Float64) =
    reinterpret(Float64, INVCBRT_M64 - unsafe_trunc(Int64, Float64(reinterpret(Int64, x)) * (1 / 3)))
@inline _invcbrt_guess(x::Float32) =
    reinterpret(Float32, INVCBRT_M32 - unsafe_trunc(Int32, Float32(reinterpret(Int32, x)) * (1.0f0 / 3)))
@inline function _invcbrt_step(x::T, y::T) where {T}
    e = _fma(-x, y * y * y, one(T))
    return _fma(y * e, _fma(T(2 / 9), e, T(1 / 3)), y)
end
# The fourth-order update y ← y·(1 + e/3 + 2e²/9 + 14e³/81), whose relative error is 35e⁴/243: the guess, within 0.039, is
# within 3e-5 after one and within 1e-17 after two.
@inline function _invcbrt_step4(x::T, y::T) where {T}
    e = _fma(-x, y * y * y, one(T))
    return _fma(y * e, _fma(_fma(T(14 / 81), e, T(2 / 9)), e, T(1 / 3)), y)
end
@inline _invcbrt_steps(y::Float64, x::Float64) = _invcbrt_step4(x, _invcbrt_step4(x, y))
@inline _invcbrt_steps(y::Float32, x::Float32) = _invcbrt_step(x, _invcbrt_step(x, y))

"""
    fast_invcbrt(x)

`x^(-1/3)`. Domain for `Float32` and `Float64`: positive normal `x`. Other `Real`s use
`inv(cbrt(x))`. The largest error measured over 3·10⁷ `Float64` points of the domain is 1.635 ulps;
for a subnormal `Float64` the result has about 9 correct digits.
"""
@inline fast_invcbrt(x::_FastFloat) = _invcbrt_steps(_invcbrt_guess(x), x)
fast_invcbrt(x::Real) = inv(cbrt(x))

"""
    fast_cbrt(x)

`∛x`. Domain for `Float32` and `Float64`: positive normal `x`. Other `Real`s use Base's `cbrt`. The
largest error measured over 3·10⁷ `Float64` points of the domain is 1.350 ulps; for a subnormal
`Float64` the result has about 9 correct digits.
"""
@inline fast_cbrt(x::_FastFloat) = first(fast_cbrt_pair(x))
fast_cbrt(x::Real) = cbrt(x)

"""
    fast_cbrt_pair(x)

`(fast_cbrt(x), fast_invcbrt(x))`, from the one inverse cube root that `fast_cbrt` is formed from.
Domain for `Float32` and `Float64`: positive normal `x`. Other `Real`s use `(cbrt(x), inv(cbrt(x)))`.
"""
@inline function fast_cbrt_pair(x::T) where {T <: _FastFloat}
    # c = x·y² with y = x^(-1/3), then one Newton step c ← c + (x - c³)·y²/3.
    # The step is written as (x·y - c²·(c·y))·y/3 because c³ overflows for x near floatmax.
    y = fast_invcbrt(x)
    c = x * (y * y)
    return _fma((x * y - c * c * (c * y)) * y, T(1 / 3), c), y
end
function fast_cbrt_pair(x::Real)
    c = cbrt(x)
    return c, inv(c)
end

"""
    fast_cbrt_twostep(x)

`∛x` as `fast_cbrt`, with y = x^(-1/3) from two steps of the third-order inverse-cube-root
iteration instead of the fourth-order one in `Float64`: the guess, within about 0.039 relative, is
within about 1e-10 after two steps, and the Newton step of the cube root squares that error. The
largest error measured over the sampled `Float64` test points is 1.3637 ulps, against 1.3314 for
`fast_cbrt`, within the 4-ulp bound of the tests. In `Float32` and other `Real`s it is `fast_cbrt`.
Domain for `Float32` and `Float64`: positive normal `x`.
"""
@inline function fast_cbrt_twostep(x::Float64)
    y = _invcbrt_step(x, _invcbrt_step(x, _invcbrt_guess(x)))
    c = x * (y * y)
    return _fma((x * y - c * c * (c * y)) * y, 1 / 3, c)
end
@inline fast_cbrt_twostep(x::Real) = fast_cbrt(x)

# R(s²) = Σ_{j≥1} 2·s^(2j)/(2j+1), truncated where the next term is below the rounding of log m.
const LOG_COEFFS64 = ntuple(j -> 2 / (2j + 1), 9)
const LOG_COEFFS32 = ntuple(j -> Float32(2 / (2j + 1)), 5)
@inline _log_series(s2::Float64) = s2 * _fma_horner(s2, LOG_COEFFS64)
@inline _log_series(s2::Float32) = s2 * _fma_horner(s2, LOG_COEFFS32)

"""
    fast_log(x)

Natural logarithm. Domain for `Float32` and `Float64`: positive normal `x`. Other `Real`s use Base's
`log`.
"""
@inline function fast_log(x::T) where {T <: _FastFloat}
    # x = 2ᵏ·m with m ∈ [√½, √2); f = m - 1, s = f/(2 + f), log m = 2·atanh(s) = f - s·(f - R(s²)).
    I = _int(T)
    p = _mantissa_bits(T)
    b = reinterpret(I, x)
    k = (b - reinterpret(I, _sqrt_half(T))) >> p
    m = reinterpret(T, b - (k << p))
    f = m - one(T)
    s = f / (T(2) + f)
    R = _log_series(s * s)
    kf = T(k)
    return kf * _ln2_hi(T) + (f - (s * (f - R) - kf * _ln2_lo(T)))
end
fast_log(x::Real) = log(x)

"""
    fast_log1p(x)

`log(1 + x)`, accurate for small `x`. Domain for `Float32` and `Float64`: `x > -1` with `1 + x`
normal. Other `Real`s use Base's `log1p`.
"""
@inline function fast_log1p(x::T) where {T <: _FastFloat}
    # u = 1 + x rounded; (x - (u - 1))/u is the first-order correction for that rounding.
    u = one(T) + x
    return fast_log(u) + (x - (u - one(T))) / u
end
fast_log1p(x::Real) = log1p(x)

# expm1(r) = Σ_{j≥1} rʲ/j! for |r| ≤ ln2/2, truncated where the next term is below the rounding.
const EXPM1_COEFFS64 = ntuple(j -> 1 / factorial(j), 13)
const EXPM1_COEFFS32 = ntuple(j -> Float32(1 / factorial(j)), 8)
@inline _expm1_series(r::Float64) = r * _fma_horner(r, EXPM1_COEFFS64)
@inline _expm1_series(r::Float32) = r * _fma_horner(r, EXPM1_COEFFS32)

# x = k·ln2 + r with k = round(x/ln2), |r| ≤ ln2/2; returns (expm1(r), 2ᵏ). 2ᵏ is built from its
# exponent bits, so k + bias must be a normal exponent: |x| ≤ 700 (Float64), |x| ≤ 85 (Float32).
@inline function _exp_reduce(x::T) where {T <: _FastFloat}
    k = round(x * _inv_ln2(T))
    r = _fma(-k, _ln2_lo(T), _fma(-k, _ln2_hi(T), x))
    I = _int(T)
    twok = reinterpret(T, (unsafe_trunc(I, k) + I(_exponent_bias(T))) << _mantissa_bits(T))
    return _expm1_series(r), twok
end

"""
    fast_exp(x)

`eˣ`. Domain: `|x| ≤ 700` for `Float64`, `|x| ≤ 85` for `Float32`, unchecked. Outside it the result can be wrong
without an error, of any size and sign, so the caller bounds `x`, or takes `exp`. Other `Real`s use Base's `exp`.
"""
@inline function fast_exp(x::_FastFloat)
    p, twok = _exp_reduce(x)
    return _fma(twok, p, twok)
end
fast_exp(x::Real) = exp(x)

"""
    fast_expm1(x)

`eˣ - 1`, accurate for small `x`. Domain: `|x| ≤ 700` for `Float64`, `|x| ≤ 85` for `Float32`, unchecked. Outside it
the result can be wrong without an error, as that of [`fast_exp`](@ref). Other `Real`s use Base's `expm1`.
"""
@inline function fast_expm1(x::T) where {T <: _FastFloat}
    # eˣ - 1 = 2ᵏ·expm1(r) + (2ᵏ - 1).
    p, twok = _exp_reduce(x)
    return _fma(twok, p, twok - one(T))
end
fast_expm1(x::Real) = expm1(x)

# π/2 = PI2_HI + PI2_LO and π/4 = PI4_HI + PI4_LO, each part rounded once from BigFloat.
const PI2_HI64 = Float64(big(π) / 2)
const PI2_LO64 = Float64(big(π) / 2 - big(PI2_HI64))
const PI4_HI64 = Float64(big(π) / 4)
const PI4_LO64 = Float64(big(π) / 4 - big(PI4_HI64))
const PI2_HI32 = Float32(big(π) / 2)
const PI2_LO32 = Float32(big(π) / 2 - big(PI2_HI32))
const PI4_HI32 = Float32(big(π) / 4)
const PI4_LO32 = Float32(big(π) / 4 - big(PI4_HI32))
_pi2_hi(::Type{Float64}) = PI2_HI64
_pi2_lo(::Type{Float64}) = PI2_LO64
_pi4_hi(::Type{Float64}) = PI4_HI64
_pi4_lo(::Type{Float64}) = PI4_LO64
_pi2_hi(::Type{Float32}) = PI2_HI32
_pi2_lo(::Type{Float32}) = PI2_LO32
_pi4_hi(::Type{Float32}) = PI4_HI32
_pi4_lo(::Type{Float32}) = PI4_LO32
const TAN_PI_8_64 = Float64(tan(big(π) / 8))
const TAN_PI_8_32 = Float32(tan(big(π) / 8))
_tan_pi_8(::Type{Float64}) = TAN_PI_8_64
_tan_pi_8(::Type{Float32}) = TAN_PI_8_32

# atan(t) ≈ t + t·z·P(z), z = t², on |t| ≤ tan(π/8): the coefficients of P (z⁰ first), the minimax fit
# printed by `scripts/atan_coefficients.jl`. Maximum relative error of the polynomial on the interval,
# as the script prints it: 3.57e-17 (0.161 eps) in Float64 and 2.19e-8 (0.183 eps) in Float32. Each is
# the smallest number of coefficients for which the script measures `fast_atan` within 2 ulps.
const ATAN_COEFFS64 = (
    -0.3333333333333015, 0.19999999999088972, -0.1428571419526241, 0.1111110665362842,
    -0.09090782413344711, 0.07690068311794969, -0.06641121278361016, 0.05692539385014024,
    -0.043590962190426304, 0.02125985425085105,
)
const ATAN_COEFFS32 = (-0.3333295f0, 0.1997771f0, -0.1387768f0, 0.08053723f0)
@inline _atan_poly(z::Float64) = _fma_horner(z, ATAN_COEFFS64)
@inline _atan_poly(z::Float32) = _fma_horner(z, ATAN_COEFFS32)

"""
    fast_atan(x)

`atan(x)`, in radians. Domain for `Float32` and `Float64`: every finite `x`. Other `Real`s use
Base's `atan`.
"""
@inline function fast_atan(x::T) where {T <: _FastFloat}
    # With u = |x| for |x| ≤ 1 and u = 1/|x| above, atan|x| = atan(u) or π/2 - atan(u); for
    # u > tan(π/8), atan(u) = π/4 + atan(t) with t = (u - 1)/(u + 1), so |t| ≤ tan(π/8) in every case.
    # The rounding errors of 1/|x|, u - 1, u + 1 and the quotient are carried in `dt`, the error of
    # t, and added through atan(t + dt) ≈ atan(t) + dt·(1 - t²). `scripts/atan_coefficients.jl`
    # measures the kernel within 1.31 ulps (Float64) and 1.27 ulps (Float32) with `dt` and 2.82 and
    # 2.70 ulps without it, above the 2-ulp bound.
    ax = abs(x)
    inverted = ax > one(T)
    v = inv(ax)
    u = ifelse(inverted, v, ax)
    du = ifelse(inverted, _fma(-v, ax, one(T)) * v, zero(T))    # 1/|x| - v
    shifted = u > _tan_pi_8(T)
    # Fast2Sum with |±1| ≥ u: en and ed are the exact rounding errors of n and d.
    n = u - one(T)
    en = u - (n + one(T))
    d = u + one(T)
    ed = u - (d - one(T))
    id = inv(d)
    q = n * id
    dq = (_fma(-q, d, n) + (en + du) - q * (ed + du)) * id
    t = ifelse(shifted, q, u)
    dt = ifelse(shifted, dq, du)
    z = t * t
    p = _fma(t * z, _atan_poly(z), t)
    hi = ifelse(shifted, _pi4_hi(T), ifelse(inverted, _pi2_hi(T), zero(T)))
    lo = ifelse(shifted, _pi4_lo(T), ifelse(inverted, _pi2_lo(T), zero(T)))
    s = ifelse(inverted, -one(T), one(T))
    return copysign(hi + (_fma(s, _fma(-dt, z, dt), lo) + s * p), x)
end
fast_atan(x::Real) = atan(x)

# Taylor numbers: the value from the scalar kernel above, the higher coefficients from the same
# formulas as the Base-named methods. No domain check.

"""
    fast_sqrt(a::Taylor)

The series of `√a`, with its value from the scalar `fast_sqrt`. Domain: `value(a) ≥ 0`, unchecked; at
value 0 the derivatives are singular.
"""
# Inlined, like `*` (arith.jl).
@inline fast_sqrt(a::Taylor{N, K, M, T}) where {N, K, M, T} = _power_series(a, fast_sqrt(value(a)), inv(T(2)))

"""
    fast_cbrt(a::Taylor)

The series of `∛a`, with its value from the scalar `fast_cbrt`. Domain: positive normal `value(a)`
for `Float32` and `Float64`, unchecked.
"""
@inline fast_cbrt(a::Taylor{N, K, M, T}) where {N, K, M, T} = _power_series(a, fast_cbrt(value(a)), inv(T(3)))

"""
    fast_invcbrt(a::Taylor)

The series of `a^(-1/3)`, with its value from the scalar `fast_invcbrt`. Domain: positive normal
`value(a)` for `Float32` and `Float64`, unchecked.
"""
# Inlined, like `*` (arith.jl).
@inline fast_invcbrt(a::Taylor{N, K, M, T}) where {N, K, M, T} = _power_series(a, fast_invcbrt(value(a)), -inv(T(3)))

"""
    fast_log(a::Taylor)

The series of `log(a)`, with its value from the scalar `fast_log`. Domain: positive normal `value(a)`
for `Float32` and `Float64`, unchecked.
"""
@inline fast_log(a::Taylor) = _log_series(a, fast_log(value(a)), value(a))

"""
    fast_log1p(a::Taylor)

The series of `log(1 + a)`, with its value from the scalar `fast_log1p`. Domain: `value(a) > -1`
with `1 + value(a)` normal for `Float32` and `Float64`, unchecked.
"""
@inline fast_log1p(a::Taylor{N, K, M, T}) where {N, K, M, T} = _log_series(a, fast_log1p(value(a)), one(T) + value(a))

"""
    fast_exp(a::Taylor)

The series of `eᵃ`, with its value from the scalar `fast_exp`. Domain: `|value(a)| ≤ 700` for
`Float64`, `|value(a)| ≤ 85` for `Float32`, unchecked: outside it every coefficient can be wrong without an error.
"""
# Inlined, like `*` (arith.jl). On the point loop of PureXC, `pbe_c` with these two hints, against
# without them, takes (ns per point) 23% longer at order 0 in Float64 and 4% to 8% less at orders 0
# to 2 in Float32 and at orders 1 and 2 in Float64 (7% at Float64 order 2). The net over orders 0 to
# 2 is a gain, so the hints stay.
@inline fast_exp(a::Taylor) = (e = fast_exp(value(a)); _exp_taylor(a, e, e))

"""
    fast_expm1(a::Taylor)

The series of `eᵃ - 1`, with its value from the scalar `fast_expm1` and the higher coefficients from
the scalar `fast_exp`. Domain: `|value(a)| ≤ 700` for `Float64`, `|value(a)| ≤ 85` for `Float32`,
unchecked: outside it every coefficient can be wrong without an error.
"""
# Inlined together with `fast_exp`, for the measured trade-off stated there.
@inline fast_expm1(a::Taylor) = _exp_taylor(a, fast_expm1(value(a)), fast_exp(value(a)))

"""
    fast_atan(a::Taylor)

The series of `atan(a)`, with its value from the scalar `fast_atan`. Domain: finite `value(a)`,
unchecked.
"""
@inline fast_atan(a::Taylor) = _atan_series(a, fast_atan(value(a)))
