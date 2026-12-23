# Trigonometric, hyperbolic and special functions of Taylor numbers, and the scalar kernels of the
# special functions Base does not have. Each series follows from the defining equation of the function:
# a recurrence for the normalized derivatives c_k = f⁽ᵏ⁾(x)/k!, or the scalar algorithm evaluated on the
# univariate series x + h (`_through`). Equation numbers are those of the NIST Digital Library of
# Mathematical Functions, https://dlmf.nist.gov (DLMF).

import Base: sin, cos, tan, asin, acos, sinh, cosh, tanh, asinh, acosh, atanh

# g(a) of a function g that acts on numbers and on series: g at the univariate series x + h, composed
# into the variables of `a` once.
@inline function _through(g::G, a::Taylor{N, K, M, T}) where {G, N, K, M, T}
    return compose(a, g(variable(Val(1), Val(K), Val(1), value(a))).c, one(T))
end

# --- circular and hyperbolic functions ------------------------------------------------------------

# The pairs (s_k, c_k) with s' = c and c' = σ·s from (s_0, c_0): s_k = c_{k-1}/k, c_k = σ·s_{k-1}/k.
@inline _circular_pairs(s::T, c::T, σ::T, ::Val{K}) where {T, K} =
    _recurrence((b, k) -> (b[2] / T(k), σ * b[1] / T(k)), (s, c), Val(K))

@inline function _circular_series(a::Taylor{N, K, M, T}, s, c, σ, ::Val{i}) where {N, K, M, T, i}
    p = _circular_pairs(s, c, σ, Val(K))
    return compose(a, ntuple(j -> p[j][i], Val(K + 1)), one(T))
end

"""
    sin(a::Taylor), cos(a::Taylor), tan(a::Taylor)
    sinh(a::Taylor), cosh(a::Taylor), tanh(a::Taylor)

The series of the function of `a`, with its value from Base's function.
"""
sin(a::Taylor{N, K, M, T}) where {N, K, M, T} = _circular_series(a, sin(value(a)), cos(value(a)), -one(T), Val(1))
cos(a::Taylor{N, K, M, T}) where {N, K, M, T} = _circular_series(a, sin(value(a)), cos(value(a)), -one(T), Val(2))
sinh(a::Taylor{N, K, M, T}) where {N, K, M, T} = _circular_series(a, sinh(value(a)), cosh(value(a)), one(T), Val(1))
cosh(a::Taylor{N, K, M, T}) where {N, K, M, T} = _circular_series(a, sinh(value(a)), cosh(value(a)), one(T), Val(2))

# One step for the solution of y' = 1 + σy²: `d` holds y_0, …, y_{k-1} and zeros after them, and y_k is put in
# its place, k·y_k = σ·Σ_{i<k} y_i·y_{k-1-i} for k ≥ 2 and y_1 as given. The tuple has its full length from the
# start: one that grows from call to call is not inferred.
@inline function _riccati_step(d::NTuple{L, T}, k::Int, y1::T, σ::T) where {L, T}
    s = zero(T)
    for i in 1:k
        s += d[i] * d[k + 1 - i]
    end
    y = isone(k) ? y1 : σ * s / T(k)
    return ntuple(i -> i == k + 1 ? y : d[i], Val(L))
end

@inline function _riccati_series(a::Taylor{N, K, M, T}, y0::T, y1::T, σ::T) where {N, K, M, T}
    d = _recurrence((b, k) -> _riccati_step(b, k, y1, σ), ntuple(i -> isone(i) ? y0 : zero(T), Val(K + 1)), Val(K))
    return compose(a, d[K + 1], one(T))
end

function tan(a::Taylor{N, K, M, T}) where {N, K, M, T}
    y = tan(value(a))
    return _riccati_series(a, y, one(T) + y * y, one(T))
end

# The first derivative is 1/cosh², not 1 − tanh², which loses its digits where |tanh| is near 1.
function tanh(a::Taylor{N, K, M, T}) where {N, K, M, T}
    r = inv(cosh(value(a)))
    return _riccati_series(a, tanh(value(a)), r * r, -one(T))
end

# --- inverse functions ----------------------------------------------------------------------------

# The coefficients p_0, …, p_K of (a + b·h + c·h²)^r for p_0 = a^r given, as the second entries of
# pairs (p_{k-1}, p_k): k·a·p_k = (r − k + 1)·b·p_{k-1} + (2r − k + 2)·c·p_{k-2}.
@inline function _quadratic_power(p0::T, a::T, b::T, c::T, r::T, ::Val{K}) where {T, K}
    ia = inv(a)
    return _recurrence(
        (w, k) -> (w[2], ((r - T(k - 1)) * b * w[2] + (2 * r - T(k - 2)) * c * w[1]) * ia / T(k)), (zero(T), p0), Val(K)
    )
end

# The series of value v whose derivative has the coefficients of `_quadratic_power`, times s = ±1.
@inline _antiderivative(a::Taylor{N, K, M, T}, v::T, s::T, q) where {N, K, M, T} =
    compose(a, ntuple(i -> isone(i) ? v : s * q[i - 1][2] / T(i - 1), Val(K + 1)), one(T))

@inline function _asinh_series(a::Taylor{N, K, M, T}, v::T) where {N, K, M, T}
    x = value(a)
    q0 = one(T) + x * x
    return _antiderivative(a, v, one(T), _quadratic_power(inv(sqrt(q0)), q0, 2 * x, one(T), -inv(T(2)), Val(K)))
end

@inline function _asin_series(a::Taylor{N, K, M, T}, v::T, s::T) where {N, K, M, T}
    x = value(a)
    q0 = (one(T) - x) * (one(T) + x)
    return _antiderivative(a, v, s, _quadratic_power(inv(sqrt(q0)), q0, -2 * x, -one(T), -inv(T(2)), Val(K)))
end

"""
    asinh(a::Taylor), acosh(a::Taylor), atanh(a::Taylor), asin(a::Taylor), acos(a::Taylor)

The series of the function of `a`, with its value from Base's function. At an end of the domain (1 for
`acosh`, ±1 for `atanh`, `asin` and `acos`) the derivatives are singular and the coefficients not finite.
"""
asinh(a::Taylor) = _asinh_series(a, asinh(value(a)))
asin(a::Taylor{N, K, M, T}) where {N, K, M, T} = _asin_series(a, asin(value(a)), one(T))
acos(a::Taylor{N, K, M, T}) where {N, K, M, T} = _asin_series(a, acos(value(a)), -one(T))
function acosh(a::Taylor{N, K, M, T}) where {N, K, M, T}
    x = value(a)
    v = acosh(x)
    q0 = (x - one(T)) * (x + one(T))
    return _antiderivative(a, v, one(T), _quadratic_power(inv(sqrt(q0)), q0, 2 * x, one(T), -inv(T(2)), Val(K)))
end
function atanh(a::Taylor{N, K, M, T}) where {N, K, M, T}
    x = value(a)
    v = atanh(x)
    q0 = (one(T) - x) * (one(T) + x)
    return _antiderivative(a, v, one(T), _quadratic_power(inv(q0), q0, -2 * x, -one(T), -one(T), Val(K)))
end

"""
    fast_asinh(x)

`asinh(x)` as ±log1p(|x| + x²/(1 + √(1 + x²))), without calls or data-dependent branches for `Float32`
and `Float64`. Domain there: x² finite, unchecked. Other `Real`s use Base's `asinh`. For a `Taylor` the
value is that of the scalar function.
"""
@inline function fast_asinh(x::_FastFloat)
    y = abs(x)
    q = y * y
    return copysign(fast_log1p(y + q / (1 + fast_sqrt(1 + q))), x)
end
fast_asinh(x::Real) = asinh(x)
@inline fast_asinh(a::Taylor) = _asinh_series(a, fast_asinh(value(a)))

# --- error functions ------------------------------------------------------------------------------

# erf(x) for |x| ≤ `_ERF_SWITCH` by DLMF 7.6.2, erf x = (2/√π)·exp(−x²)·Σ 2ⁿx^(2n+1)/(1·3⋯(2n+1)), whose
# terms are all of one sign. At |x| = 2 the term n is 8ⁿ/(1·3⋯(2n+1)), below eps/64 from n = p/2 + 20 on for
# a precision of p ≥ 24 bits.
const _ERF_SWITCH = 2
@inline _erf_terms(::Type{T}) where {T} = precision(T) ÷ 2 + 20
@inline function _erf_small(x::T) where {T}
    y = 2 * x * x
    s = one(T)
    for n in _erf_terms(T):-1:1
        s = one(T) + y / T(2 * n + 1) * s
    end
    return 2 * x * s * exp(-x * x) / sqrt(convert(T, π))
end

# c_k = erfcx⁽ᵏ⁾(x)/k!, k = 0, …, K, for x > `_ERFCX_SWITCH`. From y' = 2xy − 2/√π,
#     (k + 1)·c_{k+1} = 2x·c_k + 2c_{k-1} (k ≥ 1),   c_1 = 2x·c_0 − 2/√π.
# The c_k alternate in sign, so solved for c_{k-1} the recurrence has no cancellation; run downward from
# c_{m+1} = 0 it gives the c_k up to a common factor, which the equation for c_1 fixes. It is written for
# e_k = xᵏ·c_k, which neither overflow nor underflow at large x. The number m of steps is that at which
# exp(−2x√(2m)) is below 2^(−p), with a margin of 1.5. Above the switch 1 − erf(x) and the upward recurrence cancel.
const _ERFCX_SWITCH = 1
@inline _erfcx_steps(x::T) where {T} = isnan(x) ? 0 : 40 + ceil(Int, precision(T)^2 / (10 * Float64(x)^2))
@inline function _erfcx_coefficients(x::T, ::Val{K}) where {T, K}
    ix = inv(x)
    y = ix * ix / 2
    hi, e = zero(T), one(T)
    for k in (K + _erfcx_steps(x)):-1:(K + 1)
        hi, e = e, T(k + 1) * y * hi - e
        # Rescaled so that nothing overflows: only ratios matter.
        r = inv(abs(e) + abs(hi))
        hi, e = hi * r, e * r
    end
    # The pairs (e_k, e_{k+1}) for k = K, …, 0.
    d = _recurrence((b, j) -> (T(K + 2 - j) * y * b[2] - b[1], b[1]), (e, hi), Val(K))
    w = 2 / (sqrt(convert(T, π)) * (2 * x * d[K + 1][1] - ix * d[K + 1][2]))
    p = _recurrence((b, _) -> b * ix, w, Val(K))
    return ntuple(i -> d[K + 2 - i][1] * p[i], Val(K + 1))
end

"""
    erf(x), erfc(x), erfcx(x)

The error function erf(x) = (2/√π)·∫₀ˣ exp(−t²) dt, erfc = 1 − erf and erfcx(x) = exp(x²)·erfc(x) of a
float or a `Taylor` number. `public`, not exported.
"""
function erf(x::T) where {T <: AbstractFloat}
    abs(x) <= _ERF_SWITCH && return _erf_small(x)
    return copysign(one(T) - exp(-x * x) * _erfcx_coefficients(abs(x), Val(0))[1], x)
end
function erfc(x::T) where {T <: AbstractFloat}
    abs(x) <= _ERFCX_SWITCH && return one(T) - _erf_small(x)
    t = exp(-x * x) * _erfcx_coefficients(abs(x), Val(0))[1]
    return x > 0 ? t : 2 - t
end
function erfcx(x::T) where {T <: AbstractFloat}
    x > _ERFCX_SWITCH && return _erfcx_coefficients(x, Val(0))[1]
    return exp(x * x) * erfc(x)
end

# The series of value v and derivative s·(2/√π)·exp(−x²): the coefficients u_k of
# exp(−(x + h)²) follow (k + 1)·u_{k+1} = −2(x·u_k + u_{k-1}).
@inline function _gauss_antiderivative(a::Taylor{N, K, M, T}, v::T, s::T) where {N, K, M, T}
    x = value(a)
    g = s * 2 * exp(-x * x) / sqrt(convert(T, π))
    u = _recurrence((w, k) -> (w[2], -2 * (x * w[2] + w[1]) / T(k)), (zero(T), g), Val(K))
    return compose(a, ntuple(i -> isone(i) ? v : u[i - 1][2] / T(i - 1), Val(K + 1)), one(T))
end
erf(a::Taylor{N, K, M, T}) where {N, K, M, T} = _gauss_antiderivative(a, erf(value(a)), one(T))
erfc(a::Taylor{N, K, M, T}) where {N, K, M, T} = _gauss_antiderivative(a, erfc(value(a)), -one(T))

# Up to `_ERFCX_SWITCH` upward: c_1 = 2x·c_0 − 2/√π and (k + 1)·c_{k+1} = 2(x·c_k + c_{k-1}).
function erfcx(a::Taylor{N, K, M, T}) where {N, K, M, T}
    x = value(a)
    x > _ERFCX_SWITCH && return compose(a, _erfcx_coefficients(x, Val(K)), one(T))
    q = 2 / sqrt(convert(T, π))
    c = _recurrence((w, k) -> (w[2], (2 * (x * w[2] + w[1]) - (isone(k) ? q : zero(T))) / T(k)), (zero(T), erfcx(x)), Val(K))
    return compose(a, ntuple(i -> c[i][2], Val(K + 1)), one(T))
end

# --- exponential integral -------------------------------------------------------------------------

# exp(x)·E₁(x) by the continued fraction DLMF 6.9.1,
# 1/(x + 1/(1 + 1/(x + 2/(1 + 2/(x + …))))), evaluated backward from the level n, for x ≥ 2: a number or a
# univariate series. Its error decreases like exp(−4√(nx)).
@inline _e1_steps(::Type{T}) where {T} = 30 + (precision(T) * precision(T)) ÷ 50
@inline function _e1x_fraction(x)
    f = x
    for n in _e1_steps(typeof(value(x))):-1:1
        f = x + n / (1 + n / f)
    end
    return inv(f)
end

# E₁(x) for 0 < x < 2 by DLMF 6.6.2, −γ − ln x − Σ (−x)ⁿ/(n!·n).
@inline function _e1_series(x::T) where {T}
    s, t = zero(T), one(T)
    for n in 1:(precision(T) ÷ 2 + 12)
        t *= -x / T(n)
        s += t / T(n)
    end
    return -convert(T, Base.MathConstants.eulergamma) - log(x) - s
end

"""
    expint_e1(x), expint_e1x(x)

The exponential integral E₁(x) = ∫ₓ^∞ exp(−t)/t dt and exp(x)·E₁(x) for x > 0, a float or a `Taylor`
number. A negative x throws a `DomainError`. `public`, not exported.
"""
expint_e1x(x::T) where {T <: AbstractFloat} = x < 2 ? exp(x) * _e1_series(x) : _e1x_fraction(x)
expint_e1(x::T) where {T <: AbstractFloat} = x < 2 ? _e1_series(x) : exp(-x) * _e1x_fraction(x)

# f = exp(x)·E₁(x) has f' = f − 1/x: (k + 1)·f_{k+1} = f_k − (−1)ᵏ/x^(k+1). For x ≥ 2, where the
# difference cancels, the fraction is evaluated on the series. The pairs are (f_k, (−1)ᵏ/x^(k+1)).
function expint_e1x(a::Taylor{N, K, M, T}) where {N, K, M, T}
    x = value(a)
    x < 2 || return _through(_e1x_fraction, a)
    ix = inv(x)
    f = _recurrence((w, k) -> ((w[1] - w[2]) / T(k), -w[2] * ix), (expint_e1x(x), ix), Val(K))
    return compose(a, ntuple(i -> f[i][1], Val(K + 1)), one(T))
end
expint_e1(a::Taylor) = exp(-a) * expint_e1x(a)

# --- Lambert W ------------------------------------------------------------------------------------

"""
    lambertw(x)

The principal branch W₀ of W·exp(W) = x, x ≥ −1/e, of a float or a `Taylor` number (DLMF 4.13.1). At
x = −1/e the derivatives are singular. `public`, not exported.
"""
function lambertw(x::T) where {T <: AbstractFloat}
    e = exp(one(T))
    x >= -inv(e) || throw(DomainError(x, "PureTaylor: lambertw needs x ≥ -1/e"))
    # The first terms at the branch point (DLMF 4.13.9_1) and, for x ≥ 0, log(1 + x) as the start.
    w = x < 0 ? sqrt(2 * max(e * x + 1, zero(T))) - 1 : log1p(x)
    isfinite(w) || return w
    # Halley's iteration for w − x·exp(−w): cubic, 7 steps reach any precision in use.
    for _ in 1:7
        d = 1 + w
        p = w - x * exp(-w)
        w = iszero(d) ? w : w - p / (d - (w + 2) * p / (2 * d))
    end
    return w
end

# w·exp(w) = u for the series u = x + h: each step of w ← w − (w − u·exp(−w))/(1 + w₀), whose divisor is the
# derivative at the value, makes one more order right.
@inline function _lambertw_series(u::Taylor{1, K}, w0::T) where {K, T}
    r = inv(1 + w0)
    w = zero(u) + w0
    for _ in 1:K
        w -= (w - u * exp(-w)) * r
    end
    return w
end
function lambertw(a::Taylor{N, K, M, T}) where {N, K, M, T}
    w0 = lambertw(value(a))
    return compose(a, _lambertw_series(variable(Val(1), Val(K), Val(1), value(a)), w0).c, one(T))
end

# --- dilogarithm ----------------------------------------------------------------------------------

# The order of the series, 0 for a number.
@inline _order(::AbstractFloat) = 0
@inline _order(::Taylor{N, K}) where {N, K} = K
# Li₂(x) = Σ xⁿ/n² for |x| ≤ 1/2 (DLMF 25.12.1), a number or a series. The k-th coefficient of the series sums
# binomial(n, k)·xⁿ⁻ᵏ/n², so each order needs log2(precision) more terms.
@inline function _dilog_small(x)
    T = typeof(value(x))
    s = zero(x)
    for k in (precision(T) + 2 + _order(x) * ndigits(precision(T); base = 2)):-1:1
        s = x * (inv(T(k) * T(k)) + s)
    end
    return s
end
# 0 ≤ x ≤ 1: above 1/2 by the reflection DLMF 25.12.6.
@inline function _dilog_unit(x)
    2 * value(x) <= 1 && return _dilog_small(x)
    T = typeof(value(x))
    return convert(T, π)^2 / 6 - log(x) * log1p(-x) - _dilog_small(1 - x)
end
# x < −1 by the inversion DLMF 25.12.4, −1 ≤ x < −1/2 by Landen's identity DLMF 25.12.3, whose argument
# x/(x − 1) lies in (1/3, 1/2].
@inline function _dilog(x)
    value(x) < 0 || return _dilog_unit(x)
    -1 <= 2 * value(x) && return _dilog_small(x)
    value(x) >= -1 && return -_dilog_small(x / (x - 1)) - log1p(-x)^2 / 2
    T = typeof(value(x))
    y = inv(x)
    return -convert(T, π)^2 / 6 - log(-x)^2 / 2 - (2 * value(y) >= -1 ? _dilog_small(y) : -_dilog_small(y / (y - 1)) - log1p(-y)^2 / 2)
end

"""
    dilog(x)

The dilogarithm Li₂(x) = −∫₀ˣ ln(1 − t)/t dt for x ≤ 1, a float or a `Taylor` number; a larger x throws
a `DomainError`. At x = 1 the derivatives are singular and a `Taylor` result is not finite. `public`, not exported.
"""
dilog(x::T) where {T <: AbstractFloat} = value(x) == 1 ? convert(T, π)^2 / 6 : _dilog(x)
dilog(a::Taylor) = _through(_dilog, a)

# --- modified Bessel functions --------------------------------------------------------------------

# I_ν(x), ν = 0, 1, by the trapezoidal rule with 2m intervals on [0, π] for (1/π)·∫₀^π exp(x·cos θ)·cos(νθ) dθ
# (DLMF 10.32.3). The integrand is even and 2π-periodic, so the error is the sum of the I_{4mj ± ν}(x), j ≥ 1.
# The nodes θ and π − θ together give cosh(x·cos θ) for ν = 0 and cos θ·sinh(x·cos θ) for ν = 1, whose sums have
# terms of one sign. `x` is a number or a series. The result is infinite where cosh(x) is.
@inline function _besseli(x, ::Val{ν}) where {ν}
    T = typeof(value(x))
    s = iszero(ν) ? cosh(x) : sinh(x)
    isfinite(value(s)) || return s
    m = precision(T) ÷ 4 + ceil(Int, sqrt(precision(T) * Float64(abs(value(x))) / 2)) + 2
    iszero(ν) && (s += one(T))
    for j in 1:(m - 1)
        c = cospi(T(j) / T(2 * m))
        s += 2 * (iszero(ν) ? cosh(x * c) : c * sinh(x * c))
    end
    return s / T(2 * m)
end

# K_ν(x), ν = 0, 1, for x > 0 by the trapezoidal rule for ∫₀^∞ exp(−x·cosh t)·cosh(νt) dt (DLMF 10.32.9).
# The integrand is entire in t and decays doubly exponentially. The relative error of the step h is about
# exp(x − π²/h) for small x; for large x the integrand is a Gaussian of the width 1/√x, with the error
# exp(−2π²/(h²x)), so the step then decreases like 1/√x.
@inline function _besselk(x, ::Val{ν}) where {ν}
    T = typeof(value(x))
    # Where exp(−x) underflows every term is 0.
    s = exp(-x) / 2
    value(s) > 0 || return s
    h = min(9 / T(precision(T)), 5 / sqrt(T(precision(T)) * value(x)))
    top = value(x) > 0 ? acosh(1 + T(precision(T) + 20) / value(x)) : T(Inf)
    isfinite(top) || throw(DomainError(value(x), "PureTaylor: besselk0 and besselk1 need x > 0 with 1/x far below overflow"))
    for j in 1:ceil(Int, top / h)
        c = cosh(T(j) * h)
        s += exp(-x * c) * (iszero(ν) ? one(T) : c)
    end
    return s * h
end

"""
    besseli0(x), besseli1(x), besselk0(x), besselk1(x)

The modified Bessel functions I₀, I₁ and, for x > 0, K₀, K₁ of a float or a `Taylor` number. K₀ and K₁ throw a
`DomainError` for x ≤ 0 and where 1/x is close to overflow. `public`, not exported.
"""
besseli0(x::AbstractFloat) = _besseli(x, Val(0))
besseli1(x::AbstractFloat) = _besseli(x, Val(1))
besselk0(x::AbstractFloat) = _besselk(x, Val(0))
besselk1(x::AbstractFloat) = _besselk(x, Val(1))
@inline _besseli0(x) = _besseli(x, Val(0))
@inline _besseli1(x) = _besseli(x, Val(1))
@inline _besselk0(x) = _besselk(x, Val(0))
@inline _besselk1(x) = _besselk(x, Val(1))
besseli0(a::Taylor) = _through(_besseli0, a)
besseli1(a::Taylor) = _through(_besseli1, a)
besselk0(a::Taylor) = _through(_besselk0, a)
besselk1(a::Taylor) = _through(_besselk1, a)
