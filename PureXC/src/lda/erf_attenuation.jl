# The attenuation function F of the erfc-attenuated short-range LDA exchange, from the spec
# `lda/lda_x_erf.md`. Labels (E1)–(E3) are those of that spec. The variable is x = 1/(2a) = k_Fσ/ω,
# so that y = x² = 1/(4a²) is the argument of the series (E3).

# d_j of (E3), (−1)^(j+1)·2/((j + 2)!·(2j + 1)) for j = 1…28, in 256-bit BigFloat and rounded once
# to Float64 and Float32 at load.
const _ATTENUATION_TERMS = 28
const _ATTENUATION_EXACT = setprecision(BigFloat, 256) do
    ntuple(j -> 2 * (-1)^(j + 1) / (factorial(big(j + 2)) * (2j + 1)), Val(_ATTENUATION_TERMS))
end
const _ATTENUATION_FLOAT64 = map(Float64, _ATTENUATION_EXACT)
const _ATTENUATION_FLOAT32 = map(Float32, _ATTENUATION_EXACT)
@inline _attenuation_d(::Type{R}) where {R} = map(x -> convert(R, x), _ATTENUATION_EXACT)
@inline _attenuation_d(::Type{Float64}) = _ATTENUATION_FLOAT64
@inline _attenuation_d(::Type{Float32}) = _ATTENUATION_FLOAT32

# The branch point: the closed form (E2) is used for x > 5/3 (a_σ < 0.3), the series (E3) below.
_attenuation_switch(::Type{R}) where {R} = convert(R, 5) / 3

# The number of terms of the continued fraction of erfc, the smallest at which its truncation error
# at x = 5/3 is below the rounding of the type (measured: 4.5e-15 relative at 80 terms in Float64,
# 1.2e-9 at 30 in Float32), and about 2.5 per bit of any other type.
@inline _erfc_terms(::Type{Float64}) = 80
@inline _erfc_terms(::Type{Float32}) = 30
@inline _erfc_terms(::Type{R}) where {R} = ceil(Int, 5 * precision(R) / 2) + 20

# exp(−x²) of a number x, exactly zero where x² exceeds the bound of `fast_exp`.
@inline function _gauss(x::R) where {R <: Union{Float32, Float64}}
    q = x * x
    big = q > _seed_exp_bound(R)
    return ifelse(big, zero(R), fast_exp(-ifelse(big, zero(R), q)))
end
@inline _gauss(x::R) where {R} = exp(-(x * x))

# erfc(x) for x ≥ 5/3 by the continued fraction
#     erfc(x) = exp(−x²)/√π · 1/(x + (1/2)/(x + 1/(x + (3/2)/(x + …)))),
# evaluated backward; it converges for every x > 0 and fastest at large x.
@inline function _erfc_large(x::R) where {R}
    f = x
    for k in _erfc_terms(R):-1:1
        f = x + (convert(R, k) / 2) / f
    end
    return _gauss(x) / (sqrt(convert(R, π)) * f)
end

# erf(x) = 1 − erfc(x) for x ≥ 5/3, where erfc ≤ 0.017 so that the difference loses nothing. A series
# has the derivatives (2/√π)·(−1)^(k−1)·H_(k−1)(x₀)·exp(−x₀²) of order k ≥ 1 (Hermite polynomials).
@inline _erf_large(x::Real) = 1 - _erfc_large(x)
@inline function _erf_large(x::Taylor{N, K, M, T}) where {N, K, M, T}
    x0 = value(x)
    c = 2 * _gauss(x0) / sqrt(convert(T, π))
    # h[k] = H_(k−2)(x₀)/(k − 1)! with the recurrence H_(m+1) = 2x₀H_m − 2m·H_(m−1).
    d = ntuple(Val(K + 1)) do j
        if j == 1
            return 1 - _erfc_large(x0)
        end
        m = j - 2
        hm1, hm = zero(T), one(T)
        for i in 1:m
            hm1, hm = hm, 2 * x0 * hm - 2 * (i - 1) * hm1
        end
        # erf^(k)/k! with k = j − 1: c·(−1)^(k−1)·H_(k−1)/k!
        return c * ifelse(iseven(m), one(T), -one(T)) * hm / factorial(m + 1)
    end
    return compose(x, d, one(T))
end

# F of (E2) and (E3) at x = k_Fσ/ω, a number or a series: the closed form
#     F = 1 − (4/(3x))·[√π·erf(x) − 3/(2x) + 1/(2x³) + (1/x − 1/(2x³))·exp(−x²)]
# for x > 5/3 and the series Σ d_j x^(2j) after it. The branch not taken is evaluated at a point
# where it is finite, and its value discarded.
@inline function _attenuation(x)
    R = typeof(value(x))
    big = value(x) > _attenuation_switch(R)
    xe = _raise(x, _attenuation_switch(R))
    ix = inv(xe)
    ix3 = ix * ix * ix
    half = inv(convert(R, 2))
    bracket = sqrt(convert(R, π)) * _erf_large(xe) - convert(R, 3) / 2 * ix + half * ix3 + (ix - half * ix3) * _gauss_series(xe)
    closed = 1 - (convert(R, 4) / 3) * ix * bracket
    y = ifelse(big, zero(x), x) * ifelse(big, zero(x), x)
    d = _attenuation_d(R)
    return ifelse(big, closed, y * _m06_poly(d, y))
end

# exp(−x²) of a number or series.
@inline _gauss_series(x::Real) = _gauss(x)
@inline _gauss_series(x::Taylor) = fast_exp(_raise(-(x * x), -_seed_exp_bound(typeof(value(x)))))

# The instantiations the StrictMode policy checks, in Float64 and Float32: plain values, and the
# univariate series of orders 1 to 4 that `_scan_through` hands to `_attenuation`. Built by a top-level
# loop, which defines no method of the package.
const _ATTENUATION_SIGNATURES = let s = (x = Any[],)
    for T in (Float64, Float32)
        push!(s.x, (T,))
        for K in 1:4
            push!(s.x, (typeof(variable(Val(1), Val(K), Val(1), one(T))),))
        end
    end
    s
end
@strict_function signatures = _ATTENUATION_SIGNATURES.x _attenuation
@strict_function signatures = _ATTENUATION_SIGNATURES.x _erf_large
@strict_function signatures = _ATTENUATION_SIGNATURES.x _gauss_series
@strict_function signatures = [(Type{Float64},), (Type{Float32},)] _attenuation_d
