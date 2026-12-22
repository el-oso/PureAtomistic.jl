# The attenuation functions of short-range exchange as functions of a = ω/(2k), k the (effective) Fermi wave
# number: the factor of the LDA exchange with the operator erfc(ωr)/r (J₁, `attenuation_erf`) and exp(−ωr)/r
# (`attenuation_yukawa`), and the factors J₂ and J₃ of the density-matrix expansion with erfc(ωr)/r. The
# closed forms are those of the math files `lda/lda_x_erf`, `lda/yukawa_x` and `hyb/pjs18_x`. They cancel
# at large a, where the functions go to zero as inverse powers of a: there each is its power series in
# y = 1/(4a²) (erfc) or y = 1/a² (Yukawa), without the terms of the closed form that cancel. The
# hints of `gen/hints/` call `attenuation_erf`, `attenuation_yukawa`, `attenuation_j2` and `attenuation_j3`.

# The series coefficients in 256-bit BigFloat, rounded once to Float64 and Float32 at load. With
# B_n = (−1)ⁿ/n! (exp(−y)) and E_n = B_n/(2n + 1) (√π·erf(x)/(2x), x² = y), the powers of 1/y of the closed
# forms cancel and J₂ = 6·Σ_{n≥2} β_n·y^(n−1), J₃ = (8/7)·Σ_{n≥1} γ_n·yⁿ. The Yukawa factor is
# −(8/3)·Σ_{n≥1} (−1)ⁿ·(1/(2n + 1) + 1/(4(n + 2)) − 3/(4(n + 1)))·yⁿ, for y < 1.
const _ATTENUATION_SERIES_EXACT = setprecision(BigFloat, 256) do
    B(n) = big(-1)^n / factorial(big(n))
    E(n) = B(n) / (2n + 1)
    β(n) = 5 * B(n + 1) - 4 * B(n + 2) + 10 * E(n)
    γ(n) = -2 * B(n + 1) + 16 * B(n + 2) - 9 * B(n + 3) + 15 * B(n + 4) - 120 * B(n + 5) - 4 * E(n) + 30 * E(n + 1)
    δ(n) = big(-1)^n * (1 / big(2n + 1) + 1 / big(4 * (n + 2)) - 3 / big(4 * (n + 1)))
    (
        j2 = ntuple(n -> 6 * β(n + 1), Val(28)), j3 = ntuple(n -> 8 * γ(n) / 7, Val(28)),
        yukawa = ntuple(n -> -8 * δ(n) / 3, Val(30)),
    )
end
const _ATTENUATION_SERIES_FLOAT64 = map(t -> map(Float64, t), _ATTENUATION_SERIES_EXACT)
const _ATTENUATION_SERIES_FLOAT32 = map(t -> map(Float32, t), _ATTENUATION_SERIES_EXACT)
@inline _attenuation_series(::Type{R}) where {R} = map(t -> map(x -> convert(R, x), t), _ATTENUATION_SERIES_EXACT)
@inline _attenuation_series(::Type{Float64}) = _ATTENUATION_SERIES_FLOAT64
@inline _attenuation_series(::Type{Float32}) = _ATTENUATION_SERIES_FLOAT32

# √π·erf(x)/x and exp(−x²) for x at or above the switch 5/3 of `_attenuation`.
@inline _erf_over_x(x, ix) = sqrt(convert(typeof(value(x)), π)) * _erf_large(x) * ix

# J₂ at x = 1/(2a): 1 + 6i·[(5i − 4i²)·B − 3 − 9i + 4i² + 5R], i = 1/x², above the switch.
@inline function _attenuation_j2(x)
    R = typeof(value(x))
    big = value(x) > _attenuation_switch(R)
    xe = _raise(x, _attenuation_switch(R))
    ix = inv(xe)
    i = ix * ix
    closed = 1 + 6 * i * ((i * (5 - 4 * i)) * _gauss_series(xe) - 3 + i * (4 * i - 9) + 5 * _erf_over_x(xe, ix))
    xs = ifelse(big, zero(x), x)
    y = xs * xs
    return ifelse(big, closed, y * _horner4(_attenuation_series(R).j2, y))
end

# J₃ at x = 1/(2a), i = 1/x²:
# 1 + (8/7)·[(−2i + 16i² − 9i³ + 15i⁴ − 120i⁵)·B − 52.5i² + 84i³ − 135i⁴ + 120i⁵ + (15i − 2)·R].
@inline function _attenuation_j3(x)
    R = typeof(value(x))
    big = value(x) > _attenuation_switch(R)
    xe = _raise(x, _attenuation_switch(R))
    ix = inv(xe)
    i = ix * ix
    b = i * (-2 + i * (16 + i * (-9 + i * (15 - 120 * i))))
    p = (i * i) * (convert(R, -105) / 2 + i * (84 + i * (-135 + 120 * i)))
    closed = 1 + (b * _gauss_series(xe) + p + (15 * i - 2) * _erf_over_x(xe, ix)) * (convert(R, 8) / 7)
    xs = ifelse(big, zero(x), x)
    y = xs * xs
    return ifelse(big, closed, y * _horner4(_attenuation_series(R).j3, y))
end

# The Yukawa factor at x = 1/a, y = x²: 1 − (8/3)·[atan(x)/x + (1 − (1/y + 3)·ln(1 + y))/(4y)] for x > 13/25, the
# series below, whose terms decrease at least like 0.27ⁿ there.
@inline function _attenuation_yukawa(x)
    R = typeof(value(x))
    switch = convert(R, 13) / 25
    big = value(x) > switch
    xe = _raise(x, switch)
    ix = inv(xe)
    i = ix * ix
    closed = 1 - (fast_atan(xe) * ix + (i / 4) * (1 - (i + 3) * fast_log1p(xe * xe))) * (convert(R, 8) / 3)
    xs = ifelse(big, zero(x), x)
    y = xs * xs
    return ifelse(big, closed, y * _horner4(_attenuation_series(R).yukawa, y))
end

# g(c/a) for a ≥ 0, and 1 with every derivative zero at a = 0 (ω = 0, no attenuation).
@inline function _attenuated(g::G, a, c) where {G}
    none = iszero(value(a))
    f = _math_through(g, c * inv(ifelse(none, one(a), a)))
    return ifelse(none, one(f), f)
end

@inline attenuation_erf(a) = _attenuated(_attenuation, a, inv(convert(typeof(value(a)), 2)))
@inline attenuation_j2(a) = _attenuated(_attenuation_j2, a, inv(convert(typeof(value(a)), 2)))
@inline attenuation_j3(a) = _attenuated(_attenuation_j3, a, inv(convert(typeof(value(a)), 2)))
@inline attenuation_yukawa(a) = _attenuated(_attenuation_yukawa, a, one(value(a)))

# The instantiations the StrictMode policy checks, those of `_attenuation`.
@strict_function signatures = _ATTENUATION_SIGNATURES.x _attenuation_j2
@strict_function signatures = _ATTENUATION_SIGNATURES.x _attenuation_j3
@strict_function signatures = _ATTENUATION_SIGNATURES.x _attenuation_yukawa
@strict_function signatures = [(Type{Float64},), (Type{Float32},)] _attenuation_series
