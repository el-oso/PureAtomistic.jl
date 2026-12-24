# The attenuation functions of short-range exchange as functions of a = ω/(2k), k the (effective) Fermi wave
# number: the factor of the LDA exchange with the operator erfc(ωr)/r (J₁, `attenuation_erf`) and exp(−ωr)/r
# (`attenuation_yukawa`), and the factors J₂ and J₃ of the density-matrix expansion with erfc(ωr)/r. The
# closed forms are those of the math files `lda/lda_x_erf`, `lda/yukawa_x` and `hyb/pjs18_x`. They cancel
# at large a, where the functions go to zero as inverse powers of a: there each is its power series in
# y = 1/(4a²) (erfc) or y = 1/a² (Yukawa), without the terms of the closed form that cancel. The
# hints of `gen/hints/` call `attenuation_erf`, `attenuation_yukawa`, `attenuation_j2` and `attenuation_j3`.

# The series coefficients in the BigFloat precision in force. With
# B_n = (−1)ⁿ/n! (exp(−y)) and E_n = B_n/(2n + 1) (√π·erf(x)/(2x), x² = y), the powers of 1/y of the closed
# forms cancel and J₂ = 6·Σ_{n≥2} β_n·y^(n−1), J₃ = (8/7)·Σ_{n≥1} γ_n·yⁿ. The Yukawa factor is
# −(8/3)·Σ_{n≥1} (−1)ⁿ·(1/(2n + 1) + 1/(4(n + 2)) − 3/(4(n + 1)))·yⁿ, for y < 1.
_exp_coefficient(n::Int) = big(-1)^n / factorial(big(n))
_erf_coefficient(n::Int) = _exp_coefficient(n) / (2n + 1)
function _j2_coefficient(j::Int)
    n = j + 1
    return 6 * (5 * _exp_coefficient(n + 1) - 4 * _exp_coefficient(n + 2) + 10 * _erf_coefficient(n))
end
function _j3_coefficient(n::Int)
    b = -2 * _exp_coefficient(n + 1) + 16 * _exp_coefficient(n + 2) - 9 * _exp_coefficient(n + 3) + 15 * _exp_coefficient(n + 4) - 120 * _exp_coefficient(n + 5)
    return 8 * (b - 4 * _erf_coefficient(n) + 30 * _erf_coefficient(n + 1)) / 7
end
_yukawa_coefficient(n::Int) = -8 * (big(-1)^n * (1 / big(2n + 1) + 1 / big(4 * (n + 2)) - 3 / big(4 * (n + 1)))) / 3

# Those of the polynomials in Float64 and Float32, formed in 256 bits and rounded once at load.
const _ATTENUATION_SERIES_EXACT = setprecision(BigFloat, 256) do
    (j2 = ntuple(_j2_coefficient, Val(28)), j3 = ntuple(_j3_coefficient, Val(28)), yukawa = ntuple(_yukawa_coefficient, Val(30)))
end
const _ATTENUATION_SERIES_FLOAT64 = map(t -> map(Float64, t), _ATTENUATION_SERIES_EXACT)
const _ATTENUATION_SERIES_FLOAT32 = map(t -> map(Float32, t), _ATTENUATION_SERIES_EXACT)
@inline _attenuation_series(::Type{Float64}) = _ATTENUATION_SERIES_FLOAT64
@inline _attenuation_series(::Type{Float32}) = _ATTENUATION_SERIES_FLOAT32
@inline _j2_table(::Type{R}) where {R} = _attenuation_series(R).j2
@inline _j3_table(::Type{R}) where {R} = _attenuation_series(R).j3
@inline _yukawa_table(::Type{R}) where {R} = _attenuation_series(R).yukawa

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
    return ifelse(big, closed, y * _attenuation_sum(_j2_table, _j2_coefficient, y, R))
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
    return ifelse(big, closed, y * _attenuation_sum(_j3_table, _j3_coefficient, y, R))
end

# The Yukawa factor at x = 1/a, y = x²: 1 − (8/3)·[atan(x)/x + (1 − (1/y + 3)·ln(1 + y))/(4y)] for x > 13/25, the
# series below, whose terms decrease at least like 0.27ⁿ there.
@inline function _attenuation_yukawa(x)
    big, closed, _, y, s = _yukawa_forms(x)
    return ifelse(big, closed, y * s)
end
# The same divided by x².
@inline function _attenuation_yukawa_over_square(x)
    big, closed, i, _, s = _yukawa_forms(x)
    return ifelse(big, closed * i, s)
end
# Whether x is above the switch, the closed form and 1/x² there, and x² and the sum of the series below it.
@inline function _yukawa_forms(x)
    R = typeof(value(x))
    switch = convert(R, 13) / 25
    big = value(x) > switch
    xe = _raise(x, switch)
    ix = inv(xe)
    i = ix * ix
    closed = 1 - (fast_atan(xe) * ix + (i / 4) * (1 - (i + 3) * fast_log1p(xe * xe))) * (convert(R, 8) / 3)
    xs = ifelse(big, zero(x), x)
    y = xs * xs
    return big, closed, i, y, _attenuation_sum(_yukawa_table, _yukawa_coefficient, y, R)
end

# x = c/a for a ≥ 0, c where a = 0. The functions of one a share it, and what follows from it.
@inline _attenuation_argument(a, c) = c * inv(ifelse(iszero(value(a)), one(a), a))
# g(c/a) for a ≥ 0, and 1 with every derivative zero at a = 0 (ω = 0, no attenuation).
@inline function _attenuated(g::G, a, c) where {G}
    f = _math_through(g, _attenuation_argument(a, c))
    return ifelse(iszero(value(a)), one(f), f)
end

@inline attenuation_erf(a) = _attenuated(_attenuation, a, inv(convert(typeof(value(a)), 2)))
@inline attenuation_j2(a) = _attenuated(_attenuation_j2, a, inv(convert(typeof(value(a)), 2)))
@inline attenuation_j3(a) = _attenuated(_attenuation_j3, a, inv(convert(typeof(value(a)), 2)))
@inline attenuation_yukawa(a) = _attenuated(_attenuation_yukawa, a, one(value(a)))

# The factors of the LDA exchange divided by k²/ω² = 1/(4a²), for a > 0. In a gradient-corrected exchange with an effective k,
# k² = c·n^(2/3)/F, the energy att·F·n^(4/3) goes to a function of n alone at small k: the derivatives of att and F with
# respect to σ cancel but for a part of order k²/ω². Written as (4a²·att)·(c·n^(2/3)/ω²) it has no such difference.
@inline attenuation_erf_scaled(a) = _math_through(_attenuation_over_square, _attenuation_argument(a, inv(convert(typeof(value(a)), 2))))
@inline attenuation_yukawa_scaled(a) = 4 * _math_through(_attenuation_yukawa_over_square, _attenuation_argument(a, one(value(a))))

# The instantiations the StrictMode policy checks, those of `_attenuation`.
@strict_function signatures = _ATTENUATION_SIGNATURES.x _attenuation_j2
@strict_function signatures = _ATTENUATION_SIGNATURES.x _attenuation_j3
@strict_function signatures = _ATTENUATION_SIGNATURES.x _attenuation_yukawa
@strict_function signatures = _ATTENUATION_SIGNATURES.x _attenuation_yukawa_over_square
@strict_function signatures = _ATTENUATION_SIGNATURES.x _yukawa_forms
@strict_function signatures = [(Type{Float64},), (Type{Float32},)] _attenuation_series
