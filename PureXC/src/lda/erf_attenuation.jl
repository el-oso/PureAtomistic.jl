# The attenuation function F of the erfc-attenuated short-range LDA exchange, from the spec
# `lda/lda_x_erf.md`. Labels (E1)–(E3) are those of that spec. The variable is x = 1/(2a) = k_Fσ/ω,
# so that y = x² = 1/(4a²) is the argument of the series (E3).

# d_j of (E3), (−1)^(j+1)·2/((j + 2)!·(2j + 1)), in the BigFloat precision in force. For j = 1…24 they are formed in
# 256 bits and rounded once to Float64 and Float32 at load; at y = (5/3)² the first term left out is below 1e-18.
_attenuation_coefficient(j::Int) = 2 * (-1)^(j + 1) / (factorial(big(j + 2)) * (2j + 1))
const _ATTENUATION_TERMS = 24
const _ATTENUATION_EXACT = setprecision(BigFloat, 256) do
    ntuple(_attenuation_coefficient, Val(_ATTENUATION_TERMS))
end
const _ATTENUATION_FLOAT64 = map(Float64, _ATTENUATION_EXACT)
const _ATTENUATION_FLOAT32 = map(Float32, _ATTENUATION_EXACT)
@inline _attenuation_d(::Type{Float64}) = _ATTENUATION_FLOAT64
@inline _attenuation_d(::Type{Float32}) = _ATTENUATION_FLOAT32

# Σ_{j ≥ 1} d(j)·y^(j−1) for a number or series y with values in R: the polynomial of the coefficients `table(R)` in
# Float64 and Float32, and in any other type the series itself with as many terms as its precision asks for.
@inline _attenuation_sum(table::F, d::D, y, ::Type{R}) where {F, D, R <: Union{Float32, Float64}} = _horner4(table(R), y)
function _attenuation_sum(table::F, d::D, y, ::Type{R}) where {F, D, R}
    n = _attenuation_terms(R)
    s = zero(y) + convert(R, d(n))
    for j in (n - 1):-1:1
        s = s * y + convert(R, d(j))
    end
    return s
end
# Terms that decrease at least like 0.2704ʲ (0.53 per bit), the slowest of the series of `src/attenuation.jl`, with a
# margin; those of (E3) at y ≤ (5/3)² decrease like yʲ/j!, faster.
_attenuation_terms(::Type{R}) where {R} = (3 * precision(R)) ÷ 5 + 20

# The branch point: the closed form (E2) is used for x > 5/3 (a_σ < 0.3), the series (E3) below.
_attenuation_switch(::Type{R}) where {R} = convert(R, 5) / 3

# The number n of terms of the continued fraction of erfc for a type that does not evaluate the polynomial form. Its
# relative error is about exp(−2x√(2n)), so at x = 5/3 it is below 2^(−p) for n above 0.022·p²; the margin is 1.5.
@inline _erfc_terms(::Type{R}) where {R} = 40 + (precision(R) * precision(R)) ÷ 30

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
@inline function _erfc_large_cf(x::R) where {R}
    f = x
    for k in _erfc_terms(R):-1:1
        f = x + (convert(R, k) / 2) / f
    end
    return _gauss(x) / (sqrt(convert(R, π)) * f)
end

# Polynomial Σ c_i x^(i−1) as four interleaved Horner chains in x⁴, so that the dependent
# multiply-adds do not set the pace of a vectorized loop.
@inline function _horner4(c::Tuple, x)
    n = length(c)
    z = x * x
    w = z * z
    p0 = _m06_poly(ntuple(i -> c[4i - 3], Val(cld(n, 4))), w)
    p1 = _m06_poly(ntuple(i -> c[4i - 2], Val(cld(n - 1, 4))), w)
    p2 = _m06_poly(ntuple(i -> c[4i - 1], Val(cld(n - 2, 4))), w)
    p3 = _m06_poly(ntuple(i -> c[4i], Val(cld(n - 3, 4))), w)
    return (p0 + x * p1) + z * (p2 + x * p3)
end

# Hardware floats evaluate erfc(x) = exp(−x²)·Ψ/(√π·x) for x ≥ 5/3 with Ψ(x) = √π·x·erfcx(x) =
# 1 − 1/(2x²) + …, a function free of data-dependent loops, so that the evaluation vectorizes. With
# t = 1/x, Ψ is a polynomial
#   in t − _ERFC_CENTER of degree 16 for x < _ERFC_SPLIT, interpolating Ψ at the Chebyshev
#     nodes of [1/_ERFC_SPLIT, 3/5];
#   in t² of degree 12 for x ≥ _ERFC_SPLIT, interpolating Ψ at the Chebyshev nodes of
#     [0, 1/_ERFC_SPLIT²].
# The interpolants fit the continued fraction of `_erfc_large_cf`; their relative error against it is below 1e-15 over the whole range (the test holds erfc to 5e-14).
const _ERFC_SPLIT = 4
const _ERFC_CENTER = 0.4

# The interpolation coefficients, lowest power first, rounded once from the 384-bit BigFloat fit
# (the test "erfc coefficients" regenerates and compares them).
const _ERFC_FLOAT64 = (
    mid = (0.9341113794389103, -0.2762590560632228, -0.14035309018920733, 0.2932727816566987, -0.21146098919473844, -0.020562915604500707, 0.2730659077388008, -0.3998199657562023, 0.28487569161205095, 0.10003338103562896, -0.6443042562121902, 1.0807461349232446, -1.0347059685832278, 0.13863012179316467, 1.815154629022737, -4.126698516052004, 3.7767874926883023),
    tail = (0.9999999999999999, -0.49999999999925926, 0.749999999329735, -1.8749997597095753, 6.56245480552776, -29.52612887126107, 162.04316517585417, -1036.5202424959782, 7225.098056282326, -49073.08194918293, 278851.49358149845, -1.09328007726717e6, 2.110891354525606e6),
)
const _ERFC_FLOAT32 = (
    mid = (0.93411136f0, -0.27625906f0, -0.14035308f0, 0.2932728f0, -0.211461f0, -0.020562915f0, 0.2730659f0, -0.39981997f0, 0.2848757f0, 0.10003338f0, -0.6443043f0, 1.0807462f0, -1.034706f0, 0.13863012f0, 1.8151547f0, -4.1266985f0, 3.7767875f0),
    tail = (1.0f0, -0.5f0, 0.75f0, -1.8749998f0, 6.5624547f0, -29.526129f0, 162.04317f0, -1036.5203f0, 7225.098f0, -49073.082f0, 278851.5f0, -1.0932801f6, 2.1108912f6),
)
@inline _erfc_coefficients(::Type{Float64}) = _ERFC_FLOAT64
@inline _erfc_coefficients(::Type{Float32}) = _ERFC_FLOAT32

@inline function _erfc_large(x::R) where {R <: Union{Float32, Float64}}
    t = inv(x)
    c = _erfc_coefficients(R)
    mid = _horner4(c.mid, t - convert(R, _ERFC_CENTER))
    tail = _horner4(c.tail, t * t)
    return _gauss(x) * (t * ifelse(x < _ERFC_SPLIT, mid, tail)) * inv(sqrt(convert(R, π)))
end
@inline _erfc_large(x) = _erfc_large_cf(x)

# erf(x) = 1 − erfc(x) for x ≥ 5/3, where erfc ≤ 0.017 so that the difference loses nothing. A series
# has the derivatives (2/√π)·(−1)^(k−1)·H_(k−1)(x₀)·exp(−x₀²) of order k ≥ 1 (Hermite polynomials).
@inline _erf_large(x::Real) = 1 - _erfc_large(x)

# The coefficients u_0 … u_(K−1) of exp(−2x₀h − h²) = Σ u_k h^k, from (k + 1)u_(k+1) = −2x₀u_k − 2u_(k−1).
@generated function _erf_gauss_coefficients(x0, ::Val{K}) where {K}
    body = Any[:(u0 = one(x0))]
    for k in 1:(K - 1)
        prev = k == 1 ? :(zero(x0)) : Symbol(:u, k - 2)
        push!(body, :($(Symbol(:u, k)) = -2 * (x0 * $(Symbol(:u, k - 1)) + $prev) / convert(typeof(x0), $k)))
    end
    push!(body, Expr(:tuple, (Symbol(:u, k) for k in 0:(K - 1))...))
    return Expr(:block, body...)
end

# erf(x₀ + h) = erf(x₀) + (2/√π)·exp(−x₀²)·Σ u_k h^(k+1)/(k + 1).
@inline function _erf_large(x::Taylor{N, K, M, T}) where {N, K, M, T}
    x0 = value(x)
    c = 2 * _gauss(x0) / sqrt(convert(T, π))
    u = _erf_gauss_coefficients(x0, Val(K))
    d = (1 - _erfc_large(x0), map((uk, k) -> c * uk / k, u, ntuple(i -> convert(T, i), Val(K)))...)
    return compose(x, d, one(T))
end

# F of (E2) and (E3) at x = k_Fσ/ω, a number or a series: the closed form
#     F = 1 − (4/(3x))·[√π·erf(x) − 3/(2x) + 1/(2x³) + (1/x − 1/(2x³))·exp(−x²)]
# for x > 5/3 and the series Σ d_j x^(2j) after it. The branch not taken is evaluated at a point
# where it is finite, and its value discarded.
@inline function _attenuation(x)
    big, closed, _, y, s = _attenuation_forms(x)
    return ifelse(big, closed, y * s)
end
# F(x)/x², which goes to d_1 at small x.
@inline function _attenuation_over_square(x)
    big, closed, ix, _, s = _attenuation_forms(x)
    return ifelse(big, closed * (ix * ix), s)
end
# Whether x is above the switch, the closed form and 1/x there, and x² and the sum Σ d_j x^(2j − 2) below it.
@inline function _attenuation_forms(x)
    R = typeof(value(x))
    big = value(x) > _attenuation_switch(R)
    xe = _raise(x, _attenuation_switch(R))
    ix = inv(xe)
    ix3 = ix * ix * ix
    half = inv(convert(R, 2))
    bracket = sqrt(convert(R, π)) * _erf_large(xe) - convert(R, 3) / 2 * ix + half * ix3 + (ix - half * ix3) * _gauss_series(xe)
    closed = 1 - (convert(R, 4) / 3) * ix * bracket
    y = ifelse(big, zero(x), x) * ifelse(big, zero(x), x)
    return big, closed, ix, y, _attenuation_sum(_attenuation_d, _attenuation_coefficient, y, R)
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
@strict_function signatures = _ATTENUATION_SIGNATURES.x _attenuation_over_square
@strict_function signatures = _ATTENUATION_SIGNATURES.x _attenuation_forms
@strict_function signatures = _ATTENUATION_SIGNATURES.x _erf_large
@strict_function signatures = _ATTENUATION_SIGNATURES.x _gauss_series
@strict_function signatures = [(Type{Float64},), (Type{Float32},)] _attenuation_d
