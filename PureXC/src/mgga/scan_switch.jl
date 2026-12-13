# The SCAN switching function, the cutoff of its tails and the series helpers shared by
# `mgga/mgga_x_scan.md` (E5) and rules 6–9 and `mgga/mgga_c_scan.md` (E2) and rule 9.

# The cutoff X of the switching function and of the exponential tails, in the value type R: 200, and
# 85 in Float32, where exp(−x) leaves the domain |x| ≤ 85 of `fast_exp` (the specs' "Float32"
# paragraphs).
@inline _scan_cutoff(::Type{R}) where {R} = convert(R, 200)
@inline _scan_cutoff(::Type{Float32}) = 85.0f0

# f(α) = exp(−c₁α/(1 − α)) for α < 1 and −d·exp(−c₂/(α − 1)) for α > 1, written as s·exp(−q) with
# q ≥ 0, and f = 0 with every derivative zero where q > X and at α = 1. The cut is decided on the
# value q₀ of q, cut = !(q₀ ≤ X), which holds at α = 1 (q₀ = Inf) and for a NaN. One series division
# and one exponential serve both branches: where cut holds the denominator is 1 and the exponent 0,
# so that no lane divides by zero or passes `fast_exp` an argument outside its domain.
@inline function _scan_switch(α, c1, c2, d, X)
    a0 = value(α)
    left = a0 < 1
    q0 = ifelse(left, value(c1) * a0 / (1 - a0), value(c2) / (a0 - 1))
    cut = !(q0 <= X)
    o = one(α)
    num = ifelse(left, c1 * α, c2 + zero(α))
    den = ifelse(cut, o, ifelse(left, o - α, α - o))
    q = num / den
    e = fast_exp(-ifelse(cut, zero(q), q))
    s = ifelse(left, one(d), -d)
    return ifelse(cut, zero(s * e), s * e)
end

# (f, 1 − f) with f of `_scan_switch` at α = t/u (u > 0), whose value α₀ is given, each without
# cancellation: one expm1 of −q gives m = e − 1, so that f = s·e and 1 − f = −m for α < 1,
# 1 + d·e for α > 1, and 1 where the cut (decided on α₀) holds; e is 1 + m with the value exp(−q₀)
# of one scalar exponential, since 1 + m rounds to 0 for q₀ above about 37. Near α = 0, where f is
# near 1, 1 − f formed from f would carry the rounding of f relative to 1. q is c₁t/(u − t) or
# c₂u/(t − u): where α behaves as a negative power of the density (u ∝ n^(5/3)), the series of
# 1/(α − 1) formed from α loses many digits in its mixed coefficients, and these forms divide by no
# such series.
@inline function _scan_switch_pair(t, u, a0, c1, c2, d, X)
    # One series type for both, so that each `ifelse` below picks between values of one type.
    t, u = promote(t, u)
    left = a0 < 1
    q0 = ifelse(left, value(c1) * a0 / (1 - a0), value(c2) / (a0 - 1))
    cut = !(q0 <= X)
    num = ifelse(left, c1 * t, c2 * u)
    den = ifelse(cut, u, ifelse(left, u - t, t - u))
    q = num / den
    qc = ifelse(cut, zero(q), q)
    m = fast_expm1(-qc)
    e = _scan_value_as(1 + m, fast_exp(-value(qc)))
    s = ifelse(left, one(d), -d)
    f = s * e
    g = ifelse(left, -m, 1 + d * e)
    return ifelse(cut, zero(f), f), ifelse(cut, zero(g) + 1, g)
end

# Series helpers of the SCAN functionals.

# A series x whose value is replaced by v: the value of a quantity formed by fewer roundings than
# its series' constant term. A plain number is v itself.
@inline _scan_value_as(x::Taylor, v) = _with_value(x, v)
@inline _scan_value_as(x::Real, v) = convert(typeof(x), v)

@inline _scan_order(::Taylor{N, K}) where {N, K} = K
@inline _scan_order(::Real) = 0

# The cube root c of a value and y = 1/c: at order ≤ 1 c from two steps of the inverse-root
# iteration and y by one division, at order 2 and above both from one cube-root pair.
@inline _scan_cbrt(x::Base.IEEEFloat, ::Val{K}) where {K} =
    K <= 1 ? (c = fast_cbrt_twostep(x); (c, inv(c))) : fast_cbrt_pair(x)
@inline _scan_cbrt(x::Real, ::Val) = fast_cbrt_pair(x)

# x^p of a series x as one composition: the coefficients v·C(p, k), v = x₀^p given, in the increment
# (x − x₀)·ix with ix = 1/x₀ given, so that no series division is formed. A plain number gives v.
@inline function _scan_power(x::Taylor{N, K}, p, v::R, ix::R) where {N, K, R}
    d = ntuple(Val(K + 1)) do k
        b = one(R)
        for j in 0:(k - 2)
            b *= (convert(R, p) - j) / (j + 1)
        end
        v * b
    end
    return compose(x, d, ix)
end
@inline _scan_power(x::Real, p, v, ix) = v

# g(x) of a univariate function g: g evaluated on a univariate series at the value of x and composed
# into the variables of x once, so that each operation of g costs a univariate series.
@inline function _scan_through(g::F, x::Taylor{N, K, M, T}) where {F, N, K, M, T}
    u = variable(Val(1), Val(K), Val(1), value(x), one(T))
    return compose(x, g(u).c, one(T))
end
@inline _scan_through(g::F, x::Real) where {F} = g(x)
