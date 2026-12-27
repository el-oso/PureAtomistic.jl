# Vosko–Wilk–Nusair correlation of the uniform electron gas, from the specs `lda/lda_c_vwn.md` and
# `lda/lda_c_vwn_rpa.md`. Equation labels (E1)–(E5) are those of the specs; (E1) and (E3) are the
# same in both.

"""
    VWNCorrelation{T}(sets, fz20, thresholds)

Vosko–Wilk–Nusair correlation (VWN5) in the number type `T`. `sets` holds the three parameter sets
of the Padé fit G of (E1), for ε_c^P(r_s), ε_c^F(r_s) and the spin stiffness α_c(r_s) in that order,
each as `(A, x₀, b, c, Q, b·x₀/X(x₀))` with Q = (4c − b²)^(1/2) and X(t) = t² + b t + c. `fz20` is
f''(0) and `thresholds` gives the density threshold and the spin-polarization threshold. Built by
[`lda_c_vwn`](@ref).
"""
struct VWNCorrelation{T} <: AbstractLDA{T}
    sets::NTuple{3, NTuple{6, T}}
    fz20::T
    thresholds::Thresholds{T}
end

"""
    VWNRPACorrelation{T}(sets, thresholds)

The Vosko–Wilk–Nusair fit of the RPA correlation (`VWN5_RPA`) in the number type `T`. `sets` holds the
two parameter sets of the Padé fit G of (E1), for `ε_RPA^P(r_s)` and `ε_RPA^F(r_s)`, in the layout of
[`VWNCorrelation`](@ref); the spin interpolation has no spin stiffness. In `Float32` and `Float64`
each set must have Q/b ≤ eps(Float64)^(1/16) ≈ 0.105, as the printed sets do; otherwise it throws
an `ArgumentError`. Built by [`lda_c_vwn_rpa`](@ref PureXC.lda_c_vwn_rpa).
"""
struct VWNRPACorrelation{T} <: AbstractLDA{T}
    sets::NTuple{2, NTuple{6, T}}
    thresholds::Thresholds{T}
    function VWNRPACorrelation{T}(sets, thresholds) where {T}
        f = new{T}(sets, thresholds)
        _check_rpa_sets(f)
        return f
    end
end

# In Float32 and Float64, G of the RPA sets takes g(y) of `_vwn_G_value` from its series alone
# (`_vwn_y_series`), which needs y = Q/(2x + b) ≤ Q/b at most `_vwn_series_cut` of the evaluation
# type for every x ≥ 0. Q/b is 0.0034 for P_RPA and 0.058 for F_RPA, below the Float64 cut, the
# smaller of the two.
_check_rpa_sets(f::VWNRPACorrelation) = nothing
function _check_rpa_sets(f::VWNRPACorrelation{T}) where {T <: Union{Float32, Float64}}
    cut = _vwn_series_cut(Float64)
    for s in f.sets
        s[5] <= cut * s[3] ||
            throw(ArgumentError(lazy"xc: VWNRPACorrelation{$T} needs Q ≤ $cut·b in each parameter set, got Q = $(s[5]) and b = $(s[3])"))
    end
    return nothing
end

# `Val(true)` where G of the RPA sets is evaluated in R with g(y) from its series alone.
@inline _vwn_y_series(::VWNRPACorrelation{T}, ::Type{R}) where {T, R} = Val(T <: Union{Float32, Float64} && R <: Union{Float32, Float64})

kind(::VWNCorrelation) = :correlation
kind(::VWNRPACorrelation) = :correlation

_with_number_type(f::VWNCorrelation, ::Type{S}) where {S} = VWNCorrelation{S}(
    map(p -> map(x -> convert(S, x), p), f.sets), convert(S, f.fz20), _thresholds_in(S, f.thresholds)
)
_with_number_type(f::VWNRPACorrelation, ::Type{S}) where {S} =
    VWNRPACorrelation{S}(map(p -> map(x -> convert(S, x), p), f.sets), _thresholds_in(S, f.thresholds))
# `lda_c_vwn` and `lda_c_vwn_rpa` built in S where `f` holds their parameters (`_widened`).
@inline function _widened(f::VWNCorrelation, ::Type{S}) where {S}
    d = lda_c_vwn(_number_type(f))
    (f.sets, f.fz20) === (d.sets, d.fz20) || return _with_number_type(f, S)
    w = lda_c_vwn(S)
    return VWNCorrelation{S}(w.sets, w.fz20, _thresholds_in(S, f.thresholds))
end
@inline function _widened(f::VWNRPACorrelation, ::Type{S}) where {S}
    f.sets === lda_c_vwn_rpa(_number_type(f)).sets || return _with_number_type(f, S)
    return VWNRPACorrelation{S}(lda_c_vwn_rpa(S).sets, _thresholds_in(S, f.thresholds))
end

# Measured per entry with `test/scans/point_float32_order.jl`: in pure Float32 every entry of orders
# 0 to 2 stays within its bound over the splits of `_lda_density_max` (at most 0.41 of it). At order
# 3 an entry has a bound above 1/eps(Float32), so no correct bit: v3rho3_αββ at (1.1920929f-7,
# 6.703631f-12), where ε_F − ε_P of (E4) (κ_Δ 4.8) and the (n, ζ) chain rule (κ_nζ 1.9e5) give the
# bound 2.9e7 eps(Float32) (measured error 1.4e5). Orders from 3 are evaluated in Float64.
_float32_max_order(::Type{<:VWNCorrelation}) = 2

# Measured per entry with `test/scans/point_float32_order.jl`: in pure Float32 every entry of orders
# 0 to 2 stays within its bound over the splits of `_lda_density_max` (at most 0.41 of it; the
# largest bound, 5.2e6 eps(Float32), is v2rho2_ββ at (5.9604645f-8, 5.9604646f-9), where ε_F − ε_P of
# (E4) nearly vanishes, κ_Δ 42 and κ_nζ 5125). At order 3 an entry has a bound above
# 1/eps(Float32), so no correct bit: v3rho3_αββ at (0.0009765625f0, 5.4916145f-5) (κ_Δ 6.5, κ_nζ
# 4.3e5) has the bound 9.0e7 eps(Float32) (measured error 2.0e5). Orders from 3 are evaluated in
# Float64.
_float32_max_order(::Type{<:VWNRPACorrelation}) = 2

# The parameter sets P, F, α of `lda_c_vwn` and P_RPA, F_RPA of `lda_c_vwn_rpa` (spec section 5 of
# each): A, x₀, b, c as printed in [VWN], A halved to hartree, and A of set α the exact −1/(6π²),
# with Q and b·x₀/X(x₀) formed from them. Everything is in 256-bit BigFloat, the precision at load,
# from the decimals themselves: Q² = 4c − b² of set P_RPA is 0.002016, a difference of two numbers
# near 171, and formed from the Float64 values of b and c it loses 1.3e-11 relative.
const _VWN_BIG = let
    decimals = (
        (big"0.0310907", big"-0.10498", big"3.72744", big"12.9352"),
        (big"0.01554535", big"-0.32500", big"7.06042", big"18.0578"),
        (-1 / (6 * big(π)^2), big"-0.00475840", big"1.13107", big"13.0045"),
        (big"0.0310907", big"-0.409286", big"13.0720", big"42.7198"),
        (big"0.01554535", big"-0.743294", big"20.1231", big"101.578"),
    )
    sets = NTuple{6, BigFloat}[]
    for (A, x₀, b, c) in decimals
        push!(sets, (A, x₀, b, c, sqrt(4c - b^2), b * x₀ / (x₀^2 + b * x₀ + c)))
    end
    Tuple(sets)
end

# The sets rounded once to Float64 and to Float32 at load, so that building the functional in these
# types converts no BigFloat.
const _VWN_FLOAT64, _VWN_FLOAT32 = let
    s64, s32 = NTuple{6, Float64}[], NTuple{6, Float32}[]
    for s in _VWN_BIG
        push!(s64, (Float64(s[1]), Float64(s[2]), Float64(s[3]), Float64(s[4]), Float64(s[5]), Float64(s[6])))
        push!(s32, (Float32(s[1]), Float32(s[2]), Float32(s[3]), Float32(s[4]), Float32(s[5]), Float32(s[6])))
    end
    Tuple(s64), Tuple(s32)
end

@inline _vwn_sets(::Type{T}) where {T} = map(s -> map(x -> convert(T, x), s), _VWN_BIG)
@inline _vwn_sets(::Type{Float64}) = _VWN_FLOAT64
@inline _vwn_sets(::Type{Float32}) = _VWN_FLOAT32

# The thresholds of both specs; an LDA has no σ threshold.
_vwn_thresholds(::Type{T}) where {T} = default_thresholds(T, 1.0e-15, 0.0, 2.220446049250313e-16)

"""
    lda_c_vwn(T = Float64)

Vosko–Wilk–Nusair correlation, Libxc's `lda_c_vwn` (VWN5): the Ceperley–Alder fits of [VWN] for
ε_c^P and ε_c^F, its fit of the spin stiffness α_c, and the exact f''(0) = 4/(9(2^(1/3) − 1)),
with the default thresholds, in the number type `T`.
"""
function lda_c_vwn(::Type{T} = Float64) where {T}
    s = _vwn_sets(T)
    return VWNCorrelation{T}((s[1], s[2], s[3]), _fz20_exact(T), _vwn_thresholds(T))
end

"""
    lda_c_vwn_rpa(T = Float64)

The Vosko–Wilk–Nusair fit of the RPA correlation, Libxc's `lda_c_vwn_rpa` (VWN5_RPA), the LDA
correlation of B3LYP: the fits of [VWN] to its RPA energies for ε_RPA^P and ε_RPA^F, interpolated
in ζ by f(ζ) alone, with the default thresholds, in the number type `T`.
"""
function lda_c_vwn_rpa(::Type{T} = Float64) where {T}
    s = _vwn_sets(T)
    return VWNRPACorrelation{T}((s[4], s[5]), _vwn_thresholds(T))
end

"""
    _vwn_G(x, set, ys = Val(false))

G(x; A, x₀, b, c) of (E1), [VWN] Eq. [4.4], at x = r_s^(1/2) > 0, with `set` = `(A, x₀, b, c, Q,
b·x₀/X(x₀))`, for a `Real` or a `Taylor` x. For a `Taylor` it is `compose(x, d, 1)` with d₀ = G(x₀)
(`_vwn_G_value`) at x₀ = value(x) and dₖ = G⁽ᵏ⁾(x₀)/k! from the derivative of (E1),

    G′(x) = (2A/X(x))·(c/x − b x₀/(x − x₀)),

whose two terms have one sign for x > 0 (x₀ < 0 in every set), expanded at x₀ in a univariate
series of order K − 1 (`_vwn_G_coefficients`). With `ys` = `Val(true)` the term g(y) of
`_vwn_G_value` is its series alone, for sets with Q/b at most `_vwn_series_cut` (`_vwn_y_series`).
"""
@inline _vwn_G(x::Real, set, ys::Val = Val(false)) = _vwn_G_value(x, set, ys)
@inline _vwn_G(x::Taylor{N, K, M, T}, set, ys::Val = Val(false)) where {N, K, M, T} =
    compose(x, _vwn_G_coefficients(value(x), set, Val(K), ys), one(T))

@inline function _vwn_G_coefficients(x::T, set, ::Val{K}, ys::Val) where {T, K}
    g = _vwn_G_value(x, set, ys)
    K == 0 && return (g,)
    A, x₀, b, c = set[1], set[2], set[3], set[4]
    t = variable(Val(1), Val(K - 1), Val(1), x, one(T))
    r = (c * inv(t) - b * x₀ * inv(t - x₀)) * inv(t * (t + b) + c)
    return (g, ntuple(k -> 2A * coefficient(r, (k - 1,)) / k, Val(K))...)
end

# G(x) of (E1) at a scalar x > 0. With β = b + 2x₀, D = (x − x₀)², y = Q/(2x + b),
# p = (b x + c)/(x² + X(x)) and q = (β x + c − x₀²)/(X(x) + D), (E1) is
#     ln[x²/X(x)] = −2 atanh(p),   ln[D/X(x)] = −2 atanh(q),   atan(y) = y − g(y),
# and its parts linear in p, q and y combine into rational terms:
#     G/A = −4c x/((x² + X)(2x + b)) + 4b x₀(x − x₀)/((X + D)(2x + b))
#           − 2h(p) + 2r₀ h(q) − 2(b − r₀β)/Q·g(y),
# with h(p) = atanh(p) − p and g(y) = y − atan(y). In every set x₀ < 0 < β, c > x₀² and r₀ < 0, so
# p, q and y are positive and the five terms have one sign. As printed, (E1) at large x is a
# remainder of order 1/x² of terms −b/x and +b/x, whose rounding relative to G grows like x·eps.
# h(p), h(q) and g(y) come from `_vwn_hp`, `_vwn_hq` and `_vwn_gy`: in Float32 and Float64 from the
# addition theorems of atanh and atan (`_vwn_h`), in other types from series and logarithms formed
# from x, not from p and q, which lose their distance from 1 as p, q → 1 at small x.
@inline function _vwn_G_value(x, (A, x₀, b, c, Q, r₀), ::Val{Y}) where {Y}
    β = b + 2x₀
    X = x * (x + b) + c
    d = x - x₀
    u = inv(x * x + X)
    v = inv(X + d * d)
    w = inv(2x + b)
    np = b * x + c
    nq = β * x + (c - x₀ * x₀)
    p = np * u
    q = nq * v
    y = Q * w
    hp = _vwn_hp(x, X, np, p)
    hq = _vwn_hq(X, d, nq, q)
    gy = Y ? _atan_deficit(y) : _vwn_gy(y)
    rational = (-4c * x * u + (4b * x₀ * d) * v) * w
    return A * (rational - 2hp + 2r₀ * hq - 2(b - r₀ * β) / Q * gy)
end

# h(q) or g(y) of `_vwn_G_value`: at an argument z at most `_vwn_series_cut`, the odd series
# `series`; above it the difference itself, `direct`. Both are formed and one is selected, so that
# the point loop of the array layer has no branch. Where z ≤ cut, so for p, q and y at large x, the
# direct difference would cancel: atanh(z) and z agree to about z²/3, as do z and atan(z).
@inline _vwn_select(z, series, direct) = ifelse(z <= _vwn_series_cut(typeof(z)), series, direct)

# The number of terms M of the odd series z³·Σₖ aₖ z²ᵏ of `_atanh_excess` and `_atan_deficit`, and
# the argument at or below which `_vwn_G_value` uses them, eps(T)^(1/(2M)): there the first omitted
# term is at most eps(T)·z³/(2M + 3), below eps(T)/2 of the sum. Above it the direct difference
# loses up to (atanh(z) + z)/h(z) or (z + atan(z))/g(z) relative to h or g, about 6/cut² (543 in
# Float64, 44 in Float32); the error of G this causes is measured by `test/scans/vwn_g_forms.jl`.
const _VWN_SERIES_TERMS = 8
@inline _vwn_series_cut(::Type{T}) where {T} = eps(T)^inv(T(2 * _VWN_SERIES_TERMS))
@inline _vwn_series_cut(::Type{Float64}) = 0.10511205190671431
@inline _vwn_series_cut(::Type{Float32}) = 0.36920655f0

# h(p) of `_vwn_G_value` at p = n/(x² + X) with n = X − x² = b x + c > 0, in number types other than
# Float32 and Float64. At p at most the series
# cut it is the series; above it, where the direct difference loses up to 543 eps of h in Float64,
# atanh is halved three times. With t₀ = p and tₖ = tanh(atanh(p)/2ᵏ), p = 2t/(1 + t²) gives
#     h(tₖ₋₁) = 2h(tₖ) + tₖ₋₁·tₖ²,
# so h(p) = t₀t₁² + 2t₁t₂² + 4t₂t₃² + 8h(t₃), a sum of positive terms with h(t₃) from the series,
# which needs t₃ at most the cut, that is p ≤ tanh(8 atanh(cut)) (0.6878 in Float64). Each tₖ is
# formed from x, not from p: tₖ = (aₖ − bₖ)/(aₖ + bₖ) with aₖ = X^(1/2ᵏ), bₖ = (x²)^(1/2ᵏ), and
# aₖ − bₖ = (aₖ₋₁ − bₖ₋₁)/(aₖ + bₖ), a₀ − b₀ = n, so no difference is taken. The rounding of the
# chain leaves h within about 8 eps of itself at every p (root mean square 2 eps), while the error
# of the direct difference falls with p, to the same largest error and root mean square as the
# chain for p in [0.7, 0.8) (measured on 20001 values of x per parameter set, Float64). Above
# p = `_VWN_HALVED_MAX` (small x) h is the direct difference, the same p in every type.
@inline function _vwn_hp(x, X, n, p)
    cut = _vwn_series_cut(typeof(p))
    m, t3 = _vwn_halvings(x, X, n, p)
    small = p <= cut
    s = _atanh_excess(ifelse(small, p, t3))
    direct = fast_log1p(n / (x * x)) / 2 - p
    return ifelse(small, s, ifelse((t3 <= cut) & (p <= _VWN_HALVED_MAX), m + 8s, direct))
end
const _VWN_HALVED_MAX = 0.68

# h(q) of `_vwn_G_value` at q = nq/(X + D), D = d², from its series or the direct difference, in number
# types other than Float32 and Float64.
@inline _vwn_hq(X, d, nq, q) = _vwn_select(q, _atanh_excess(q), -fast_log1p(-nq / X) / 2 - q)

# h(p) and h(q) in Float32 and Float64, from one kernel `_vwn_h`. Both arguments have the form
# z = n/(n + 2m) with n, m > 0 formed from x without differences: n = b x + c and m = x² for p,
# n = β x + c − x₀² and m = D for q, and in both n + m = X, so r = (1 + z)/(1 − z) = X/m.
@inline _vwn_hp(x::T, X::T, n::T, p::T) where {T <: Union{Float32, Float64}} = _vwn_h(p, n, x * x, X)
@inline _vwn_hq(X::T, d::T, nq::T, q::T) where {T <: Union{Float32, Float64}} = _vwn_h(q, nq, d * d, X)

# h(z) = atanh(z) − z at z = n/(n + 2m), X = n + m. With a = (K − 1)/(K + 1) = tanh(e·ln2/2) for
# K = 2ᵉ and t = (z − a)/(1 − a z) = (n − (K − 1)m)/(n + (K + 1)m), the addition theorem of atanh
# gives
#     h(z) = h(a) + a·z·t + h(t),
# with h(t) = t³·P(t²) (`_vwn_h_poly`). The integer e is log₂(X/m) rounded, read from the bits of X
# and m (their difference is log₂(X/m) to within 0.087), so ½·ln(X/m) − e·ln2/2 = atanh(t) is at
# most 0.586·ln2/2 in magnitude and |t| ≤ 0.2. For e ≤ 1 the kernel takes K = 1, so a = 0 and t = z,
# with z ≤ 1/2: at e = 1 h(a) would exceed h(z) by up to 13 times, and the difference would carry
# that factor on the rounding of its terms. h(a) is rounded once from its exact value for e = 2, 3, 4
# (`_vwn_h_at`); from e = 5 the difference e·ln2/2 − a is at least 1/2.2 of e·ln2/2. Every K is a
# normal number: e is at most about 262 in Float64 and 39 in Float32, at the smallest x of the
# domain (`_lda_density_max`).
@inline function _vwn_h(z::T, n::T, m::T, X::T) where {T <: Union{Float32, Float64}}
    I = _vwn_int(T)
    p = Base.significand_bits(T)
    e = (reinterpret(I, X) - reinterpret(I, m) + (one(I) << (p - 1))) >> p
    e = ifelse(e <= 1, zero(I), e)
    K = reinterpret(T, (e + I(Base.exponent_bias(T))) << p)
    kp, km = K + one(T), K - one(T)
    t = fma(-km, m, n) / fma(kp, m, n)
    a = km / kp
    return _vwn_h_at(e, a, T) + z * (a * t) + t * (t * t) * _vwn_h_poly(t * t)
end
_vwn_int(::Type{Float64}) = Int64
_vwn_int(::Type{Float32}) = Int32

# h(a) = e·ln2/2 − a at a = (2ᵉ − 1)/(2ᵉ + 1): rounded once from 256-bit values for e = 2, 3, 4;
# otherwise from ln2/2 in two parts (zero at e = 0, where a = 0). The block defines no function: a
# function defined in it records no coverage count.
const _VWN_H_AT = let
    h = BigFloat[]
    for e in 2:4
        push!(h, e * log(big(2)) / 2 - (big(2)^e - 1) / (big(2)^e + 1))
    end
    l = log(big(2)) / 2
    (Float64.((h[1], h[2], h[3], l, l - Float64(l))), Float32.((h[1], h[2], h[3], l, l - Float32(l))))
end
@inline function _vwn_h_at(e, a, ::Type{T}) where {T}
    h2, h3, h4, hi, lo = _VWN_H_AT[T === Float64 ? 1 : 2]
    E = T(e)
    return ifelse(e == 2, h2, ifelse(e == 3, h3, ifelse(e == 4, h4, (fma(E, hi, -a) + E * lo))))
end

# t₃ and m = h(p) − 8h(t₃) = t₀t₁² + 2t₁t₂² + 4t₂t₃² of `_vwn_hp`.
@inline function _vwn_halvings(x, X, n, p)
    a1 = fast_sqrt(X)
    i1 = inv(a1 + x)
    d1 = n * i1
    t1 = d1 * i1
    a2, b2 = fast_sqrt(a1), fast_sqrt(x)
    i2 = inv(a2 + b2)
    d2 = d1 * i2
    t2 = d2 * i2
    i3 = inv(fast_sqrt(a2) + fast_sqrt(b2))
    t3 = d2 * i3 * i3
    return p * (t1 * t1) + 2 * (t1 * (t2 * t2) + 2 * (t2 * (t3 * t3))), t3
end

# h(p) = atanh(p) − p and g(y) = y − atan(y) by their odd series, p³·Σₖ p²ᵏ/(2k + 3) and
# y³·Σₖ (−1)ᵏ y²ᵏ/(2k + 3), k < M, each by Horner's rule.
@inline _atanh_excess(p) = p * (p * p) * _vwn_odd_series(p * p, 1)
@inline _atan_deficit(y) = y * (y * y) * _vwn_odd_series(y * y, -1)
@inline function _vwn_odd_series(z::T, s::Int) where {T}
    a = zero(T)
    for k in (_VWN_SERIES_TERMS - 1):-1:0
        a = a * z + (isodd(k) ? s : 1) / T(2k + 3)
    end
    return a
end

# (E2) and (E4) of `lda/lda_c_vwn.md`: ε_c^P + α_c f(ζ)/f''(0) (1 − ζ⁴) + (ε_c^F − ε_c^P) f(ζ) ζ⁴, the
# division-free form of [VWN] Eq. [3.2] with β of Eq. [4.8]; set α fits α_c itself.
@inline _eps_c(f::VWNCorrelation, rs) = _vwn_G(fast_sqrt(rs), f.sets[1])

@inline function _eps_c(f::VWNCorrelation, rs, ζ, up, um, εζ)
    R = promote_type(typeof(value(rs)), typeof(value(ζ)))
    ζ = _in_value_type(R, ζ)
    up, um = convert(R, up), convert(R, um)
    x = fast_sqrt(rs)
    εP = _vwn_G(x, f.sets[1])
    εF = _vwn_G(x, f.sets[2])
    αc = _vwn_G(x, f.sets[3])
    # `_xpow43`: the point loops at orders 0 and 1 are faster with it, and the energy has the same bits at both.
    fz = _zeta_f(ζ, up, um, convert(R, εζ), _xpow43)
    ζ2 = ζ * ζ
    return εP + αc * fz / f.fz20 * _one_minus_zeta4(ζ, ζ2, up, um) + (εF - εP) * fz * (ζ2 * ζ2)
end

# G(x) − G(y) of (E1) with `dxy` = x − y and `lnx` = 2·log(x/y) given: its three logarithms and its arc tangent as those of
# ratios and of a difference of arguments, so that nothing of the size of G is subtracted.
@inline function _vwn_G_difference(x, y, dxy, lnx, (A, x₀, b, c, Q, r₀))
    X = fast_log1p(dxy * (x + y + b) * inv(y * (y + b) + c))
    v, w = inv(2x + b), inv(2y + b)
    # Grouped: a product of four arguments is a call of `Base.afoldl`, which is not inlined for series and keeps the point loop scalar.
    t = fast_atan((-2Q * dxy) * (v * w) * inv(1 + (Q * v) * (Q * w)))
    return A * (lnx - X + 2b / Q * t - r₀ * (2 * fast_log1p(dxy * inv(y - x₀)) - X + 2 * (b + 2x₀) / Q * t))
end

# The energy per particle of the fully polarized gas of density n.
@inline _ueg_g1(f::VWNCorrelation, n) = _vwn_G(fast_sqrt(_seitz_radius(n)), f.sets[2])

# n ε_c(r_s, ζ) − n_α ε_c^F(r_s(n_α)) − n_β ε_c^F(r_s(n_β)) without the cancellation of that difference near full polarization,
# from the energies per particle `ga` and `gb` of the channels, both positive. With m the larger channel, o the smaller,
# u = 2n_o/n and l = log(n_m/n) it is n·D + n_o·[ε_c^F(r_s(n_m)) − ε_c^F(r_s(n_o))], where
#     D = ε_c(r_s, ζ) − ε_c^F(r_s(n_m)) = [ε_c^F(r_s) − ε_c^F(r_s(n_m))] + (ε_c^P − ε_c^F)(1 − f ζ⁴) + α_c f (1 − ζ⁴)/f''(0),
# with 1 − f and 1 − ζ⁴ from u as in `_pw92_major_difference`.
@inline function _ueg_opposite(f::VWNCorrelation, na, nb, εζ, ga, gb)
    z = zero(na + nb)
    a, b = na + z, nb + z
    R = typeof(value(z))
    alarger = value(a) >= value(b)
    nm, no = ifelse(alarger, a, b), ifelse(alarger, b, a)
    gm, go = ifelse(alarger, ga + z, gb + z), ifelse(alarger, gb + z, ga + z)
    n = nm + no
    u = 2 * no / n
    l = fast_log1p(u * -inv(convert(R, 2)))
    x, xm = fast_sqrt(_seitz_radius(n)), fast_sqrt(_seitz_radius(nm))
    εP, αc = _vwn_G(x, f.sets[1]), _vwn_G(x, f.sets[3])
    # r_s = r_s(n_m)·(1 + w).
    w = fast_expm1(l * inv(convert(R, 3)))
    dF = _vwn_G_difference(x, xm, (xm * xm) * w * inv(x + xm), l * inv(convert(R, 3)), f.sets[2])
    εF = gm + dF
    c43 = _pw92_c43(R)
    omf = (-c43 * (w * (2 + w)) * (1 + (1 + w)^2) - _zeta_pow43(u, convert(R, εζ))) * inv(c43 - 2)
    fz, ζ = 1 - omf, 1 - u
    omz4 = (u * (2 - u)) * (1 + ζ * ζ)
    return n * (dF + (εP - εF) * (omf + fz * omz4) + (αc * fz) * omz4 * inv(f.fz20)) + no * (gm - go)
end

# (E2) and (E4) of `lda/lda_c_vwn_rpa.md`: ε_RPA^P + (ε_RPA^F − ε_RPA^P) f(ζ), [VWN] Eq. [3.1] in
# Eq. [2.4].
@inline _eps_c(f::VWNRPACorrelation, rs) = _vwn_G(fast_sqrt(rs), f.sets[1], _vwn_y_series(f, typeof(value(rs))))

@inline function _eps_c(f::VWNRPACorrelation, rs, ζ, up, um, εζ)
    R = promote_type(typeof(value(rs)), typeof(value(ζ)))
    ζ = _in_value_type(R, ζ)
    x = fast_sqrt(rs)
    ys = _vwn_y_series(f, R)
    εP = _vwn_G(x, f.sets[1], ys)
    εF = _vwn_G(x, f.sets[2], ys)
    return εP + (εF - εP) * _zeta_f(ζ, convert(R, up), convert(R, um), convert(R, εζ), _xpow43)
end

# h(t)/t³ = Σₖ w^k/(2k + 3), w = t², for `_vwn_h`: the minimax polynomial P on w ∈ [0, 1/4]
# relative to the sum (`test/scans/vwn_poly_coefficients.jl`), its coefficients (w⁰ first) rounded
# to the type, evaluated by Horner's rule with fused multiply-adds. Largest relative error of the
# rounded polynomial: 0.25 eps (Float64, 14 coefficients) and 0.26 eps (Float32, 7); of t³·P(t²)
# evaluated in the type for t ≤ 1/2, against atanh(t) − t: 1.6 and 1.7 eps.
const _VWN_H_COEFFS64 = (
    0.3333333333333333, 0.20000000000000906, 0.14285714285480958, 0.11111111134750959,
    0.09090907844101767, 0.07692346964757973, 0.06665868360722553, 0.05893311223681473,
    0.051590691764064445, 0.054512949837895085, 0.011943473172689746, 0.13641611406007373,
    -0.14567359271459665, 0.21170247614912188,
)
const _VWN_H_COEFFS32 = (
    0.33333334f0, 0.19999959f0, 0.14288354f0, 0.11049663f0, 0.097610354f0, 0.040590208f0, 0.1567293f0,
)
@inline _vwn_horner(w, c::Tuple{Any}) = c[1]
@inline _vwn_horner(w, c::Tuple) = fma(w, _vwn_horner(w, Base.tail(c)), c[1])
@inline _vwn_h_poly(w::Float64) = _vwn_horner(w, _VWN_H_COEFFS64)
@inline _vwn_h_poly(w::Float32) = _vwn_horner(w, _VWN_H_COEFFS32)

# g(y) of `_vwn_G_value` at y ≥ 0, from its series or the direct difference, in number types other
# than Float32 and Float64.
@inline _vwn_gy(y) = _vwn_select(y, _atan_deficit(y), y - fast_atan(y))

# g(y) = y − atan(y) in Float32 and Float64. With a center a and t = (y − a)/(1 + a y), the addition
# theorem of atan gives
#     g(y) = g(a) + a·y·t + g(t),
# with g(t) = t³·P(t²) (`_vwn_g_poly`). The centers are a = 0 for atan(y) < 0.405 and a = tan(c) for
# c = 0.555, 0.855, 1.155, 1.455 above, each taken from atan(y) = c − 0.15 upward (the boundaries
# tan(c − 0.15)), so |atan(t)| ≤ 0.405 and t² ≤ tan²(0.405) for every y ≥ 0; as y → ∞,
# t → 1/a. Each a is the center rounded to the type and g(a) is rounded once from 256 bits at that
# a. Where a ≠ 0, g(a) is at most 2.7 times g(y), at the lower boundary of the first center.
# Per type: the boundaries, the centers and g at the centers. The block defines no function, as
# `_VWN_H_AT`.
const _VWN_ATAN_CENTERS = let
    centers = big.((555, 855, 1155, 1455)) ./ 1000
    b, a = tan.(centers .- big(15) / 100), tan.(centers)
    a64, a32 = Float64.(a), Float32.(a)
    (
        (Float64.(b), a64, Float64.(big.(a64) .- atan.(big.(a64)))),
        (Float32.(b), a32, Float32.(big.(a32) .- atan.(big.(a32)))),
    )
end
@inline function _vwn_gy(y::T) where {T <: Union{Float32, Float64}}
    b, A, g = _VWN_ATAN_CENTERS[T === Float64 ? 1 : 2]
    pick(v) = ifelse(
        y >= b[4], v[4], ifelse(y >= b[3], v[3], ifelse(y >= b[2], v[2], ifelse(y >= b[1], v[1], zero(T))))
    )
    a = pick(A)
    t = (y - a) / fma(a, y, one(T))
    return pick(g) + a * y * t + t * (t * t) * _vwn_g_poly(t * t)
end

# g(t)/t³ = Σₖ (−1)ᵏ w^k/(2k + 3), w = t², for `_vwn_gy`: the minimax polynomial on
# w ∈ [0, tan²(0.405)] relative to the sum (`test/scans/vwn_poly_coefficients.jl`), coefficients
# (w⁰ first) rounded to the type. Largest relative error of the rounded polynomial: 0.25 eps
# (Float64, 12 coefficients) and 0.27 eps (Float32, 7); of t³·P(t²) evaluated in the type, against
# t − atan(t): 1.6 and 1.6 eps.
const _VWN_G_COEFFS64 = (
    0.3333333333333333, -0.19999999999999615, 0.14285714285614182, -0.11111111100853983,
    0.09090908546595597, -0.07692290592741284, 0.06666324501257095, -0.058778132571524054,
    0.05222509626597552, -0.04516550743984658, 0.03369893350938486, -0.01535129341944196,
)
const _VWN_G_COEFFS32 = (
    0.33333334f0, -0.19999999f0, 0.14285578f0, -0.1110654f0, 0.090174705f0, -0.070719615f0, 0.039134867f0,
)
@inline _vwn_g_poly(w::Float64) = _vwn_horner(w, _VWN_G_COEFFS64)
@inline _vwn_g_poly(w::Float32) = _vwn_horner(w, _VWN_G_COEFFS32)
