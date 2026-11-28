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

The Vosko–Wilk–Nusair fit of the RPA correlation (VWN5_RPA) in the number type `T`. `sets` holds the
two parameter sets of the Padé fit G of (E1), for ε_RPA^P(r_s) and ε_RPA^F(r_s), in the layout of
[`VWNCorrelation`](@ref); the spin interpolation has no spin stiffness. Built by
[`lda_c_vwn_rpa`](@ref).
"""
struct VWNRPACorrelation{T} <: AbstractLDA{T}
    sets::NTuple{2, NTuple{6, T}}
    thresholds::Thresholds{T}
end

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
# 0 and 1 stays within its bound over the splits of `_lda_density_max` (at most 0.38 of it). At
# order 2 an entry at low density has a bound above 1/eps(Float32), 2.0e7 eps(Float32) for v2rho2_αα
# at (1.3322676f-15, 4.440892f-16): (E1) at large x, where the terms −b/x of the first logarithm and
# +b/x of the arctangent cancel, so G is of order 1/x² and its relative error of order x·eps, and
# then ε_F − ε_P and the (n, ζ) chain rule. Orders from 2 are evaluated in Float64.
_float32_max_order(::Type{<:VWNCorrelation}) = 1

# Measured per entry with `test/scans/point_float32_order.jl`: in pure Float32 every entry of orders
# 0 and 1 stays within its bound over the splits of `_lda_density_max` (at most 0.31 of it). At
# order 2 every error is within its bound (at most 0.19), but three entries have a bound above
# 1/eps(Float32), so no correct bit: v2rho2_ββ at (5.9604645f-8, 5.9604646f-9), where ε_F − ε_P of
# (E4) nearly vanishes (κ_Δ 42, κ_nζ 5125, x 12), has the bound 6.4e7 eps(Float32) (measured error
# 2.6e5, 3%). Orders from 2 are evaluated in Float64.
_float32_max_order(::Type{<:VWNRPACorrelation}) = 1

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
    _vwn_G(x, set)

G(x; A, x₀, b, c) of (E1), [VWN] Eq. [4.4], at x = r_s^(1/2), with `set` = `(A, x₀, b, c, Q,
b·x₀/X(x₀))`. The logarithms are formed as ln[x²/X(x)] = −log1p((b x + c)/x²) and
ln[(x − x₀)²/X(x)] = log1p(((−2x₀ − b) x + x₀² − c)/X(x)), so that neither is a difference of
nearly equal logarithms at large x.
"""
@inline function _vwn_G(x, (A, x₀, b, c, Q, r₀))
    X = x * (x + b) + c
    t = fast_atan(Q / (2x + b))
    l1 = -fast_log1p((b * x + c) / (x * x))
    l2 = fast_log1p(((-2x₀ - b) * x + (x₀ * x₀ - c)) / X)
    return A * (l1 + 2b / Q * t - r₀ * (l2 + 2(b + 2x₀) / Q * t))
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
    fz = _zeta_f(ζ, up, um, convert(R, εζ))
    ζ2 = ζ * ζ
    return εP + αc * fz / f.fz20 * _one_minus_zeta4(ζ, ζ2, up, um) + (εF - εP) * fz * (ζ2 * ζ2)
end

# (E2) and (E4) of `lda/lda_c_vwn_rpa.md`: ε_RPA^P + (ε_RPA^F − ε_RPA^P) f(ζ), [VWN] Eq. [3.1] in
# Eq. [2.4].
@inline _eps_c(f::VWNRPACorrelation, rs) = _vwn_G(fast_sqrt(rs), f.sets[1])

@inline function _eps_c(f::VWNRPACorrelation, rs, ζ, up, um, εζ)
    R = promote_type(typeof(value(rs)), typeof(value(ζ)))
    ζ = _in_value_type(R, ζ)
    x = fast_sqrt(rs)
    εP = _vwn_G(x, f.sets[1])
    εF = _vwn_G(x, f.sets[2])
    return εP + (εF - εP) * _zeta_f(ζ, convert(R, up), convert(R, um), convert(R, εζ))
end
