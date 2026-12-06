# Perdew–Zunger 1981 correlation of the uniform electron gas, from the spec `lda/lda_c_pz.md`.
# Equation labels (E1)–(E4) are those of the spec.

"""
    PZ81Correlation{T}(U, P, thresholds)

Perdew–Zunger 1981 correlation in the number type `T`. `U` and `P` are the parameter sets of the
unpolarized (ζ = 0) and the fully polarized (ζ = 1) gas, each as `(γ, β₁, β₂, A, B, C, D)`: (E1)
ε = γ/(1 + β₁ r_s^(1/2) + β₂ r_s) for r_s ≥ 1 and (E2) ε = A ln r_s + B + C r_s ln r_s + D r_s for
r_s < 1. `thresholds` gives the density threshold and the spin-polarization threshold. Built by
[`lda_c_pz`](@ref).
"""
struct PZ81Correlation{T} <: AbstractLDA{T}
    U::NTuple{7, T}
    P::NTuple{7, T}
    thresholds::Thresholds{T}
end

# A named constant, as `_FLOAT32_MAX_ORDER` (driver.jl).
kind(::PZ81Correlation) = _PZ81_KIND
const _PZ81_KIND = :correlation

_with_number_type(f::PZ81Correlation, ::Type{S}) where {S} =
    PZ81Correlation{S}(map(x -> convert(S, x), f.U), map(x -> convert(S, x), f.P), _thresholds_in(S, f.thresholds))
# `lda_c_pz` built in S where `f` holds its parameters (`_widened`).
@inline function _widened(f::PZ81Correlation, ::Type{S}) where {S}
    d = lda_c_pz(_number_type(f))
    (f.U, f.P) === (d.U, d.P) || return _with_number_type(f, S)
    w = lda_c_pz(S)
    return PZ81Correlation{S}(w.U, w.P, _thresholds_in(S, f.thresholds))
end

# Measured per entry with `test/scans/point_float32_order.jl`: in pure Float32 every entry of orders
# 0 to 2 stays within its bound over the splits of `_lda_density_max` (at most 0.27 of it; the
# largest bound, 7.1e6 eps(Float32), is v2rho2 at (2.8147498f14, 8.90102f12)). At order 3 an entry
# has a bound above 1/eps(Float32), so no correct bit: v3rho3_αββ at (1.5258789f-5, 2.713439f-7),
# 4.9e7 eps(Float32). Orders from 3 are evaluated in Float64. A named constant, as
# `_FLOAT32_MAX_ORDER` (driver.jl).
_float32_max_order(::Type{<:PZ81Correlation}) = _PZ81_FLOAT32_MAX_ORDER
const _PZ81_FLOAT32_MAX_ORDER = 2

# The density limit `_lda_density_max` holds for PZ81: every output at the splits of its docstring
# and with the total held at n is within `point_bound` at the three largest powers of two up to
# n_max, at orders 0 to 10 in Float32 and Float64 (`test/scans/lda_density_max.jl`; at most 0.13 of
# the bound in Float32 and 0.0074 in Float64).

# The sets U and P of spec section 5 ([PZ] Table XII, Ceperley–Alder, and Eqs. (C7), (C11)) as
# decimals in 256-bit BigFloat, and rounded once to Float64 and to Float32 at load, so that building
# the functional in these types converts no BigFloat.
const _PZ81_BIG = (
    (big"-0.1423", big"1.0529", big"0.3334", big"0.0311", big"-0.048", big"0.0020", big"-0.0116"),
    (big"-0.0843", big"1.3981", big"0.2611", big"0.01555", big"-0.0269", big"0.0007", big"-0.0048"),
)
const _PZ81_FLOAT64 = (Float64.(_PZ81_BIG[1]), Float64.(_PZ81_BIG[2]))
const _PZ81_FLOAT32 = (Float32.(_PZ81_BIG[1]), Float32.(_PZ81_BIG[2]))

@inline _pz81_sets(::Type{T}) where {T} = map(s -> map(x -> convert(T, x), s), _PZ81_BIG)
@inline _pz81_sets(::Type{Float64}) = _PZ81_FLOAT64
@inline _pz81_sets(::Type{Float32}) = _PZ81_FLOAT32

# 2^(4/3) − 2, the denominator of f(ζ) in (E3), from 256-bit BigFloat rounded once to Float64 and to
# Float32 (cbrt(16f0) − 2 in Float32 is one ulp off). In BigFloat it is formed at the current
# precision.
const _PZ81_FZ_DENOMINATOR_FLOAT64 = Float64(cbrt(big(16)) - 2)
const _PZ81_FZ_DENOMINATOR_FLOAT32 = Float32(cbrt(big(16)) - 2)
@inline _pz81_fz_denominator(::Type{R}) where {R} = cbrt(convert(R, 16)) - 2
@inline _pz81_fz_denominator(::Type{Float64}) = _PZ81_FZ_DENOMINATOR_FLOAT64
@inline _pz81_fz_denominator(::Type{Float32}) = _PZ81_FZ_DENOMINATOR_FLOAT32

"""
    lda_c_pz(T = Float64)

Perdew–Zunger 1981 correlation, Libxc's `lda_c_pz`: the Ceperley–Alder parameters of [PZ] Table XII
and Eqs. (C7), (C11), with the default thresholds, in the number type `T`. In BigFloat the
constants are the printed decimals (to 256 bits), in other types those decimals rounded once.
"""
function lda_c_pz(::Type{T} = Float64) where {T}
    U, P = _pz81_sets(T)
    return PZ81Correlation{T}(U, P, default_thresholds(T, 1.0e-15, 0.0, 2.220446049250313e-16))
end

"""
    _pz_eps(set, rs[, r, lr])

ε_c^i(r_s) of the parameter set `set` = (γ, β₁, β₂, A, B, C, D): (E1) for r_s ≥ 1 and (E2) for
r_s < 1, both evaluated and the one selected by the value of `rs` (rule 4). `r` = r_s^(1/2) and
`lr` = ln r_s. `rs` is a number or a `Taylor`.
"""
@inline _pz_eps(set, rs, r, lr) = _pz_select(rs, set[1] * inv(_pz_denominator(set, rs, r)), _pz_high(set, rs, lr))
@inline _pz_eps(set, rs) = _pz_eps(set, rs, fast_sqrt(rs), fast_log(rs))

# The denominator 1 + β₁ r_s^(1/2) + β₂ r_s of (E1) and the value of (E2).
@inline _pz_denominator(set, rs, r) = 1 + set[2] * r + set[3] * rs
@inline _pz_high(set, rs, lr) = set[4] * lr + set[5] + rs * (set[6] * lr + set[7])
# Rule 4: (E1) where r_s ≥ 1, (E2) otherwise. Both forms are evaluated and one is selected without a
# branch, so the point loop has no control flow on r_s.
@inline _pz_select(rs, low, high) = ifelse(value(rs) >= 1, low, high)

@inline _eps_c(f::PZ81Correlation, rs) = _pz_eps(f.U, rs)

# (E3): ε_c^U + f(ζ)(ε_c^P − ε_c^U), with 1 ± ζ of `_zeta_factors` and rule 3 at the threshold εζ in
# the value type R of ζ. r_s^(1/2) and ln r_s are shared by the sets U and P, and the two
# denominators of (E1) take one inverse of their product.
@inline function _eps_c(f::PZ81Correlation, rs, ζ, up, um, εζ)
    R = typeof(value(ζ))
    U, P = f.U, f.P
    r, lr = fast_sqrt(rs), fast_log(rs)
    qU, qP = _pz_denominator(U, rs, r), _pz_denominator(P, rs, r)
    w = inv(qU * qP)
    εU = _pz_select(rs, U[1] * (qP * w), _pz_high(U, rs, lr))
    εP = _pz_select(rs, P[1] * (qU * w), _pz_high(P, rs, lr))
    p, m = _zeta_factors(ζ, convert(R, up), convert(R, um))
    e = convert(R, εζ)
    fz = (_zeta_pow43(p, e) + _zeta_pow43(m, e) - 2) / _pz81_fz_denominator(R)
    return εU + fz * (εP - εU)
end
