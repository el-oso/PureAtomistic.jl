# The LDA correlations that are functions of the total density n and the spin polarization ζ, PW92
# (`lda/lda_c_pw.md`), VWN (`lda/lda_c_vwn.md`, `lda/lda_c_vwn_rpa.md`) and PZ81 (`lda/lda_c_pz.md`):
# their thresholds rules 1 to 3, which the four specs state alike, the spin interpolation f(ζ) of
# (E3), and the evaluation of e = n·ε_c(r_s, ζ) of (E5). Each type defines `_eps_c`.

"""
    _ZetaLDA

The LDA correlations of the total density and ζ. Each defines `_eps_c(f, rs)`, ε_c(r_s, 0), and
`_eps_c(f, rs, ζ, up, um, εζ)`, ε_c(r_s, ζ) with the ζ-factor rule 3 applied in f(ζ) at the
threshold `εζ`, where `up` and `um` are the values of 1 + ζ and 1 − ζ formed from the channels
(`_zeta_parts`).
"""
const _ZetaLDA = Union{PW92Correlation, VWNCorrelation, VWNRPACorrelation, PZ81Correlation}

# Rule 1: the total density below n_thr (strict); polarized, the exact sum n_α + n_β (`_sum_below`).
@inline _cutoff(f::_ZetaLDA, ρ::Real) = ρ < f.thresholds.density
@inline _cutoff(f::_ZetaLDA, ρ::Tuple) = _sum_below(ρ[1], ρ[2], f.thresholds.density)

# ε_c is a function of the total density and ζ, smooth in the larger channel on the scale of the
# total, so it is seeded at max(n_r, m), with n_r the total of the channels raised to n_thr. The
# factor u^(4/3), u = 2n_σ/n_r of the smaller channel, varies on the scale w·n_r with
# w = max(min(u, 1), ε_ζ): seeded at n_r, its normalized coefficient of order K grows like
# n_r·w^(4/3 − K) and overflows near n_max where the factor is kept just above ε_ζ. The smaller
# channel is seeded at w·n_r, formed as max(min(2n_σ, n_r), ε_ζ·n_r, m).
# Restricted, the default max(n, n_thr, m) is the same rule.
@inline function _seed_scales(f::_ZetaLDA, ::Val{K}, ρ::NTuple{2, R}) where {K, R}
    t = convert(R, f.thresholds.density)
    a, b = max(ρ[1], t), max(ρ[2], t)
    m = _seed_minimum(R)
    s = max(a + b, m)
    small = max(min(2 * min(a, b), s), s * convert(R, f.thresholds.zeta), m)
    return a >= b ? (s, small) : (small, s)
end

"""
    _seitz_radius(n)

r_s = (3/(4π n))^(1/3), [PW92] Eq. (1), for a positive normal density `n`.
"""
@inline _seitz_radius(n) = _cbrt_3_over_4pi(typeof(value(n))) * fast_invcbrt(n)

"""
    _zeta_parts(a, b)

`(ζ, up, um)`: ζ = (a − b)/(a + b) and the factors 1 + ζ = u₊ = 2a/(a + b) and 1 − ζ = u₋ =
2b/(a + b) of the raised channels `a` and `b` (numbers, or `Taylor` numbers over the same
variables), as the thresholds rules of `lda/lda_c_pw.md` (rule 3) and `gga/gga_c_pbe.md` (rule 4)
form them. ζ is ±(1 − the smaller u), so that no series coefficient is a difference of terms of
order 1: formed from
(a − b)/(a + b), 1 ∓ ζ and the series of ζ along the larger channel carry a relative error of
about eps/(1 − |ζ|). The smaller u carries two roundings, of the sum and of the quotient, so where
it lies within a few ulps of ε_ζ the rule can decide differently than on the exact 2n_σ/n.
"""
@inline function _zeta_parts(a, b, divide::D = /) where {D}
    alarger = value(a) >= value(b)
    nr = a + b
    # Each channel plus the zero series of n_r, so that both have the type of n_r and `ifelse`
    # returns one type; the sum with zeros is exact.
    z = zero(nr)
    up = divide(2 * (a + z), nr)
    um = divide(2 * (b + z), nr)
    ζ = ifelse(alarger, 1 - um, up - 1)
    return ζ, up, um
end

# 1 + ζ and 1 − ζ for the series ζ of `_zeta_parts`, with the values `up` and `um` formed from the
# channels. One of the two is exactly that u series; the other is 2 minus it, whose series part is
# exact.
@inline _zeta_factors(ζ, up, um) = (_series_with_value(1 + ζ, up), _series_with_value(1 - ζ, um))

# (1 + x)^(4/3) for the factors of (E3), or the constant ε_ζ^(4/3) with no series part where the
# value of 1 + x, a u± of `_zeta_parts`, is below ε_ζ (rule 3, strict: at u± == ε_ζ the factor is
# kept). The argument is raised to ε_ζ first so that fast_cbrt stays in its domain where the result
# is discarded.
@inline _zeta_pow43(y, εζ) = _zeta_pow43(y, εζ, _pow43)
@inline function _zeta_pow43(y, εζ, pow43::P) where {P}
    t = pow43(_raise(y, εζ))
    return ifelse(value(y) < εζ, zero(t) + εζ * fast_cbrt(εζ), t)
end

# (E3): f(ζ) = [(1 + ζ)^(4/3) + (1 − ζ)^(4/3) − 2]/(2^(4/3) − 2), with 1 ± ζ of `_zeta_factors`
# and rule 3 at the threshold εζ in the value type R of ζ.
# `pow43` forms x^(4/3).
@inline function _zeta_f(ζ, up, um, εζ::R, pow43::P = _pow43) where {R, P}
    p, m = _zeta_factors(ζ, up, um)
    return (_zeta_pow43(p, εζ, pow43) + _zeta_pow43(m, εζ, pow43) - 2) / (_cbrt_16(R) - 2)
end

# 1 − ζ⁴ of (E4) as (1 − ζ)(1 + ζ)(1 + ζ²), with 1 ± ζ of `_zeta_factors` and `ζ2` = ζ²: near full
# polarization 1 − ζ⁴ formed from ζ⁴ would carry the rounding of ζ relative to 1 − |ζ|.
@inline function _one_minus_zeta4(ζ, ζ2, up, um)
    p, m = _zeta_factors(ζ, up, um)
    return (m * p) * (1 + ζ2)
end

@inline _in_value_type(::Type{R}, x::Real) where {R} = convert(R, x)
@inline _in_value_type(::Type, x::Taylor) = x

# (E5) at ζ = 0: e(n) = n ε_c(r_s, 0). The density is raised to n_thr only to keep fast_invcbrt in
# its domain; every point that the raise moves is cut off.
@inline _energy_density(f::_ZetaLDA, ρ) = ρ * _eps_c(f, _seitz_radius(_raise(ρ, f.thresholds.density)))

# (E5) with rule 2: r_s and ζ are formed from the channels raised to n_thr, and so is the total
# density n_r that multiplies ε_c, so every derivative is that of n_r·ε_c at the raised densities.
# The value is n·ε_c with the caller's n = n_α + n_β. ε_c is evaluated on the series of n_r and of
# ζ, u± of `_zeta_parts` in the density variables, so that (u±)^(4/3), ζ⁴ and f(ζ) are series of the
# channel-seeded u± (rule 3).
@inline function _energy_density(f::_ZetaLDA, ρ::Tuple{Taylor{N, K}, Taylor{N, K}}) where {N, K}
    a = _raise(ρ[1], f.thresholds.density)
    b = _raise(ρ[2], f.thresholds.density)
    nr = a + b
    ζ, up, um = _zeta_parts(a, b)
    ε = _eps_c(f, _seitz_radius(nr), ζ, value(up), value(um), f.thresholds.zeta)
    return _with_value(nr * ε, (value(ρ[1]) + value(ρ[2])) * value(ε))
end
