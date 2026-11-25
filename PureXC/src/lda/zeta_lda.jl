# The LDA correlations that are functions of the total density n and the spin polarization ζ, PW92
# (`lda/lda_c_pw.md`) and VWN (`lda/lda_c_vwn.md`, `lda/lda_c_vwn_rpa.md`): their thresholds rules
# 1 to 3, which the three specs state alike, the spin interpolation f(ζ) of (E3), and the evaluation
# of e = n·ε_c(r_s, ζ) of (E5). Each type defines `_eps_c`.

"""
    _ZetaLDA

The LDA correlations of the total density and ζ. Each defines `_eps_c(f, rs)`, ε_c(r_s, 0), and
`_eps_c(f, rs, ζ, up, um, εζ)`, ε_c(r_s, ζ) with the ζ-factor rule 3 applied in f(ζ) at the
threshold `εζ`, where `up` and `um` are the values of 1 + ζ and 1 − ζ formed from the channels
(`_zeta_parts`).
"""
const _ZetaLDA = Union{PW92Correlation, VWNCorrelation, VWNRPACorrelation}

# Rule 1: the total density below n_thr (strict).
@inline _cutoff(f::_ZetaLDA, ρ::Real) = ρ < f.thresholds.density
@inline _cutoff(f::_ZetaLDA, ρ::Tuple) = ρ[1] + ρ[2] < f.thresholds.density

# ε_c is a function of the total density and ζ, smooth in the larger channel on the scale of the
# total, so it is seeded at max(n_r, m), with n_r the total of the channels raised to n_thr. The
# factor (1 ∓ ζ)^(4/3) of the smaller channel varies on the scale w·n_r, w of `_zeta_scale`: seeded
# at n_r, its normalized coefficient of order K grows like n_r·w^(4/3 − K) and overflows near n_max
# where the factor is kept just above ε_ζ. The smaller channel is seeded at w·n_r, formed as
# max(min(2n_σ, n_r), ε_ζ·n_r, m) with n_σ that channel raised.
# Restricted, the default max(n, n_thr, m) is the same rule.
@inline function _seed_scales(f::_ZetaLDA, ::Val{K}, ρ::NTuple{2, R}) where {K, R}
    t = convert(R, f.thresholds.density)
    a, b = max(ρ[1], t), max(ρ[2], t)
    m = _seed_minimum(R)
    s = max(a + b, m)
    small = max(min(2 * min(a, b), s), s * convert(R, f.thresholds.zeta), m)
    return a >= b ? (s, small) : (small, s)
end

# w = max(min(u₊, u₋), ε_ζ): the scale of ζ on which the factor (1 ∓ ζ)^(4/3) of the smaller channel
# varies, at least ε_ζ, below which that factor is the constant of rule 3. w = 1 at n_α = n_β.
@inline _zeta_scale(up, um, εζ) = max(min(up, um), εζ)

"""
    _seitz_radius(n)

r_s = (3/(4π n))^(1/3), [PW92] Eq. (1), for a positive normal density `n`.
"""
@inline _seitz_radius(n) = cbrt(3 / (4 * convert(typeof(value(n)), π))) * fast_invcbrt(n)

"""
    _zeta_parts(a, b)

`(ζ, up, um)`: ζ = (a − b)/(a + b) and the factors 1 + ζ = u₊ = 2a/(a + b) and 1 − ζ = u₋ =
2b/(a + b) of the raised channels `a` and `b` (numbers, or `Taylor` numbers over the same
variables), as the thresholds rules of `lda/lda_c_pw.md` (rule 3) and `gga/gga_c_pbe.md` (rule 4)
form them. The smaller u is 2·min(a, b)/(a + b), the larger is 2 minus it, and ζ is ±(1 − the
smaller u), so that no series coefficient is a difference of terms of order 1: formed from
(a − b)/(a + b), 1 ∓ ζ and the series of ζ along the larger channel carry a relative error of
about eps/(1 − |ζ|). The smaller u carries two roundings, of the sum and of the quotient, so where
it lies within a few ulps of ε_ζ the rule can decide differently than on the exact 2n_σ/n.
"""
@inline function _zeta_parts(a, b)
    alarger = value(a) >= value(b)
    nr = a + b
    # Each channel plus the zero series of n_r, so that both have the type of n_r and `ifelse`
    # returns one type; the sum with zeros is exact.
    z = zero(nr)
    u = 2 * ifelse(alarger, b + z, a + z) / nr
    ζ = ifelse(alarger, 1 - u, u - 1)
    return ζ, ifelse(alarger, 2 - u, u), ifelse(alarger, u, 2 - u)
end

# 1 + ζ and 1 − ζ for the series ζ of the (n, ζ) expansion: its series with the values `up` and
# `um` of `_zeta_parts`, so that their values are those formed from the channels.
@inline _zeta_factors(ζ, up, um) = (_series_with_value(1 + ζ, up), _series_with_value(1 - ζ, um))

# (1 + x)^(4/3) for the factors of (E3), or the constant ε_ζ^(4/3) with no series part where the
# value of 1 + x, a u± of `_zeta_parts`, is below ε_ζ (rule 3, strict: at u± == ε_ζ the factor is
# kept). The argument is raised to ε_ζ first so that fast_cbrt stays in its domain where the result
# is discarded.
@inline function _zeta_pow43(y, εζ)
    x = _raise(y, εζ)
    t = _pow43(x)
    return ifelse(value(y) < εζ, zero(t) + εζ * fast_cbrt(εζ), t)
end

# (E3): f(ζ) = [(1 + ζ)^(4/3) + (1 − ζ)^(4/3) − 2]/(2^(4/3) − 2), with 1 ± ζ of `_zeta_factors`
# and rule 3 at the threshold εζ in the value type R of ζ.
@inline function _zeta_f(ζ, up, um, εζ::R) where {R}
    p, m = _zeta_factors(ζ, up, um)
    return (_zeta_pow43(p, εζ) + _zeta_pow43(m, εζ) - 2) / (cbrt(convert(R, 16)) - 2)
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
# The value is n·ε_c with the caller's n = n_α + n_β. ε_c is expanded in its own variables (n, ζ),
# seeded at the scales max(n_r, m) and w of `_zeta_scale`, with m of `_seed_minimum`, and composed
# with the series of n_r and ζ in the density variables: with ζ seeded at 1, the coefficients of
# (1 ∓ ζ)^(4/3) grow like w^(4/3 − K) and overflow before the composition cancels them. 1 ± ζ take
# their values u± from the channels (rule 3).
@inline function _energy_density(f::_ZetaLDA, ρ::Tuple{Taylor{N, K}, Taylor{N, K}}) where {N, K}
    a = _raise(ρ[1], f.thresholds.density)
    b = _raise(ρ[2], f.thresholds.density)
    nr = a + b
    ζ, up, um = _zeta_parts(a, b)
    R = typeof(value(nr))
    s = max(value(nr), _seed_minimum(R))
    w = _zeta_scale(value(up), value(um), convert(R, f.thresholds.zeta))
    n = variable(Val(2), Val(K), Val(1), s, s)
    z = variable(Val(2), Val(K), Val(2), value(ζ), w)
    ε = _eps_c(f, _seitz_radius(n), z, value(up), value(um), f.thresholds.zeta)
    e = substitute(n * ε, (nr / s, ζ * inv(w)))
    return _with_value(e, (value(ρ[1]) + value(ρ[2])) * value(ε))
end
