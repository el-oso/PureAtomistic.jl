# The LDA correlations that are functions of the total density n and the spin polarization ζ, PW92
# (`lda/lda_c_pw.md`) and VWN (`lda/lda_c_vwn.md`, `lda/lda_c_vwn_rpa.md`): their thresholds rules
# 1 to 3, which the three specs state alike, the spin interpolation f(ζ) of (E3), and the evaluation
# of e = n·ε_c(r_s, ζ) of (E5). Each type defines `_eps_c`.

"""
    _ZetaLDA

The LDA correlations of the total density and ζ. Each defines `_eps_c(f, rs)`, ε_c(r_s, 0), and
`_eps_c(f, rs, ζ, εζ)`, ε_c(r_s, ζ) with the ζ-factor rule 3 applied in f(ζ) at the threshold `εζ`.
"""
const _ZetaLDA = Union{PW92Correlation, VWNCorrelation, VWNRPACorrelation}

# Rule 1: the total density below n_thr (strict).
@inline _cutoff(f::_ZetaLDA, ρ::Real) = ρ < f.thresholds.density
@inline _cutoff(f::_ZetaLDA, ρ::Tuple) = ρ[1] + ρ[2] < f.thresholds.density

# ε_c is a function of the total density and ζ, smooth in each channel on the scale of the total,
# so both densities are seeded at max(n_r, m), with n_r the total of the channels raised to n_thr.
# Restricted, the default max(n, n_thr, m) is the same rule.
@inline function _seed_scales(f::_ZetaLDA, ::Val{K}, ρ::NTuple{2, R}) where {K, R}
    t = convert(R, f.thresholds.density)
    s = max(max(ρ[1], t) + max(ρ[2], t), _seed_minimum(R))
    return (s, s)
end

"""
    _seitz_radius(n)

r_s = (3/(4π n))^(1/3), [PW92] Eq. (1), for a positive normal density `n`.
"""
@inline _seitz_radius(n) = cbrt(3 / (4 * convert(typeof(value(n)), π))) * fast_invcbrt(n)

# (1 + x)^(4/3) for the factors of (E3), or the constant ε_ζ^(4/3) with no series part where
# the rounded 1 + x < ε_ζ (rule 3, strict: at 1 + x == ε_ζ the factor is kept). The argument is
# raised to ε_ζ first so that fast_cbrt stays in its domain where the result is discarded.
@inline function _zeta_pow43(y, εζ)
    x = _raise(y, εζ)
    t = _pow43(x)
    return ifelse(value(y) < εζ, zero(t) + εζ * fast_cbrt(εζ), t)
end

# (E3): f(ζ) = [(1 + ζ)^(4/3) + (1 − ζ)^(4/3) − 2]/(2^(4/3) − 2), with rule 3 at the threshold εζ
# in the value type R of ζ.
@inline _zeta_f(ζ, εζ::R) where {R} = (_zeta_pow43(1 + ζ, εζ) + _zeta_pow43(1 - ζ, εζ) - 2) / (cbrt(convert(R, 16)) - 2)

@inline _in_value_type(::Type{R}, x::Real) where {R} = convert(R, x)
@inline _in_value_type(::Type, x::Taylor) = x

# (E5) at ζ = 0: e(n) = n ε_c(r_s, 0). The density is raised to n_thr only to keep fast_invcbrt in
# its domain; every point that the raise moves is cut off.
@inline _energy_density(f::_ZetaLDA, ρ) = ρ * _eps_c(f, _seitz_radius(_raise(ρ, f.thresholds.density)))

# (E5) with rule 2: r_s and ζ are formed from the channels raised to n_thr, and so is the total
# density n_r that multiplies ε_c, so every derivative is that of n_r·ε_c at the raised densities.
# The value is n·ε_c with the caller's n = n_α + n_β. ε_c is expanded in its own variables (n, ζ),
# seeded at the scales max(n_r, m) and 1, with m of `_seed_minimum`, and composed with the series
# of n_r and ζ in the density variables.
@inline function _energy_density(f::_ZetaLDA, ρ::Tuple{Taylor{N, K}, Taylor{N, K}}) where {N, K}
    a = _raise(ρ[1], f.thresholds.density)
    b = _raise(ρ[2], f.thresholds.density)
    nr = a + b
    ζ = (a - b) / nr
    s = max(value(nr), _seed_minimum(typeof(value(nr))))
    n = variable(Val(2), Val(K), Val(1), s, s)
    ε = _eps_c(f, _seitz_radius(n), variable(Val(2), Val(K), Val(2), value(ζ)), f.thresholds.zeta)
    e = substitute(n * ε, (nr / s, ζ))
    return _with_value(e, (value(ρ[1]) + value(ρ[2])) * value(ε))
end
