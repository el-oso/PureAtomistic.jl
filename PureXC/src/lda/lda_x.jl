# Slater exchange of the uniform electron gas, from the spec `lda/lda_x.md`.

"""
    LDAExchange{T}(thresholds)

Slater (Dirac) exchange of the uniform electron gas, Libxc's `lda_x`, with the density threshold
`thresholds.density` in the number type `T`. Built by [`lda_x`](@ref).
"""
struct LDAExchange{T} <: AbstractLDA{T}
    thresholds::Thresholds{T}
end

"""
    lda_x(T = Float64)

Slater exchange, Libxc's `lda_x`, with its default thresholds in the number type `T`.
"""
lda_x(::Type{T} = Float64) where {T} =
    LDAExchange{T}(default_thresholds(T, 1.0e-15, 1.0000000000000027e-20, 2.220446049250313e-16))

kind(::LDAExchange) = :exchange

_with_number_type(f::LDAExchange, ::Type{S}) where {S} = LDAExchange{S}(_thresholds_in(S, f.thresholds))

# Measured per entry with `test/scans/point_float32_order.jl`: in pure Float32 every entry of orders
# 0 to 10 stays within its bound (at most 0.11 of it) at the n_max splits, the uneven splits and the
# ratios ρβ/ρα ∈ [1e-9, 1] up to n_max. Orders above 10 are not measured, so they are evaluated in
# Float64.
_float32_max_order(::Type{<:LDAExchange}) = 10

# x^(4/3), with the value x·∛x. For a `Taylor` it is one power series: in the product x·∛x a
# coefficient of the factor ∛x can overflow where the coefficient of x^(4/3) fits.
@inline _pow43(x::Real) = x * fast_cbrt(x)
@inline _pow43(x::Taylor) = power_series(x, convert(typeof(value(x)), 4) / 3, _pow43(value(x)))

# x^(4/3) of lda_x and pbe_x: for a scalar and for a series of order 0 or 1, with the value x·∛x
# from `fast_cbrt_twostep`, measured faster in their point loops (Apple M-series) and within its
# 4-ulp bound; at higher orders `_pow43`. The scalar and the series of order 0 or 1 share the value.
@inline _xpow43(x::Real) = x * fast_cbrt_twostep(x)
@inline _xpow43(x::Taylor{N, K}) where {N, K} =
    K <= 1 ? power_series(x, convert(typeof(value(x)), 4) / 3, value(x) * fast_cbrt_twostep(value(x))) : _pow43(x)

# x^(4/3) of lda_x: `_xpow43`, except for a series of order L, whose coefficients are x₀·c, (4/3)·c
# and, at order 2, (2/9)·y² with c = ∛x₀ and y = x₀^(-1/3), so that no division by x₀ is formed: c
# from `fast_cbrt_twostep` at order 1 (as `_xpow43`), c and y from `fast_cbrt_pair` at order 2. The
# restricted density takes L = 2 and the polarized channels L = 1: there it is measured faster than
# `_xpow43` in the point loops of lda_x and b3lyp (Apple M-series), while restricted at order 1 and
# polarized at order 2 b3lyp in Float64 was slower. In the power series of the other functionals
# the same form was not faster, so they keep `power_series`.
@inline _lda_x_pow43(x::Real, ::Val) = _xpow43(x)
@inline function _lda_x_pow43(x::Taylor{N, K}, ::Val{L}) where {N, K, L}
    x0 = value(x)
    R = typeof(x0)
    K == L || return _xpow43(x)
    c, y = K == 1 ? (fast_cbrt_twostep(x0), zero(R)) : fast_cbrt_pair(x0)
    d = (x0 * c, (convert(R, 4) / 3) * c, (convert(R, 2) / 9) * (y * y))
    return compose(x, ntuple(i -> d[i], Val(K + 1)), one(R))
end

# Rule 3: restricted input is n_α = n_β = n/2, so rule 2 cuts off n/2 ≤ n_thr, which includes
# rule 1 (n < n_thr).
@inline _cutoff(f::LDAExchange, ρ::Real) = ρ / 2 <= f.thresholds.density
# Rule 1: the exact sum n_α + n_β below n_thr (`_sum_below`).
@inline _cutoff(f::LDAExchange, ρ::Tuple) = _sum_below(ρ[1], ρ[2], f.thresholds.density)

# (E2): e(n) = −(3/4)(3/π)^(1/3) n^(4/3). The density is raised to n_thr only to keep fast_cbrt in
# its domain; every point that the raise moves is cut off.
@inline function _energy_density(f::LDAExchange, ρ)
    R = typeof(value(ρ))
    n = _raise(ρ, f.thresholds.density)
    return -(convert(R, 3) / 4 * cbrt(3 / convert(R, π))) * _lda_x_pow43(n, Val(2))
end

# (E3): e(n_α, n_β) = −(3/4)(6/π)^(1/3) (n_α^(4/3) + n_β^(4/3)), channel by channel.
@inline function _energy_density(f::LDAExchange, ρ::Tuple)
    R = typeof(value(ρ[1]))
    thr = convert(R, f.thresholds.density)
    return -(convert(R, 3) / 4 * cbrt(6 / convert(R, π))) * (_lda_x_channel(ρ[1], thr) + _lda_x_channel(ρ[2], thr))
end

# n_σ^(4/3), or zero for n_σ ≤ n_thr (rule 2). The channel is raised to n_thr first so that
# fast_cbrt stays in its domain where the term is discarded.
@inline function _lda_x_channel(ρσ, thr)
    x = _raise(ρσ, thr)
    t = _lda_x_pow43(x, Val(1))
    return ifelse(value(ρσ) <= thr, zero(t), t)
end
