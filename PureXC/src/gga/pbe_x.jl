# Perdew–Burke–Ernzerhof exchange, from the spec `gga/gga_x_pbe.md`. Equation labels (E1)–(E4)
# are those of the spec.

"""
    PBEExchange{T}(κ, μ, thresholds)

Perdew–Burke–Ernzerhof exchange, Libxc's `gga_x_pbe`, with the parameters `κ` and `μ` of the
enhancement factor in the number type `T` and the thresholds in its value type (`T` itself, or the
coefficient type of a `Taylor` number type, so that a parameter can be a series variable). A
plain `κ` or `μ` given for a `Taylor` number type is a constant series. Built by [`pbe_x`](@ref).
"""
struct PBEExchange{T, V} <: AbstractGGA{T}
    κ::T
    μ::T
    thresholds::Thresholds{V}
    PBEExchange{T}(κ, μ, thresholds) where {T} =
        new{T, _value_type(T)}(_to_number_type(T, κ), _to_number_type(T, μ), thresholds)
end

"""
    pbe_x(T = Float64)

PBE exchange, Libxc's `gga_x_pbe`: κ = 0.804 and μ = 0.2195149727645171, with the default
thresholds, in the number type `T`.
"""
pbe_x(::Type{T} = Float64) where {T} = PBEExchange{T}(
    0.804, 0.2195149727645171, default_thresholds(T, 1.0e-15, 1.0000000000000027e-20, 2.220446049250313e-16)
)

kind(::PBEExchange) = :exchange

_with_number_type(f::PBEExchange, ::Type{S}) where {S} =
    PBEExchange{S}(convert(S, f.κ), convert(S, f.μ), _thresholds_in(S, f.thresholds))
# `pbe_x` built in S where `f` holds its parameters (`_widened`).
@inline function _widened(f::PBEExchange, ::Type{S}) where {S}
    d = pbe_x(_number_type(f))
    (f.κ, f.μ) === (d.κ, d.μ) || return _with_number_type(f, S)
    w = pbe_x(S)
    return PBEExchange{S}(w.κ, w.μ, _thresholds_in(S, f.thresholds))
end

# Rule 2: restricted input is n_α = n_β = n/2, so a channel at or below n_thr leaves nothing; this
# includes rule 1 (n < n_thr).
@inline _cutoff(f::PBEExchange, ρ::Real, σ::Real) = ρ / 2 <= f.thresholds.density
# Rule 1: the exact sum n_α + n_β below n_thr (`_sum_below`).
@inline _cutoff(f::PBEExchange, ρ::Tuple, σ::Tuple) = _sum_below(ρ[1], ρ[2], f.thresholds.density)

# x^(−4/3), with the value 1/(x·∛x), as one power series for a `Taylor`.
@inline _powm43(x::Real) = inv(_pow43(x))
@inline _powm43(x::Taylor) = power_series(x, -convert(typeof(value(x)), 4) / 3, _powm43(value(x)))

# s² = σ/(c·n^(8/3)) as (σ·q)·q with q = n^(−4/3)/√c, so that no power of n beyond n^(±4/3) is formed.
@inline function _reduced_gradient2(n, σ, c)
    q = _powm43(n) * inv(sqrt(c))
    return (σ * q) * q
end

# 4(3π²)^(2/3), restricted, and 4(6π²)^(2/3), per channel: s² = σ/(c·n^(8/3)) of (E3) and (E4).
@inline _pbe_x_c3(::Type{R}) where {R} = 4 * cbrt(3 * convert(R, π)^2)^2
@inline _pbe_x_c6(::Type{R}) where {R} = 4 * cbrt(6 * convert(R, π)^2)^2

# n^(4/3)·F_x(s) with s² = σ/(c·n^(8/3)) and F_x = 1 + κ − κ/(1 + x), x = μs²/κ, of (E2). Two forms,
# selected by the value of x, keep the series coefficients free of differences of nearly equal
# terms:
# - x ≤ 1: n^(4/3)·(1 + μs²/(1 + x)), which has no difference of nearly equal terms in any
#   variable, κ included (1 + κ − κ/(1 + x) cancels to relative order x² in its κ-derivative).
# - x > 1: (1 + κ)·n^(4/3) − P/(1 + w), with T = n²/σ, w = 1/x = ((κc/μ)·T)·n^(2/3) and
#   P = n^(4/3)·κ·w = ((κ²c/μ)·T)·n². P is a polynomial of degree 4 in n, so its coefficients
#   above degree 4 are exact zeros; in the product n^(4/3)·κ/(1 + x) they would be differences of
#   terms larger than the result by the factor x. Every factor that varies with σ is T times a
#   constant and a power of n, so where the σ seed is raised above σ (`_pbe_x_sigma_seed`) the σ
#   coefficients of the intermediates are those of T times that constant; 1/σ alone, larger than T
#   by 1/n², would overflow first. The constants multiply T before the powers of n, so that no
#   intermediate is smaller than w or P. The value of P may itself be subnormal, where it is
#   negligible against (1 + κ)·n^(4/3).
@inline function _pbe_x_term(f::PBEExchange, n, σ, c)
    κ, μ = f.κ, f.μ
    n43 = _pow43(n)
    μs2 = μ * _reduced_gradient2(n, σ, c)
    x = μs2 / κ
    n2 = n * n
    T = n2 / σ
    w = ((κ * c / μ) * T) * _pow23(n)
    P = ((κ^2 * c / μ) * T) * n2
    # One division serves the form selected: μs²/(1 + x) or P/(1 + w).
    sm = value(x) <= 1
    q = ifelse(sm, μs2, P) / ifelse(sm, 1 + x, 1 + w)
    return ifelse(sm, n43 * (1 + q), (1 + κ) * n43 - q)
end

# (E3): e(n, σ) = −(3/4)(3/π)^(1/3) n^(4/3) F_x(s), with σ raised to the floor σ_thr² (rule 3). The
# density is raised to n_thr only to keep fast_cbrt in its domain; every point that the raise moves
# is cut off.
@inline function _energy_density(f::PBEExchange, ρ, σ)
    R = typeof(value(ρ))
    n = _raise(ρ, f.thresholds.density)
    g = _raise(σ, f.thresholds.sigma_floor)
    return -(convert(R, 3) / 4 * cbrt(3 / convert(R, π))) * _pbe_x_term(f, n, g, _pbe_x_c3(R))
end

# (E4): e = −(3/4)(6/π)^(1/3) Σ_σ n_σ^(4/3) F_x(s_σ), channel by channel; σ_αβ does not enter.
@inline function _energy_density(f::PBEExchange, ρ::Tuple, σ::Tuple)
    R = typeof(value(ρ[1]))
    c = _pbe_x_c6(R)
    channels = _pbe_x_channel(f, ρ[1], σ[1], c) + _pbe_x_channel(f, ρ[2], σ[3], c)
    return -(convert(R, 3) / 4 * cbrt(6 / convert(R, π))) * channels
end

# n_σ^(4/3) F_x(s_σ), or zero for n_σ ≤ n_thr (rule 2), with σ_σσ raised to the floor (rule 3). The
# channel is raised to n_thr first so that fast_cbrt stays in its domain where the term is discarded.
@inline function _pbe_x_channel(f::PBEExchange, ρσ, σσ, c)
    thr = f.thresholds
    t = _pbe_x_term(f, _raise(ρσ, thr.density), _raise(σσ, thr.sigma_floor), c)
    return ifelse(value(ρσ) <= thr.density, zero(t), t)
end

# The seeds of `_exchange_seed_scales`, with each σ seed raised by `_pbe_x_sigma_seed`.
@inline function _seed_scales(f::PBEExchange, k::Val, ρ::R, σ::R) where {R}
    s = _exchange_seed_scales(f, k, ρ, σ)
    return (s[1], _pbe_x_sigma_seed(f, k, ρ, σ, s[2], _pbe_x_c3(R)))
end

# A channel at or below n_thr is discarded (`_pbe_x_channel`), so its σ seed is the default.
@inline function _seed_scales(f::PBEExchange, k::Val, ρ::NTuple{2, R}, σ::NTuple{3, R}) where {R}
    s = _exchange_seed_scales(f, k, ρ, σ)
    c = _pbe_x_c6(R)
    t = f.thresholds.density
    sa = ifelse(ρ[1] > t, _pbe_x_sigma_seed(f, k, ρ[1], σ[1], s[3], c), s[3])
    sb = ifelse(ρ[2] > t, _pbe_x_sigma_seed(f, k, ρ[2], σ[3], s[5], c), s[5])
    return (s[1], s[2], sa, s[4], sb)
end

# Whether the σ seed of `_pbe_x_sigma_seed` is raised in the type R: in Float32 only. Where P < L
# (`_coefficient_floor`) in Float64, σ ≥ (κ²c/μ)·n⁴/L, so each σ derivative of P/(1 + w), about
# P·n^(−j)·σ^(−k)·j!·k! (k ≥ 1, j + k ≤ K), is at most L²/((κ²c/μ)·n⁴)·n^(−K)·K!, below 1e-360 for
# n ≥ n_thr and K ≤ 10: those entries are below floatmin, and the raise would only cost time in the
# loop over points. In Float32 the same bound is about 5e-3 at n_thr and order 1.
@inline _pbe_x_raises(::Type{R}) where {R} = false
@inline _pbe_x_raises(::Type{Float32}) = true

# The σ seed of a channel (restricted: of the point) at the density ρ and σ, both raised as
# `_pbe_x_term` evaluates them, with the default seed s. P = ((κ²c/μ)·(n²/σ))·n² of the large form
# varies as σ^(−1), so its σ coefficients are those of `_coefficients_low` with a = 1, x = σ and
# w = P. Where one of orders 1 to K is below L (`_coefficient_floor`), P is below L·σ/s and its
# value is rounded or below the smallest subnormal, at a low density and a large σ, so that the σ
# entries lose their digits or are 0 at the default seed. The seed is then raised
# (`_raised_seed`, from log P) to at most the seed at which the order-K coefficient of the largest
# factor of `_pbe_x_term` that varies as σ^(−1) (T, (κc/μ)·T, w or P) reaches H = floatmax/2^(p+2),
# or at which n²·(s/σ)^K does: the division T = n²/σ forms the products of its order-(k − 1)
# coefficients with s, of that size. Elsewhere it is s. Where x ≤ 1 P is not used; there
# P ≥ κ·n^(4/3), above L for every n above n_thr, so the seed is s. Where `_pbe_x_raises(R)` is
# false the seed is s.
@inline function _pbe_x_sigma_seed(f::PBEExchange, ::Val{K}, ρ::R, σ::R, s::R, c::R) where {K, R}
    _pbe_x_raises(R) || return s
    n, g, k2, P = _pbe_x_seed_parts(f, ρ, σ, c)
    _coefficients_low(Val(K), one(R), s / g, P, _coefficient_floor(R)) || return s
    κ, μ = convert(R, value(f.κ)), convert(R, value(f.μ))
    ln = fast_log(n)
    lT = 2 * ln - fast_log(g)
    lc = fast_log(κ * c / μ)
    lP = fast_log(k2) + lT + 2 * ln
    lmax = max(2 * ln, lT + max(lc, zero(R)), lP, lT + lc + 2 * ln / 3)
    lH = fast_log(floatmax(R)) - (precision(R) + 2) * log(convert(R, 2))
    hi = g * fast_exp(clamp((lH - lmax) / K, -_seed_exp_bound(R), _seed_exp_bound(R)))
    return _raised_seed(Val(K), one(R), g, lP, s, hi)
end

# The density and σ of a channel raised as `_pbe_x_term` evaluates them, κ²c/μ and P of the large
# form, in R.
@inline function _pbe_x_seed_parts(f::PBEExchange, ρ::R, σ::R, c::R) where {R}
    thr = f.thresholds
    n = max(ρ, convert(R, thr.density))
    g = max(σ, convert(R, thr.sigma_floor))
    κ, μ = convert(R, value(f.κ)), convert(R, value(f.μ))
    k2 = κ^2 * c / μ
    return n, g, k2, (k2 * (n * n / g)) * (n * n)
end

# Whether `_pbe_x_sigma_seed` may raise the σ seed of a channel at the density ρ and σ: true
# wherever its test `_coefficients_low(Val(K), 1, s/g, P, L)` is, s the default seed. With a = 1 the
# coefficients are P·r^k, r = s/g. Where r ≥ 1 the test is P·r < L, so P < L, P = k2·n⁴/g; it is
# taken as (k2·n²)·(n²/(2L)) < g, with the factor 2 for the roundings and no division. r < 1 needs
# s < g, s = max(|σ|, c·n^(8/3), m) and g = max(σ, σ_floor): σ below the floor and c·n^(8/3) below
# σ_floor, n < (σ_floor/c)^(3/8), taken with the factor 2 (a constant of the loop over points).
@inline function _pbe_x_low(f::PBEExchange, ρ::R, σ::R, c::R) where {R}
    thr = f.thresholds
    fl = convert(R, thr.sigma_floor)
    n = max(ρ, convert(R, thr.density))
    g = max(σ, fl)
    κ, μ = convert(R, value(f.κ)), convert(R, value(f.μ))
    n2 = n * n
    small = (κ^2 * c / μ * n2) * (n2 * inv(2 * _coefficient_floor(R))) < g
    nc = 2 * fast_exp(convert(R, 3) / 8 * (fast_log(fl) - fast_log(c)))
    return _pbe_x_raises(R) & (small | ((σ < fl) & (n < nc)))
end

@inline _may_raise(::PBEExchange, ::Type{S}, ::Val{K}) where {S, K} = (K >= 1) & _pbe_x_raises(S)
# The test runs in a loop of its own: inside the loop at the default seeds it makes the array call
# slower than there.
@inline _test_in_loop(::PBEExchange{Float32}, ::Val) = false
@inline _default_seed_scales(f::PBEExchange, k::Val, ρ, σ) = _exchange_seed_scales(f, k, ρ, σ)
@inline _derivatives_default(f::PBEExchange, k::Val, ρ, σ) = _gga_derivatives_default(f, k, ρ, σ)

@inline function _seeds_raised(f::PBEExchange, k::Val, ρ::Real, σ::Real)
    R = _result_type(f, ρ, σ)
    return _pbe_x_low(f, convert(R, ρ), convert(R, σ), _pbe_x_c3(R))
end

# A channel at or below n_thr keeps its default seeds (`_seed_scales`), so it is not tested.
@inline function _seeds_raised(f::PBEExchange, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real})
    R = _result_type(f, ρ, σ)
    c = _pbe_x_c6(R)
    t = f.thresholds.density
    a, b = convert(R, ρ[1]), convert(R, ρ[2])
    return ((a > t) & _pbe_x_low(f, a, convert(R, σ[1]), c)) | ((b > t) & _pbe_x_low(f, b, convert(R, σ[3]), c))
end

"""
    _exchange_seed_scales(f, Val(K), ρ, σ)

The seed scales of a GGA exchange `f` whose energy is a sum of per-channel terms in the channel
density and the reduced gradient s_σ, each channel cut off at or below n_thr.

Restricted, σ is seeded at max(|σ|, r, m) with r = 4(3π²)^(2/3)·n_r^(8/3) at the raised density
n_r = max(n, n_thr), the σ at which s is 1, as each channel is seeded polarized. It equals the
default, at max(n, m), wherever the point is not cut off (n/2 > n_thr), and its cube root is that
of the energy at n_r.

Polarized, each channel is seeded at its own scales: the density at max(|n_σ|, n_thr, m) and σ_σσ
at max(|σ_σσ|, r, m) with r = 4(6π²)^(2/3)·n_σr^(8/3) at the raised channel n_σr = max(n_σ, n_thr),
the σ at which that channel's s is 1. e does not depend on σ_αβ, so its scale only needs to be
normal.
"""
@inline function _exchange_seed_scales(f::AbstractGGA, ::Val{K}, ρ::R, σ::R) where {K, R}
    m = _seed_minimum(R)
    t = convert(R, f.thresholds.density)
    return (_density_seed(f, ρ, m), max(abs(σ), _pbe_x_c3(R) * _pow8(fast_cbrt(max(ρ, t))), m))
end

@inline function _exchange_seed_scales(f::AbstractGGA, ::Val{K}, ρ::NTuple{2, R}, σ::NTuple{3, R}) where {K, R}
    m = _seed_minimum(R)
    t = convert(R, f.thresholds.density)
    c = _pbe_x_c6(R)
    @inline r(x) = c * _pow8(fast_cbrt(max(x, t)))
    return (
        _density_seed(f, ρ[1], m), _density_seed(f, ρ[2], m),
        max(abs(σ[1]), r(ρ[1]), m), max(abs(σ[2]), m), max(abs(σ[3]), r(ρ[2]), m),
    )
end

# Measured: in pure Float32 every output of orders 0 to 3 stays within its bound up to n_max and
# s² = 2^127, the limit at order 2 (orders 0 to 2 are always evaluated in Float32).
# From order 4 the factors j/s of `derivatives` overflow for a σ seeded at floatmin(Float32),
# the scale of σ_σσ in a channel near n_thr, where r(n_σ) is below floatmin; such orders are
# evaluated in Float64.
_float32_max_order(::Type{<:PBEExchange}) = 3

"""
    _pbe_x_s2_max(R, Val(K))

s²_max(R, K), the largest reduced gradient s_σ² of a channel (restricted: s²) that `pbe_x` accepts
at order `K` in the type `R`, a power of two: `2^_PBE_X_S2_EXPONENT_FLOAT32[K + 1]` in Float32,
`2^_PBE_X_S2_EXPONENT_FLOAT64[K + 1]` in Float64 and the other types. Each is measured as the
largest power of two at which every output at order `K` is within its bound against BigFloat over
the splits of `_lda_density_max` up to n_max, at every power of two (step 1 in the exponent), with
the errors of the tests (per entry against the largest normalized Taylor coefficient of its order).
It is the largest power of two below floatmax(R) at every measured order. Orders above 10 are not
measured and take the order-10 value.
"""
_pbe_x_s2_max(::Type{R}, ::Val{K}) where {R, K} = ldexp(one(R), _PBE_X_S2_EXPONENT_FLOAT64[min(K, 10) + 1])
_pbe_x_s2_max(::Type{Float32}, ::Val{K}) where {K} = ldexp(1.0f0, _PBE_X_S2_EXPONENT_FLOAT32[min(K, 10) + 1])

const _PBE_X_S2_EXPONENT_FLOAT32 = (127, 127, 127, 127, 127, 127, 127, 127, 127, 127, 127)
const _PBE_X_S2_EXPONENT_FLOAT64 = (1023, 1023, 1023, 1023, 1023, 1023, 1023, 1023, 1023, 1023, 1023)

_check_gga_domain(f::PBEExchange, k::Val, ρ::Real, σ::Real) = _check_exchange_domain(f, k, ρ, σ)
_check_gga_domain(f::PBEExchange, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) = _check_exchange_domain(f, k, ρ, σ)
@inline _gga_domain_ok(f::PBEExchange, k::Val, ρ::Real, σ::Real) = _exchange_domain_ok(f, k, ρ, σ)
@inline _gga_domain_ok(f::PBEExchange, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) = _exchange_domain_ok(f, k, ρ, σ)
_exchange_s2_max(::PBEExchange, ::Type{R}, k::Val) where {R} = _pbe_x_s2_max(R, k)

# The domain check and predicate of a per-channel GGA exchange: n_max of `_gga_density_max(f, …)` and
# s²_max of `_exchange_s2_max(f, …)` for each channel above n_thr (restricted: n/2 > n_thr).
function _check_exchange_domain(f::AbstractGGA, ::Val{K}, ρ::Real, σ::Real) where {K}
    R = _domain_type(f, (ρ, σ))
    n = convert(R, ρ)
    _check_gga_density_max(f, Val(K), n)
    n / 2 > f.thresholds.density || return nothing
    _check_reduced_gradient(:s², _pbe_x_s2(n, convert(R, σ), _pbe_x_c3(R)), _exchange_s2_max(f, R, Val(K)), Val(K))
    return nothing
end

function _check_exchange_domain(f::AbstractGGA, ::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) where {K}
    R = _domain_type(f, (ρ..., σ...))
    a, b = convert(R, ρ[1]), convert(R, ρ[2])
    _check_gga_density_max(f, Val(K), a + b)
    c, m, t = _pbe_x_c6(R), _exchange_s2_max(f, R, Val(K)), f.thresholds.density
    a > t && _check_reduced_gradient(:s²_α, _pbe_x_s2(a, convert(R, σ[1]), c), m, Val(K))
    b > t && _check_reduced_gradient(:s²_β, _pbe_x_s2(b, convert(R, σ[3]), c), m, Val(K))
    return nothing
end

@inline function _exchange_domain_ok(f::AbstractGGA, ::Val{K}, ρ::Real, σ::Real) where {K}
    R = _domain_type(f, (ρ, σ))
    n = convert(R, ρ)
    s2 = _pbe_x_s2_unchecked(n, convert(R, σ), _pbe_x_c3(R))
    return !(n > _gga_density_max(f, R, Val(K))) & (!(n / 2 > f.thresholds.density) | !(s2 > _exchange_s2_max(f, R, Val(K))))
end

@inline function _exchange_domain_ok(f::AbstractGGA, ::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) where {K}
    R = _domain_type(f, (ρ..., σ...))
    a, b = convert(R, ρ[1]), convert(R, ρ[2])
    c, m, t = _pbe_x_c6(R), _exchange_s2_max(f, R, Val(K)), f.thresholds.density
    oka = !(a > t) | !(_pbe_x_s2_unchecked(a, convert(R, σ[1]), c) > m)
    okb = !(b > t) | !(_pbe_x_s2_unchecked(b, convert(R, σ[3]), c) > m)
    return !(a + b > _gga_density_max(f, R, Val(K))) & oka & okb
end

# s² = σ/(c·n^(8/3)) as (√σ/(√c·n^(4/3)))², for a density above n_thr.
@inline function _pbe_x_s2(n, σ, c)
    r = sqrt(σ) / (sqrt(c) * _pow43(n))
    return r * r
end

# `_pbe_x_s2` with the square roots of `abs` of their arguments, which throws for no input; it equals
# `_pbe_x_s2` for σ ≥ 0.
@inline function _pbe_x_s2_unchecked(n, σ, c)
    r = fast_sqrt(abs(σ)) / (fast_sqrt(abs(c)) * _pow43(n))
    return r * r
end
