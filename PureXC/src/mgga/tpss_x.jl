# Tao–Perdew–Staroverov–Scuseria exchange, from the spec `mgga/mgga_x_tpss.md`. Equation labels
# (E1)–(E5), forms 1–4 and rules 1–6 are those of the spec.

"""
    TPSSExchange{T}(κ, μ, c, e, b, thresholds, tau_threshold)

Tao–Perdew–Staroverov–Scuseria exchange, Libxc's `mgga_x_tpss`, with the parameters `κ`, `μ`, `c`,
`e` and `b` of the enhancement factor in the number type `T`, and the thresholds and the τ
threshold in its value type (`T` itself, or the coefficient type of a `Taylor` number type, so that
a parameter can be a series variable). A plain parameter given for a `Taylor` number type is a
constant series. Throws an `ArgumentError` for parameters outside the domain of the spec: κ > 0,
μ > 0, c ≥ 0, 0 ≤ b < 4, e ≥ (73/320)², [max(0, 73/1296 − 100/(6561κ))]² ≤ (40/81)eμ, all
finite. Built by [`tpss_x`](@ref).
"""
struct TPSSExchange{T, V} <: AbstractMGGA{T}
    κ::T
    μ::T
    c::T
    e::T
    b::T
    thresholds::Thresholds{V}
    tau_threshold::V
    function TPSSExchange{T}(κ, μ, c, e, b, thresholds, tau_threshold) where {T}
        p = map(x -> _to_number_type(T, x), (κ, μ, c, e, b))
        _check_tpss_x_parameters(map(value, p)...)
        return new{T, _value_type(T)}(p..., thresholds, tau_threshold)
    end
end

"""
    tpss_x(T = Float64)

TPSS exchange, Libxc's `mgga_x_tpss`: κ = 0.804, μ = 0.21951, c = 1.59096, e = 1.537 and b = 0.40,
with the default thresholds (n_thr = 1e-15, σ_thr = 1.0000000000000027e-20, τ_thr = 1e-20), in the
number type `T`. In BigFloat the parameters are these decimals (to 256 bits), in other types their
Float64 values converted.
"""
tpss_x(::Type{T} = Float64) where {T} = TPSSExchange{T}(
    _tpss_x_params(T)...,
    default_thresholds(T, 1.0e-15, 1.0000000000000027e-20, 2.220446049250313e-16),
    convert(_value_type(T), 1.0e-20),
)

# κ, μ, c, e and b of spec section 5.
_tpss_x_params(::Type{T}) where {T} = (0.804, 0.21951, 1.59096, 1.537, 0.4)
_tpss_x_params(::Type{BigFloat}) = (big"0.804", big"0.21951", big"1.59096", big"1.537", big"0.4")

# The parameter domain of spec section 7: κ > 0, μ > 0, c ≥ 0, 0 ≤ b < 4, (P1) and (P2), every
# parameter finite. (P1)–(P2) with c ≥ 0 keep x ≥ 0, so that F_x = 1 + κx/(κ + x) has no pole; b < 4
# keeps the root of (E3) positive.
function _check_tpss_x_parameters(κ, μ, c, e, b)
    all(isfinite, (κ, μ, c, e, b)) || _throw_input(lazy"xc: TPSS exchange parameters must be finite, got κ = $κ, μ = $μ, c = $c, e = $e, b = $b")
    κ > 0 || _throw_input(lazy"xc: TPSS exchange needs κ > 0, got κ = $κ")
    μ > 0 || _throw_input(lazy"xc: TPSS exchange needs μ > 0, got μ = $μ")
    c >= 0 || _throw_input(lazy"xc: TPSS exchange needs c ≥ 0, got c = $c")
    0 <= b < 4 || _throw_input(lazy"xc: TPSS exchange needs 0 ≤ b < 4, got b = $b")
    R = typeof(float(e))
    e >= (convert(R, 73) / 320)^2 || _throw_input(lazy"xc: TPSS exchange needs e ≥ (73/320)², got e = $e")
    δ = max(zero(R), convert(R, 73) / 1296 - 100 / (6561 * convert(R, κ)))
    δ^2 <= 40 * e * μ / 81 ||
        _throw_input(lazy"xc: TPSS exchange needs [max(0, 73/1296 − 100/(6561κ))]² ≤ (40/81)·e·μ, got κ = $κ, μ = $μ, e = $e")
    return nothing
end

kind(::TPSSExchange) = :exchange

_with_number_type(f::TPSSExchange, ::Type{S}) where {S} = TPSSExchange{S}(
    convert(S, f.κ), convert(S, f.μ), convert(S, f.c), convert(S, f.e), convert(S, f.b),
    _thresholds_in(S, f.thresholds), convert(_value_type(S), f.tau_threshold),
)

# `tpss_x` built in S where `f` holds its parameters (`_widened`).
@inline function _widened(f::TPSSExchange, ::Type{S}) where {S}
    d = tpss_x(_number_type(f))
    (f.κ, f.μ, f.c, f.e, f.b) === (d.κ, d.μ, d.c, d.e, d.b) || return _with_number_type(f, S)
    w = tpss_x(S)
    return TPSSExchange{S}(w.κ, w.μ, w.c, w.e, w.b, _thresholds_in(S, f.thresholds), convert(_value_type(S), f.tau_threshold))
end

# The rational and derived constants of (E1)–(E5), in 256-bit BigFloat, and rounded once to Float64
# and Float32 at load: 10/81, 146/2025, 73/405, (3/4)(3/π)^(1/3), (3/4)(6/π)^(1/3), and, for k = 3
# (restricted) and k = 6 (each channel of (E5)), 1/(4(kπ²)^(2/3)) of p and (3/10)(kπ²)^(2/3) of
# τ_unif.
const _TPSS_X_EXACT = setprecision(BigFloat, 256) do
    π2 = big(π)^2
    (
        big(10) / 81, big(146) / 2025, big(73) / 405,
        3 * cbrt(3 / big(π)) / 4, 3 * cbrt(6 / big(π)) / 4,
        1 / (4 * cbrt(3 * π2)^2), 1 / (4 * cbrt(6 * π2)^2),
        3 * cbrt(3 * π2)^2 / 10, 3 * cbrt(6 * π2)^2 / 10,
    )
end
const _TPSS_X_FLOAT64 = map(Float64, _TPSS_X_EXACT)
const _TPSS_X_FLOAT32 = map(Float32, _TPSS_X_EXACT)
@inline _tpss_x_constants(::Type{R}) where {R} = map(x -> convert(R, x), _TPSS_X_EXACT)
@inline _tpss_x_constants(::Type{Float64}) = _TPSS_X_FLOAT64
@inline _tpss_x_constants(::Type{Float32}) = _TPSS_X_FLOAT32

# n^(4/3)·F_x of (E1)–(E4) at the density n, σ and τ after rules 3 and 4, with the constants of
# k = 3 (restricted, `Val(true)`) or k = 6 (a channel of (E5), `Val(false)`). One cube root of n
# gives n^(4/3) and n^(5/3); p = σ/(4(kπ²)^(2/3)·n^(8/3)) is formed as σ·((q·c)·q) with
# q = n^(−4/3), so that no power of n beyond n^(±4/3) is formed (n^(8/3) is below floatmin(Float32)
# at n_thr). In Float32, (q·c)·q lies between 1.2e-38 (n = 2^45, the largest accepted density) and
# 2.7e38 (n = n_thr), normal and finite, and σ·((q·c)·q) is p, at most s²_max of the domain: no
# intermediate overflows (σ·q does, at σ near floatmax(Float32) and n below 1).

@inline function _tpss_x_term(f::TPSSExchange, n, σ, τ, ::Val{X}) where {X}
    κ, μ, c, e, b = f.κ, f.μ, f.c, f.e, f.b
    k10_81, k146, k73, _, _, cp3, cp6, cu3, cu6 = _tpss_x_constants(typeof(value(n)))
    cp, cu = X ? (cp3, cu3) : (cp6, cu6)
    m = fast_cbrt(n)
    n43 = n * m
    q = inv(n43)
    p = σ * ((q * cp) * q)
    U = cu * (n43 * m)
    iU = inv(U)
    iτ = inv(τ)
    τW = σ / (8 * n)
    d = τ - τW
    # Form 1: α and α − 1 from τ − τ^W directly.
    α = d * iU
    dU = d - U
    αm1 = dU * iU
    z = τW * iτ
    r = U * iτ
    # (E3): q̃_b = (9/20)·g + 2p/3 with g = (α − 1)/[1 + bα(α − 1)]^(1/2). For α − 1 > 1, g is formed
    # as [b + v(b + v)]^(−1/2) with v = 1/(α − 1): the quotient form's derivatives in α are
    # differences of two terms larger than the result by about 2α. v is formed as τ_unif/(τ − τ^W −
    # τ_unif): as the inverse of α − 1, a series in n^(−5/3), its high derivatives in n would be
    # differences of larger terms (1e8 at order 9 for α = 1e4).
    # Only the branch taken is evaluated: v is not formed below α − 1 = 1, and the quotient form is not
    # formed above it. Both branches have the series type of α.
    g = if value(αm1) > 1
        v = U * inv(dU)
        inv(fast_sqrt(b + v * (b + v)))
    else
        αm1 / fast_sqrt(1 + (b * α) * αm1)
    end
    qb = (9 * g) / 20 + (2 * p) / 3
    # Form 2: [½(3z/5)² + ½p²]^(1/2) = p·[½(1 + r²)]^(1/2), r = τ_unif/τ = (3/5)z/p. For r > 1 it
    # is (3z/5)·[½(1 + t²)]^(1/2) with t = 1/r = τ/τ_unif, so that r² is not formed where it may
    # overflow (Float32 at τ = τ_thr). Both are p, or z, times a function of n and τ. p + 0z has
    # the series type of z (z varies with τ, p does not), so that both branches have one type.
    big_r = value(r) > 1
    t = ifelse(big_r, τ * iU, r)
    root = ifelse(big_r, (3 * z) / 5, p + zero(z)) * fast_sqrt((1 + t * t) / 2)
    z2 = z * z
    se = fast_sqrt(e)
    w = 1 + z2
    # (E4) with each term divided by h² = (1 + √e·p)² before it is summed, through u = 1/h and
    # t = p/h (at most 1/√e): x = [10/81 + cz²/(1 + z²)²]·p·u² + ((10/81)²/κ)·t² + eμ·p·t²
    # + (q̃_b·u)·[(146/2025)·q̃_b·u − (73/405)·root·u] + 2√e(10/81)(9/25)·z²·u². No term exceeds
    # about μp, so that nothing overflows short of p itself (p³ overflows Float64 at p ≈ 5.6e102).
    # Every product is binary (a product of more than two series is an out-of-line fold).
    u = inv(1 + se * p)
    t2 = (p * u) * (p * u)
    qu = qb * u
    x = ((((k10_81 + (c * z2) / (w * w)) * (p * u)) * u + ((k10_81 * k10_81) / κ) * t2) + ((e * μ) * p) * t2) +
        (qu * (k146 * qu - k73 * (root * u)) + ((((2 * se) * k10_81) * 9 / 25) * z2) * (u * u))
    # Form 3: F_x = 1 + κx/(κ + x) for x ≤ κ, and (1 + κ) − κ²/(κ + x) above, whose derivatives in x
    # are not differences of terms larger than the result by about x/κ. One division serves both.
    y = inv(κ + x)
    small_x = value(x) <= value(κ)
    return n43 * ifelse(small_x, 1 + (κ * x) * y, (1 + κ) - (κ * κ) * y)
end

# (E1): e(n, σ, τ) = −(3/4)(3/π)^(1/3)·n^(4/3)·F_x after rules 3 and 4. The density is raised to
# n_thr only to keep fast_cbrt in its domain; every point that the raise moves is cut off.
@inline function _energy_density(f::TPSSExchange, ρ, σ, τ)
    R = typeof(value(ρ))
    n = _raise(ρ, f.thresholds.density)
    g, t = _mgga_floors(f, n, σ, τ)
    return -_tpss_x_constants(R)[4] * _tpss_x_term(f, n, g, t, Val(true))
end

# (E5): e = −(3/4)(6/π)^(1/3)·Σ_σ n_σ^(4/3)·F_x(p_σ, z_σ, α_σ), each channel from its own n_σ, σ_σσ
# and τ_σ (form 4); σ_αβ does not enter.
@inline function _energy_density(f::TPSSExchange, ρ::Tuple, σ::Tuple, τ::Tuple)
    return _tpss_x_channel(f, ρ[1], σ[1], τ[1]) + _tpss_x_channel(f, ρ[2], σ[3], τ[2])
end

# A channel's term of (E5) with its prefactor, or zero for n_σ ≤ n_thr (rule 2), after rules 3 and 4.
@inline function _tpss_x_channel(f::TPSSExchange, ρσ, σσ, τσ)
    R = typeof(value(ρσ))
    n = _raise(ρσ, f.thresholds.density)
    g, t = _mgga_floors(f, n, σσ, τσ)
    v = -_tpss_x_constants(R)[5] * _tpss_x_term(f, n, g, t, Val(false))
    return ifelse(_mgga_channel_cut(f, ρσ), zero(v), v)
end

# Rule 2 restricted: n_α = n_β = n/2, so a channel at or below n_thr leaves nothing; this includes
# rule 1.
@inline _cutoff(f::TPSSExchange, ρ::Real, σ::Real, τ::Real) = ρ / 2 <= f.thresholds.density
@inline _cutoff(f::TPSSExchange, ρ::Tuple, σ::Tuple, τ::Tuple) = _mgga_total_cut(f, ρ)

# The seeds of a density n, its σ and its τ (restricted: the point; polarized: one channel), with
# the density raised to n_thr and k as in `_tpss_x_term`: the density at max(|n|, n_thr, m); τ at
# max(|τ|, τ_thr, m), the τ at which it is evaluated after rule 3, since e varies with τ through
# z ∝ 1/τ and τ_unif/τ; σ at max(g, min(4(kπ²)^(2/3)·n^(8/3), c), m) with c = 8nτ_r the cap of rule 4
# and g = min(|σ|, c): the σ at which it is evaluated after the cap, or the σ at which p is 1 or z
# is 1, whichever is smaller. The seeds of a capped point are those of the point (8nτ_r, τ), so its
# outputs are those at the capped σ bit for bit.
@inline function _tpss_x_seeds(f::TPSSExchange, n::R, σ::R, τ::R, ::Val{X}) where {R, X}
    m = _seed_minimum(R)
    nr = max(n, convert(R, f.thresholds.density))
    τr = max(τ, convert(R, f.tau_threshold))
    cp = _tpss_x_constants(R)[X ? 6 : 7]
    sp = _pow8(fast_cbrt(nr)) / cp
    c = (8 * nr) * τr
    return (_density_seed(f, n, m), max(min(abs(σ), c), min(sp, c), m), max(abs(τ), τr, m))
end

@inline function _seed_scales(f::TPSSExchange, ::Val{K}, ρ::R, σ::R, τ::R) where {K, R}
    return _tpss_x_seeds(f, ρ, σ, τ, Val(true))
end

@inline function _seed_scales(f::TPSSExchange, ::Val{K}, ρ::NTuple{2, R}, σ::NTuple{3, R}, τ::NTuple{2, R}) where {K, R}
    a = _tpss_x_seeds(f, ρ[1], σ[1], τ[1], Val(false))
    b = _tpss_x_seeds(f, ρ[2], σ[3], τ[2], Val(false))
    return (a[1], b[1], a[2], max(abs(σ[2]), _seed_minimum(R)), b[2], a[3], b[3])
end

# Polarized derivatives. Each channel's term of (E5) depends on that channel's n_σ, σ_σσ and τ_σ
# alone, so it is formed as a series in those three variables (10 coefficients at order 2), and the
# derivatives over the seven inputs are merged from the two (`_tpss_x_merge`): every derivative that
# mixes the channels or involves σ_αβ is an exact zero.
@inline function _derivatives_at(f::TPSSExchange, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, τ::NTuple{2, Real})
    r, g, t = _mgga_point(_result_type(f, ρ, σ, τ), ρ, σ, τ)
    return _tpss_x_polarized(f, k, r, g, t, _seed_scales(f, k, r, g, t))
end

@inline _derivatives_default(f::TPSSExchange, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, τ::NTuple{2, Real}) =
    (_derivatives_at(f, k, ρ, σ, τ), false)

@inline function _tpss_x_polarized(f::TPSSExchange, ::Val{K}, r::NTuple{2, R}, g::NTuple{3, R}, t::NTuple{2, R}, s::NTuple{7, R}) where {K, R}
    a = _seed(Val(K), (r[1], g[1], t[1]), (s[1], s[3], s[6]))
    b = _seed(Val(K), (r[2], g[3], t[2]), (s[2], s[5], s[7]))
    da = derivatives(_tpss_x_channel(f, a...), (inv(s[1]), inv(s[3]), inv(s[6])))
    db = derivatives(_tpss_x_channel(f, b...), (inv(s[2]), inv(s[5]), inv(s[7])))
    d = _tpss_x_merge(Val(K), da, db)
    cut = _mgga_total_cut(f, r)
    return _outputs(Val(K), Val(2), Val(3), Val(2), ntuple(i -> ifelse(cut, zero(d[i]), d[i]), Val(length(d))))
end

# The derivatives over the seven inputs (ρα, ρβ, σαα, σαβ, σββ, τα, τβ), in
# `multi_indices(Val(7), Val(K))` order, from those of the α channel (a, over (ρα, σαα, τα)) and the
# β channel (b, over (ρβ, σββ, τβ)).
@generated function _tpss_x_merge(::Val{K}, a::Tuple, b::Tuple) where {K}
    pos = Dict(α => j for (j, α) in enumerate(PureTaylor.multi_indices(Val(3), Val(K))))
    terms = map(PureTaylor.multi_indices(Val(7), Val(K))) do α
        if all(iszero, α)
            :(a[$(pos[(0, 0, 0)])] + b[$(pos[(0, 0, 0)])])
        elseif all(iszero, (α[2], α[4], α[5], α[7]))
            :(a[$(pos[(α[1], α[3], α[6])])])
        elseif all(iszero, (α[1], α[3], α[4], α[6]))
            :(b[$(pos[(α[2], α[5], α[7])])])
        else
            :(zero(a[1]))
        end
    end
    return Expr(:tuple, terms...)
end

# Measured per entry by `test/scans/point_float32_order.jl` (`mgga`): in pure Float32 every entry of
# order 0 stays within its bound, and at order 1 entries of 38 of the 966 points of `TPSSReference.sweep`
# exceed theirs. vsigma, up to 6.5 times its bound: its p-derivative is the difference of the
# derivatives of the numerator and of (1 + √e·p)² in (E4), each larger than the result (at α ≫ 1,
# where q̃_b² gives x a part that p does not scale). vtau, up to 1.5e5 times: at τ = τ_thr and
# n ≥ 500, τ^W = σ/(8n) is subnormal in Float32 and z inherits its rounding. Orders from 1 are
# evaluated in Float64.
_float32_max_order(::Type{<:TPSSExchange}) = 0

"""
    _tpss_x_s2_max(R, Val(K))

s²_max(R, K), the largest reduced gradient s² (restricted) or s_σ² (each channel of (E5)) that
`tpss_x` accepts at order `K` in the type `R`, a power of two: `2^_TPSS_X_S2_EXPONENT_FLOAT32[K + 1]`
in Float32, `2^_TPSS_X_S2_EXPONENT_FLOAT64[K + 1]` in Float64 and the other types. s² is that of σ
after rules 3 and 4. Measured by `test/scans/mgga_domain.jl` as the largest power of two (step 4 in
the exponent) at which every output at order `K` is within its bound against BigFloat, restricted
and polarized, the smaller of the two at each order. Orders above 10 take the order-10 value.
"""
_tpss_x_s2_max(::Type{R}, ::Val{K}) where {R, K} = ldexp(one(R), _TPSS_X_S2_EXPONENT_FLOAT64[min(K, 10) + 1])
_tpss_x_s2_max(::Type{Float32}, ::Val{K}) where {K} = ldexp(1.0f0, _TPSS_X_S2_EXPONENT_FLOAT32[min(K, 10) + 1])

const _TPSS_X_S2_EXPONENT_FLOAT32 = (124, 124, 124, 124, 124, 124, 20, 20, 16, 12, 8)
const _TPSS_X_S2_EXPONENT_FLOAT64 = (1020, 1020, 60, 60, 60, 60, 28, 24, 20, 16, 12)

# s² of a density n (restricted, or one channel) at σ after rules 3 and 4, with the p constant c of
# `_pbe_x_c3` or `_pbe_x_c6`, from square roots of `abs` so that it throws for no input.
@inline function _tpss_x_s2(f::TPSSExchange, n::R, σ::R, τ::R, c::R) where {R}
    nr = max(n, convert(R, f.thresholds.density))
    g = min(max(abs(σ), convert(R, f.thresholds.sigma_floor)), (8 * nr) * max(abs(τ), convert(R, f.tau_threshold)))
    return _pbe_x_s2_unchecked(nr, g, c)
end

# The domain of section 7 with the measured limits: n_max of the family and s²_max of
# `_tpss_x_s2_max` for each channel above n_thr (restricted: n/2 > n_thr).
function _check_mgga_domain(f::TPSSExchange, ::Val{K}, ρ::Real, σ::Real, τ::Real) where {K}
    R = _domain_type(f, (ρ, σ, τ))
    n = convert(R, ρ)
    m = _mgga_density_max(f, R, Val(K))
    n > m && _throw_input(lazy"xc: total density n = $n exceeds $m, the largest a meta-GGA accepts at order $K in $R")
    n / 2 > f.thresholds.density || return nothing
    _check_reduced_gradient(:s², _tpss_x_s2(f, n, convert(R, σ), convert(R, τ), _pbe_x_c3(R)), _tpss_x_s2_max(R, Val(K)), Val(K))
    return nothing
end

function _check_mgga_domain(f::TPSSExchange, ::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, τ::NTuple{2, Real}) where {K}
    R = _domain_type(f, (ρ..., σ..., τ...))
    a, b = convert(R, ρ[1]), convert(R, ρ[2])
    m = _mgga_density_max(f, R, Val(K))
    a + b > m && _throw_input(lazy"xc: total density n = $(a + b) exceeds $m, the largest a meta-GGA accepts at order $K in $R")
    c, s, t = _pbe_x_c6(R), _tpss_x_s2_max(R, Val(K)), f.thresholds.density
    a > t && _check_reduced_gradient(:s²_α, _tpss_x_s2(f, a, convert(R, σ[1]), convert(R, τ[1]), c), s, Val(K))
    b > t && _check_reduced_gradient(:s²_β, _tpss_x_s2(f, b, convert(R, σ[3]), convert(R, τ[2]), c), s, Val(K))
    return nothing
end

@inline function _mgga_domain_ok(f::TPSSExchange, ::Val{K}, ρ::Real, σ::Real, τ::Real) where {K}
    R = _domain_type(f, (ρ, σ, τ))
    n = convert(R, ρ)
    s2 = _tpss_x_s2(f, n, convert(R, σ), convert(R, τ), _pbe_x_c3(R))
    return !(n > _mgga_density_max(f, R, Val(K))) & (!(n / 2 > f.thresholds.density) | (s2 <= _tpss_x_s2_max(R, Val(K))))
end

@inline function _mgga_domain_ok(f::TPSSExchange, ::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, τ::NTuple{2, Real}) where {K}
    R = _domain_type(f, (ρ..., σ..., τ...))
    a, b = convert(R, ρ[1]), convert(R, ρ[2])
    c, s, t = _pbe_x_c6(R), _tpss_x_s2_max(R, Val(K)), f.thresholds.density
    oka = !(a > t) | (_tpss_x_s2(f, a, convert(R, σ[1]), convert(R, τ[1]), c) <= s)
    okb = !(b > t) | (_tpss_x_s2(f, b, convert(R, σ[3]), convert(R, τ[2]), c) <= s)
    return !(a + b > _mgga_density_max(f, R, Val(K))) & oka & okb
end
