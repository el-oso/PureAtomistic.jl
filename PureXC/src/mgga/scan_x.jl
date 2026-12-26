# SCAN exchange of Sun, Ruzsinszky and Perdew, from the spec `mgga/mgga_x_scan.md`. Equation labels
# (E1)–(E6) and rules 1–9 are those of the spec.

"""
    SCANExchange{T}(c1, c2, d, k1, thresholds, tau_threshold)

SCAN exchange, Libxc's `mgga_x_scan`, with the parameters `c1`, `c2` and `d` of the switching
function and `k1` of h_x¹ in the number type `T`, and the thresholds and the τ threshold in its
value type (`T` itself, or the coefficient type of a `Taylor` number type, so that a parameter can be
a series variable). b₄ = μ_AK²/k₁ − 1606/18225 − b₁² is formed from `k1`. Throws an `ArgumentError`
unless c₁, c₂, d and k₁ are positive and finite. Built by [`scan_x`](@ref).
"""
struct SCANExchange{T, V} <: AbstractMGGA{T}
    c1::T
    c2::T
    d::T
    k1::T
    b4::T
    thresholds::Thresholds{V}
    tau_threshold::V
    function SCANExchange{T}(c1, c2, d, k1, thresholds, tau_threshold) where {T}
        p = map(x -> _to_number_type(T, x), (c1, c2, d, k1))
        _check_scan_x_parameters(map(value, p)...)
        return new{T, _value_type(T)}(p..., _scan_x_b4(p[4]), thresholds, tau_threshold)
    end
end

"""
    scan_x(T = Float64)

SCAN exchange, Libxc's `mgga_x_scan`: c₁ = 0.667, c₂ = 0.8, d = 1.24 and k₁ = 0.065, with the default
thresholds (n_thr = 1e-15, σ_thr = 1.0000000000000027e-20, τ_thr = 1e-20), in the number type `T`. In
BigFloat the parameters are these decimals (to 256 bits), in other types their Float64 values
converted.
"""
scan_x(::Type{T} = Float64) where {T} = SCANExchange{T}(
    _scan_x_params(T)...,
    default_thresholds(T, 1.0e-15, 1.0000000000000027e-20, 2.220446049250313e-16),
    convert(_value_type(T), 1.0e-20),
)

# c₁, c₂, d and k₁ of spec section 5.
_scan_x_params(::Type{T}) where {T} = (0.667, 0.8, 1.24, 0.065)
_scan_x_params(::Type{BigFloat}) = (big"0.667", big"0.8", big"1.24", big"0.065")

# Section 7: c₁, c₂, d, k₁ > 0 and finite.
function _check_scan_x_parameters(c1, c2, d, k1)
    all(isfinite, (c1, c2, d, k1)) || _throw_input(lazy"xc: SCAN exchange parameters must be finite, got c1 = $c1, c2 = $c2, d = $d, k1 = $k1")
    c1 > 0 || _throw_input(lazy"xc: SCAN exchange needs c1 > 0, got c1 = $c1")
    c2 > 0 || _throw_input(lazy"xc: SCAN exchange needs c2 > 0, got c2 = $c2")
    d > 0 || _throw_input(lazy"xc: SCAN exchange needs d > 0, got d = $d")
    k1 > 0 || _throw_input(lazy"xc: SCAN exchange needs k1 > 0, got k1 = $k1")
    return nothing
end

kind(::SCANExchange) = :exchange

_with_number_type(f::SCANExchange, ::Type{S}) where {S} = SCANExchange{S}(
    convert(S, f.c1), convert(S, f.c2), convert(S, f.d), convert(S, f.k1),
    _thresholds_in(S, f.thresholds), convert(_value_type(S), f.tau_threshold),
)

# `scan_x` built in S where `f` holds its parameters (`_widened`).
@inline function _widened(f::SCANExchange, ::Type{S}) where {S}
    d = scan_x(_number_type(f))
    (f.c1, f.c2, f.d, f.k1) === (d.c1, d.c2, d.d, d.k1) || return _with_number_type(f, S)
    w = scan_x(S)
    return SCANExchange{S}(w.c1, w.c2, w.d, w.k1, _thresholds_in(S, f.thresholds), convert(_value_type(S), f.tau_threshold))
end

# The rational and derived constants of (E1)–(E6), in 256-bit BigFloat, rounded once to Float64 and
# Float32 at load: h_x⁰, a₁, μ_AK = 10/81, b₁ = (511/13500)/(2b₂), b₂ = √(5913/405000), b₃, μ_AK²,
# 1606/18225 + b₁², b₄ at the default k₁ = 0.065, (3/4)(3/π)^(1/3) and (3/4)(6/π)^(1/3) of (E1) and
# (E6), and for k = 3 (restricted) and k = 6 (each channel of (E6)) 1/(4(kπ²)^(2/3)) of p and
# 1/((3/10)(kπ²)^(2/3)) of 1/τ_unif, then 5/3 = (4(kπ²)^(2/3))/(8·(3/10)(kπ²)^(2/3)) for either k.
const _SCAN_X_EXACT = setprecision(BigFloat, 256) do
    π2 = big(π)^2
    μ = big(10) / 81
    b2 = sqrt(big(5913) / 405000)
    b1 = (big(511) / 13500) / (2 * b2)
    c4 = big(1606) / 18225 + b1^2
    (;
        h0 = big"1.174", a1 = big"4.9479", μ, b1, b2, b3 = big"0.5", μ2 = μ^2, c4, b4 = μ^2 / big"0.065" - c4,
        cx3 = 3 * cbrt(3 / big(π)) / 4, cx6 = 3 * cbrt(6 / big(π)) / 4,
        ip3 = 1 / (4 * cbrt(3 * π2)^2), ip6 = 1 / (4 * cbrt(6 * π2)^2),
        it3 = 10 / (3 * cbrt(3 * π2)^2), it6 = 10 / (3 * cbrt(6 * π2)^2), k53 = big(5) / 3,
    )
end
const _SCAN_X_FLOAT64 = map(Float64, _SCAN_X_EXACT)
const _SCAN_X_FLOAT32 = map(Float32, _SCAN_X_EXACT)
@inline _scan_x_constants(::Type{R}) where {R} = map(x -> convert(R, x), _SCAN_X_EXACT)
@inline _scan_x_constants(::Type{Float64}) = _SCAN_X_FLOAT64
@inline _scan_x_constants(::Type{Float32}) = _SCAN_X_FLOAT32

# b₄ of section 5 from k₁: the constant rounded once at the default k₁ of the type, μ_AK²/k₁ −
# (1606/18225 + b₁²) otherwise.
@inline function _scan_x_b4(k1)
    R = typeof(value(k1))
    c = _scan_x_constants(R)
    k1 isa Real && !(k1 isa Taylor) && k1 == convert(R, _scan_x_params(R)[4]) && return convert(typeof(k1), c.b4)
    return c.μ2 / k1 - c.c4
end

# (E3) with rule 7: g_x = −expm1(−a₁p^(−1/4)), and g_x = 1 with every p-derivative zero where
# a₁p^(−1/4) > X; p is replaced by 1 there, so that p^(−1/4) stays finite at the σ floor.
@inline function _scan_gx(p, a1, X)
    R = typeof(value(p))
    ip = inv(value(p))
    q0 = fast_sqrt(fast_sqrt(ip))
    cut = !(a1 * q0 <= X)
    pg = ifelse(cut, one(p), p)
    g = -fast_expm1(-(a1 * _scan_power(pg, convert(R, -1) / 4, ifelse(cut, one(R), q0), ifelse(cut, one(R), ip))))
    return ifelse(cut, one(g), g)
end

# The b₄ term of (E2), b₄p²·exp(−|b₄|p/μ_AK), zero with every derivative where u = |b₄|p/μ_AK > X
# (rule 8). The cut is a factor 0 or 1: a select of a constant lets LLVM split the point loop into
# two paths, which keeps it scalar.
@inline function _scan_b4_term(p, μ, b4, X)
    u = (abs(b4) / μ) * p
    m = convert(typeof(value(p)), value(u) <= X)
    return (((b4 * p) * p) * fast_exp(-(u * m))) * m
end

# The b₃ term of (E2), b₂(1 − α)·exp(−b₃(1 − α)²), zero with every derivative where b₃(1 − α)² > X
# (rule 9).
@inline function _scan_b3_term(α, b2, b3, X)
    v = one(α) - α
    z = (b3 * v) * v
    cut = !(value(z) <= X)
    t = (b2 * v) * fast_exp(-ifelse(cut, zero(z), z))
    return ifelse(cut, zero(t), t)
end

# n^(4/3)·F_x(p, α) of (E1)–(E5) at the density n, σ and τ after rules 3–5, with the constants of
# k = 3 (restricted, `Val(true)`) or k = 6 (a channel of (E6), `Val(false)`). The powers of n are
# compositions of n (`_scan_power`) from one cube root, so that no series division by n is formed.
# The values of p and α, which F_x and the cutoffs read, are each formed from the scalar inputs:
# rounded fewer times than the constant terms of their series, which matters for α, whose rounding
# the derivatives of f amplify by up to 6e4 near the band edges of rule 6 (`test/scans/scan_switch.jl`).
# α = τ·n^(−5/3)/c_t − (5/3)p is the series form of (τ − σ/(8n))/(c_t n^(5/3)).
@inline function _scan_x_term(f::SCANExchange, n, σ, τ, ::Val{X}) where {X}
    R = typeof(value(n))
    k = _scan_x_constants(R)
    ip, it = X ? (k.ip3, k.it3) : (k.ip6, k.it6)
    Xc = _scan_cutoff(R)
    n0 = value(n)
    cn, y = _scan_cbrt(n0, Val(_scan_order(n)))
    y2 = y * y
    ix = y2 * y
    y4 = y2 * y2
    w = inv(n0 * cn)
    # In Float32, n^(−8/3) overflows for n below 3.6e-15 (n_thr^(−8/3) = 1e40), so σ is multiplied by
    # n^(−4/3) twice there.
    sp = if R === Float32
        m = _scan_power(n, convert(R, -4) / 3, y4, ix)
        (σ * m) * m
    else
        σ * _scan_power(n, convert(R, -8) / 3, y4 * y4, ix)
    end
    p = _scan_value_as(sp * ip, ((value(σ) * w) * w) * ip)
    # τ − τ^W = (8nτ − σ)/(8n) with 8nτ − σ from one fma, so α is rounded a few times relative to
    # itself where τ is near τ^W; τ − σ/(8n) instead carries the rounding of σ/(8n), which at
    # τ^W/(τ − τ^W) = 1e18 moves α across the band of rule 6. Where 8nτ overflows, the difference is
    # formed after the division.
    n8 = 8 * n0
    dτ = fma(n8, value(τ), -value(σ))
    α = _scan_value_as(
        (τ * _scan_power(n, convert(R, -5) / 3, y4 * y, ix)) * it - p * k.k53,
        ifelse(isfinite(dτ), (((dτ * w) * w) * it) / 8, ((value(τ) - (value(σ) * (w * cn)) / 8) * it) * (w * y)),
    )
    a1, b2, b3, b4, μ = k.a1, k.b2, k.b3, f.b4, k.μ
    gx = _scan_through(@inline(u -> _scan_gx(u, a1, Xc)), p)
    ap = _scan_through(@inline(u -> μ * u + _scan_b4_term(u, μ, b4, Xc)), p)
    t3 = _scan_through(@inline(a -> _scan_b3_term(a, b2, b3, Xc)), α)
    c1, c2, d = f.c1, f.c2, f.d
    fx = _scan_through(@inline(a -> _scan_switch(a, c1, c2, d, Xc)), α)
    # (E2) as h_x¹ − 1 = y − y²/(k₁ + y) for y < k₁ and k₁ − k₁²/(k₁ + y) otherwise, and (E4). Each
    # form keeps both its y- and its k₁-derivatives free of cancellation on its side; k₁y/(k₁ + y)
    # loses the y-derivatives at y ≫ k₁ and the k₁-derivatives at y ≪ k₁.
    b = k.b1 * p + t3
    yy = ap + b * b
    k1 = f.k1
    r = inv(k1 + yy)
    h1 = ifelse(value(yy) < value(k1), 1 + (yy - (yy * yy) * r), (1 + k1) - (k1 * k1) * r)
    F = (h1 + fx * (k.h0 - h1)) * gx
    return _scan_power(n, convert(R, 4) / 3, n0 * cn, ix) * F
end

# (E1): e(n, σ, τ) = −(3/4)(3/π)^(1/3)·n^(4/3)·F_x after rules 3–5. The density is raised to n_thr
# only to keep the cube root in its domain; every point that the raise moves is cut off.
@inline function _energy_density(f::SCANExchange, ρ, σ, τ)
    R = typeof(value(ρ))
    n = _raise(ρ, f.thresholds.density)
    g, t = _mgga_floors(f, n, σ, τ)
    return -_scan_x_constants(R).cx3 * _scan_x_term(f, n, g, t, Val(true))
end

# (E6): e = −(3/4)(6/π)^(1/3)·Σ_σ n_σ^(4/3)·F_x(p_σ, α_σ), each channel from its own n_σ, σ_σσ and τ_σ;
# σ_αβ does not enter.
@inline function _energy_density(f::SCANExchange, ρ::Tuple, σ::Tuple, τ::Tuple)
    return _scan_x_channel(f, ρ[1], σ[1], τ[1]) + _scan_x_channel(f, ρ[2], σ[3], τ[2])
end

# A channel's term of (E6) with its prefactor, or zero for n_σ ≤ n_thr (rule 2), after rules 3–5.
@inline function _scan_x_channel(f::SCANExchange, ρσ, σσ, τσ)
    R = typeof(value(ρσ))
    n = _raise(ρσ, f.thresholds.density)
    g, t = _mgga_floors(f, n, σσ, τσ)
    v = -_scan_x_constants(R).cx6 * _scan_x_term(f, n, g, t, Val(false))
    return ifelse(_mgga_channel_cut(f, ρσ), zero(v), v)
end

# Rule 2 restricted: n_α = n_β = n/2, so a channel at or below n_thr leaves nothing; this includes
# rule 1.
@inline _cutoff(f::SCANExchange, ρ::Real, σ::Real, τ::Real) = ρ / 2 <= f.thresholds.density
@inline _mgga_total_cut(f::SCANExchange, ρ::Tuple) = _two_sum_below(ρ[1], ρ[2], f.thresholds.density)
@inline _cutoff(f::SCANExchange, ρ::Tuple, σ::Tuple, τ::Tuple) = _mgga_total_cut(f, ρ)

# The seeds of a density n, its σ and its τ (restricted: the point; polarized: one channel), with k
# as in `_scan_x_term`: the density at max(|n|, n_thr, m); σ at max(g, 4(kπ²)^(2/3)·n^(8/3), m) with
# g = min(|σ|, c) and c = 8n_r·τ_r the cap of rule 5: the σ at which it is evaluated or, if larger,
# the σ at which p is 1. That σ also moves α by O(1) (σ/(8n) against τ_unif); a scale at the cap
# instead, where the cap is far below it, leaves the σ-coefficients of order 2 below floatmin in
# Float32. τ at max(|τ|, τ_thr, τ_unif, m), τ_unif = (3/10)(kπ²)^(2/3)n^(5/3)
# the scale of τ in α. Each channel has its own τ scale: at a skewed split (τ_α at τ_thr, τ_β large) a
# scale shared by the channels overflows the high coefficients of the small one. The seeds of a capped
# point are those of the point (8n_r·τ_r, τ), so its outputs are those at the capped σ bit for bit.
@inline function _scan_x_seeds(f::SCANExchange, n::R, σ::R, τ::R, ::Val{X}) where {R, X}
    m = _seed_minimum(R)
    k = _scan_x_constants(R)
    nr = max(n, convert(R, f.thresholds.density))
    τr = max(τ, convert(R, f.tau_threshold))
    c = fast_cbrt(nr)
    c2 = c * c
    sp = _pow8(c) / (X ? k.ip3 : k.ip6)
    tu = (c2 * c2 * c) / (X ? k.it3 : k.it6)
    cap = (8 * nr) * τr
    return (_density_seed(f, n, m), max(min(abs(σ), cap), sp, m), max(abs(τ), τr, tu, m))
end

@inline function _seed_scales(f::SCANExchange, ::Val{K}, ρ::R, σ::R, τ::R) where {K, R}
    return _scan_x_seeds(f, ρ, σ, τ, Val(true))
end

@inline function _seed_scales(f::SCANExchange, ::Val{K}, ρ::NTuple{2, R}, σ::NTuple{3, R}, τ::NTuple{2, R}) where {K, R}
    a = _scan_x_seeds(f, ρ[1], σ[1], τ[1], Val(false))
    b = _scan_x_seeds(f, ρ[2], σ[3], τ[2], Val(false))
    return (a[1], b[1], a[2], max(abs(σ[2]), _seed_minimum(R)), b[2], a[3], b[3])
end

# Polarized derivatives. Each channel's term of (E6) depends on that channel's n_σ, σ_σσ and τ_σ
# alone, so it is formed as a series in those three variables, and the derivatives over the seven
# inputs are merged from the two (`_tpss_x_merge`): every derivative that mixes the channels or
# involves σ_αβ is an exact zero.
@inline function _derivatives_at(f::SCANExchange, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, τ::NTuple{2, Real})
    r, g, t = _mgga_point(_result_type(f, ρ, σ, τ), ρ, σ, τ)
    return _scan_x_polarized(f, k, r, g, t, _seed_scales(f, k, r, g, t))
end

@inline _derivatives_default(f::SCANExchange, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, τ::NTuple{2, Real}) =
    (_derivatives_at(f, k, ρ, σ, τ), false)

@inline function _scan_x_polarized(f::SCANExchange, ::Val{K}, r::NTuple{2, R}, g::NTuple{3, R}, t::NTuple{2, R}, s::NTuple{7, R}) where {K, R}
    a = _seed(Val(K), (r[1], g[1], t[1]), (s[1], s[3], s[6]))
    b = _seed(Val(K), (r[2], g[3], t[2]), (s[2], s[5], s[7]))
    da = derivatives(_scan_x_channel(f, a...), (inv(s[1]), inv(s[3]), inv(s[6])))
    db = derivatives(_scan_x_channel(f, b...), (inv(s[2]), inv(s[5]), inv(s[7])))
    d = _tpss_x_merge(Val(K), da, db)
    cut = _mgga_total_cut(f, r)
    return _outputs(Val(K), Val(2), Val(3), Val(2), ntuple(i -> ifelse(cut, zero(d[i]), d[i]), Val(length(d))))
end

# The polarized outputs hold runs of exact zeros (`_store_all_dense!`).
_round_robin_stores(::SCANExchange) = true
_round_robin_in_xc(::SCANExchange) = true

# Measured per entry by `test/scans/point_float32_order.jl` (`mgga scan_x`): in pure Float32 every
# entry of orders 0 and 1 stays within its bound over the points of `SCANReference.sweep` and the
# skewed τ splits; at order 2, 24 of the 1073 points exceed theirs, by up to 9.1e4 (v2rhotau): at a
# channel near n_thr with τ ≫ τ_unif the τ cross coefficients, the product of e ≈ 1e-20 and a
# relative τ dependence near 1e-25, fall below floatmin(Float32). Orders from 2 are evaluated in
# Float64.
_float32_max_order(::Type{<:SCANExchange}) = 1

# s²_max of p = s² at orders 0 to 4, measured by `test/scans/mgga_domain.jl` (`K [polarized] scan_x`),
# the smaller of the restricted and polarized values. Float64: at order 0 and 1 (b₁p + t₃)² overflows
# above 2^512; from order 2 the high entries lose their bound first. Float32: at order 0 the square
# overflows above 2^64, at order 1 vtau loses its bound above 2^48, and from order 2 the evaluation
# is in Float64 (`_float32_max_order`). No limit on α was found for α up to 1e30. Tests prove orders 0
# to 4 only; an order above 4 takes the limit of order 4.
const _SCAN_X_S2_EXPONENT_FLOAT64 = (512, 512, 344, 112, 96)
const _SCAN_X_S2_EXPONENT_FLOAT32 = (64, 48, 124, 100, 76)
_scan_x_s2_max(::Type{R}, ::Val{K}) where {R, K} = ldexp(one(R), _SCAN_X_S2_EXPONENT_FLOAT64[min(K, 4) + 1])
_scan_x_s2_max(::Type{Float32}, ::Val{K}) where {K} = ldexp(1.0f0, _SCAN_X_S2_EXPONENT_FLOAT32[min(K, 4) + 1])

# p = s² of a density n (restricted, or one channel) at σ after rules 3–5, with the p constant c of
# `_pbe_x_c3` or `_pbe_x_c6`, from square roots of `abs` so that it throws for no input.
@inline function _scan_x_s2(f::SCANExchange, n::R, σ::R, τ::R, c::R) where {R}
    nr = max(n, convert(R, f.thresholds.density))
    g = min(max(abs(σ), convert(R, f.thresholds.sigma_floor)), (8 * nr) * max(abs(τ), convert(R, f.tau_threshold)))
    return _pbe_x_s2_unchecked(nr, g, c)
end

# The domain of section 7 with the measured limits: n_max of the family and s²_max for each channel
# above n_thr (restricted: n/2 > n_thr).
function _check_mgga_domain(f::SCANExchange, ::Val{K}, ρ::Real, σ::Real, τ::Real) where {K}
    R = _domain_type(f, (ρ, σ, τ))
    n = convert(R, ρ)
    m = _mgga_density_max(f, R, Val(K))
    n > m && _throw_input(lazy"xc: scan_x: total density n = $n exceeds $m, the largest a meta-GGA accepts at order $K in $R")
    n / 2 > f.thresholds.density || return nothing
    _check_scan_x_s2(:s², _scan_x_s2(f, n, convert(R, σ), convert(R, τ), _pbe_x_c3(R)), _scan_x_s2_max(R, Val(K)), Val(K))
    return nothing
end

function _check_mgga_domain(f::SCANExchange, ::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, τ::NTuple{2, Real}) where {K}
    R = _domain_type(f, (ρ..., σ..., τ...))
    a, b = convert(R, ρ[1]), convert(R, ρ[2])
    m = _mgga_density_max(f, R, Val(K))
    a + b > m && _throw_input(lazy"xc: scan_x: total density n = $(a + b) exceeds $m, the largest a meta-GGA accepts at order $K in $R")
    c, s, t = _pbe_x_c6(R), _scan_x_s2_max(R, Val(K)), f.thresholds.density
    a > t && _check_scan_x_s2(:s²_α, _scan_x_s2(f, a, convert(R, σ[1]), convert(R, τ[1]), c), s, Val(K))
    b > t && _check_scan_x_s2(:s²_β, _scan_x_s2(f, b, convert(R, σ[3]), convert(R, τ[2]), c), s, Val(K))
    return nothing
end

@inline function _mgga_domain_ok(f::SCANExchange, ::Val{K}, ρ::Real, σ::Real, τ::Real) where {K}
    R = _domain_type(f, (ρ, σ, τ))
    n = convert(R, ρ)
    s2 = _scan_x_s2(f, n, convert(R, σ), convert(R, τ), _pbe_x_c3(R))
    return !(n > _mgga_density_max(f, R, Val(K))) & (!(n / 2 > f.thresholds.density) | (s2 <= _scan_x_s2_max(R, Val(K))))
end

@inline function _mgga_domain_ok(f::SCANExchange, ::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, τ::NTuple{2, Real}) where {K}
    R = _domain_type(f, (ρ..., σ..., τ...))
    a, b = convert(R, ρ[1]), convert(R, ρ[2])
    c, s, t = _pbe_x_c6(R), _scan_x_s2_max(R, Val(K)), f.thresholds.density
    oka = !(a > t) | (_scan_x_s2(f, a, convert(R, σ[1]), convert(R, τ[1]), c) <= s)
    okb = !(b > t) | (_scan_x_s2(f, b, convert(R, σ[3]), convert(R, τ[2]), c) <= s)
    return !(a + b > _mgga_density_max(f, R, Val(K))) & oka & okb
end

@inline _mgga_domain_excess(ok::Bool, f::SCANExchange, k::Val, ρ, σ, τ) =
    max(_excess(ok), _mgga_s2_excess(f, k, _scan_x_s2_max(_domain_type(f, (ρ..., σ..., τ...)), k), ρ, σ))

function _check_scan_x_s2(name::Symbol, x::R, m::R, ::Val{K}) where {R, K}
    x <= m || _throw_input(lazy"xc: scan_x: reduced gradient $name = $x exceeds $m, the largest accepted at order $K in $R")
    return nothing
end
