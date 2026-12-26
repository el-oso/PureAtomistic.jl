# M06-L exchange of Zhao and Truhlar, from the spec `docs/superpowers/specs/2026-12-05-purexc-m06.md`
# (labels (X1)–(X7), (A1), (A4) and the exchange rule 1–7) with the measured Libxc rows of
# `mgga/mgga_x_m06_l.md`.
#
# Evaluation per channel, in its own (n_σ, σ_σσ, τ_σ): one cube root of n_σ, from which n^(4/3),
# n^(−5/3) and n^(−8/3) are compositions (`_scan_power`); x² = σn^(−8/3) (s² = x²/(4(6π²)^(2/3))) and
# t̃ = τn^(−5/3), each one series product; F_x(s²) = 1 + κμs²/(κ + μs²) and f(w(t̃)) univariate, each
# with one scalar division, composed once (`_scan_through`); h with one series division 1/γ
# (`_vs98_h`), z = 2t̃ − C_F; no exponential or logarithm. The restricted case is one channel at
# (n/2, σ/4, τ/2); the polarized case two channel series merged by `_tpss_x_merge`.

"""
    M06Exchange{T}(a, d, αx, κ, μ, exx, thresholds, tau_threshold)

M06-type exchange, `Σ_σ e_σ^LSDA·(F_x^PBE(s_σ)·f(w_σ) + h(x_σ², z_σ))`: the twelve coefficients `a` of
f(w) = Σ aᵢwⁱ, the VS98 coefficients `d` (an `NTuple{6}`, d₀ … d₅) of h with its α = `αx`, or
`nothing` for no h term, PBE's κ and μ, and the exact-exchange fraction `exx` that a caller adds
(see [`exx_fraction`](@ref); no output includes it). Parameters in the number type `T`; the
thresholds and the τ threshold in its value type (`T` itself, or the coefficient type of a `Taylor`
number type, so that a parameter can be a series variable). Throws an `ArgumentError` unless every
parameter is finite, κ > 0, μ ≥ 0, αx ≥ 0 and 0 ≤ exx ≤ 1. Built by [`m06l_x`](@ref) and [`m062x_x`](@ref).
"""
struct M06Exchange{T, V, D} <: AbstractMGGA{T}
    a::NTuple{12, T}
    d::D
    αx::T
    κ::T
    μ::T
    exx::T
    thresholds::Thresholds{V}
    tau_threshold::V
    function M06Exchange{T}(a::NTuple{12, Any}, d, αx, κ, μ, exx, thresholds, tau_threshold) where {T}
        c = x -> _to_number_type(T, x)
        A = map(c, a)
        D = isnothing(d) ? nothing : map(c, d::NTuple{6, Any})
        p = map(c, (αx, κ, μ, exx))
        _check_m06_x_parameters(map(value, A), isnothing(D) ? () : map(value, D), map(value, p)...)
        return new{T, _value_type(T), typeof(D)}(A, D, p..., thresholds, tau_threshold)
    end
end

"""
    m06l_x(T = Float64)

M06-L exchange, Libxc's `mgga_x_m06_l`: the a and d coefficients of Zhao and Truhlar's Table I,
α = 0.00186726, κ = 0.804, μ = 0.2195149727645171 and no exact exchange, with the default thresholds
(n_thr = 1e-15, σ_thr = 1.0000000000000027e-20, τ_thr = 1e-20), in the number type `T`. In
BigFloat the parameters are these decimals (to 256 bits), in other types their Float64 values
converted.
"""
m06l_x(::Type{T} = Float64) where {T} = M06Exchange{T}(
    _m06l_x_params(T)...,
    default_thresholds(T, 1.0e-15, 1.0000000000000027e-20, 2.220446049250313e-16),
    convert(_value_type(T), 1.0e-20),
)

# a, d, α_x, κ, μ and exx of spec section 6.
_m06l_x_params(::Type{T}) where {T} = (
    (0.3987756, 0.2548219, 0.3923994, -2.103655, -6.302147, 10.97615, 30.97273, -23.18489, -56.7348, 21.60364, 34.21814, -9.049762),
    (0.6012244, 0.004748822, -0.008635108, -9.308062e-6, 4.482811e-5, 0.0),
    0.00186726, 0.804, 0.2195149727645171, 0.0,
)
_m06l_x_params(::Type{BigFloat}) = (
    (
        big"0.3987756", big"0.2548219", big"0.3923994", big"-2.103655", big"-6.302147", big"10.97615",
        big"30.97273", big"-23.18489", big"-56.73480", big"21.60364", big"34.21814", big"-9.049762",
    ),
    (big"0.6012244", big"0.004748822", big"-0.008635108", big"-9.308062e-6", big"4.482811e-5", big"0.0"),
    big"0.00186726", big"0.804", big"0.2195149727645171", big"0.0",
)

"""
    m062x_x(T = Float64)

M06-2X exchange, Libxc's `hyb_mgga_x_m06_2x`: the a coefficients of Zhao and Truhlar's Table 2, no
VS98 term (`d = nothing`), κ = 0.804 and μ = 0.2195149727645171 of PBE, and the exact-exchange
fraction 0.54 that [`exx_fraction`](@ref) reports and no output includes, with the default
thresholds of [`m06l_x`](@ref), in the number type `T`. In BigFloat the parameters are these decimals
(to 256 bits), in other types their Float64 values converted.
"""
m062x_x(::Type{T} = Float64) where {T} = M06Exchange{T}(
    _m062x_x_params(T)...,
    default_thresholds(T, 1.0e-15, 1.0000000000000027e-20, 2.220446049250313e-16),
    convert(_value_type(T), 1.0e-20),
)

# a, d, α_x, κ, μ and exx of the M06-2X column of spec section 6; h_x is absent.
_m062x_x_params(::Type{T}) where {T} = (
    (0.46, -0.2206052, -0.09431788, 2.164494, -2.556466, -14.22133, 15.55044, 35.98078, -27.22754, -39.24093, 15.22808, 15.22227),
    nothing, 0.0, 0.804, 0.2195149727645171, 0.54,
)
_m062x_x_params(::Type{BigFloat}) = (
    (
        big"0.46", big"-0.2206052", big"-0.09431788", big"2.164494", big"-2.556466", big"-14.22133",
        big"15.55044", big"35.98078", big"-27.22754", big"-39.24093", big"15.22808", big"15.22227",
    ),
    nothing, big"0.0", big"0.804", big"0.2195149727645171", big"0.54",
)

# The parameter domain: every parameter finite, κ > 0, μ ≥ 0, α_x ≥ 0, 0 ≤ exx ≤ 1.
function _check_m06_x_parameters(a, d, αx, κ, μ, exx)
    all(isfinite, (a..., d..., αx, κ, μ, exx)) || _throw_input(lazy"xc: M06 exchange parameters must be finite, got a = $a, d = $d, αx = $αx, κ = $κ, μ = $μ, exx = $exx")
    κ > 0 || _throw_input(lazy"xc: M06 exchange needs κ > 0, got κ = $κ")
    μ >= 0 || _throw_input(lazy"xc: M06 exchange needs μ ≥ 0, got μ = $μ")
    αx >= 0 || _throw_input(lazy"xc: M06 exchange needs αx ≥ 0, got αx = $αx")
    0 <= exx <= 1 || _throw_input(lazy"xc: M06 exchange needs 0 ≤ exx ≤ 1, got exx = $exx")
    return nothing
end

kind(::M06Exchange) = :exchange
exx_fraction(f::M06Exchange) = f.exx

_with_number_type(f::M06Exchange, ::Type{S}) where {S} = M06Exchange{S}(
    map(x -> convert(S, x), f.a), isnothing(f.d) ? nothing : map(x -> convert(S, x), f.d),
    convert(S, f.αx), convert(S, f.κ), convert(S, f.μ), convert(S, f.exx),
    _thresholds_in(S, f.thresholds), convert(_value_type(S), f.tau_threshold),
)

# The default constructor of `f`'s variant: M06-2X has no VS98 term.
_m06_x_default(::M06Exchange{<:Any, <:Any, Nothing}) = m062x_x
_m06_x_default(::M06Exchange{<:Any, <:Any, <:NTuple{6}}) = m06l_x

# The name of `f`'s variant in error messages.
_m06_x_name(::M06Exchange{<:Any, <:Any, Nothing}) = "m062x_x"
_m06_x_name(::M06Exchange{<:Any, <:Any, <:NTuple{6}}) = "m06l_x"

# The default of `f`'s variant built in S where `f` holds its parameters (`_widened`).
@inline function _widened(f::M06Exchange, ::Type{S}) where {S}
    build = _m06_x_default(f)
    d = build(_number_type(f))
    (f.a, f.d, f.αx, f.κ, f.μ, f.exx) === (d.a, d.d, d.αx, d.κ, d.μ, d.exx) || return _with_number_type(f, S)
    w = build(S)
    return M06Exchange{S}(w.a, w.d, w.αx, w.κ, w.μ, w.exx, _thresholds_in(S, f.thresholds), convert(_value_type(S), f.tau_threshold))
end

# h of (X5) with the functional's α_x and d.
@inline _m06_h(f::M06Exchange{T, V, <:NTuple{6}}, y, z) where {T, V} = _vs98_h(f.αx, f.d, y, z)

# The channel's bracket of (X6): F_x·f(w) plus h, which M06-2X does not have.
@inline _m06_x_tail(f::M06Exchange{T, V, <:NTuple{6}}, Fxfw, x2, z) where {T, V} = Fxfw + _m06_h(f, x2, z)
@inline _m06_x_tail(::M06Exchange{T, V, Nothing}, Fxfw, x2, z) where {T, V} = Fxfw

# F_x(s²) = 1 + κμs²/(κ + μs²) of (X3), with u = s², as 1 + κμu/(κ + μu) for μu < κ and
# (1 + κ) − κ²/(κ + μu) otherwise: each form keeps both its u- and its κ-derivatives free of
# cancellation on its side, where the first loses μu/κ relative in its u-derivatives at μu ≫ κ (a
# Float32 vsigma 31 % off at s² = 2.3e7) and the second its κ-derivatives at μu ≪ κ.
@inline function _m06_pbe_fx(u, κ, μ, κμ)
    r = inv(κ + μ * u)
    return ifelse(value(μ * u) < value(κ), 1 + (κμ * u) * r, (1 + κ) - (κ * κ) * r)
end

# e_σ of (X6) at a channel's n, σ and τ after rules 3–4: −(3/4)(6/π)^(1/3)·n^(4/3)·[F_x(s²)·f(w) + h(x², z)].
# In Float32, n^(−8/3) overflows for n below 3.6e-15 (n_thr^(−8/3) = 1e40), so σ is multiplied by
# n^(−4/3) twice there.
@inline function _m06_x_term(f::M06Exchange, n, σ, τ)
    R = typeof(value(n))
    k = _m06_constants(R)
    n0 = value(n)
    cn, y = _scan_cbrt(n0, Val(_scan_order(n)))
    y2 = y * y
    ix = y2 * y
    y4 = y2 * y2
    x2 = if R === Float32
        m = _scan_power(n, convert(R, -4) / 3, y4, ix)
        (σ * m) * m
    else
        σ * _scan_power(n, convert(R, -8) / 3, y4 * y4, ix)
    end
    t = _m06_t(τ, _scan_power(n, convert(R, -5) / 3, y4 * y, ix))
    κμ, κ, μ, K, a = f.κ * f.μ, f.κ, f.μ, k.K, f.a
    Fx = _scan_through(@inline(u -> _m06_pbe_fx(u, κ, μ, κμ)), x2 * k.cs)
    fw = _scan_through(@inline(s -> _m06_poly(a, _m06_w(s, K))), t)
    v = _m06_x_tail(f, Fx * fw, x2, _m06_z(t, k.CF))
    return -k.cx * (_scan_power(n, convert(R, 4) / 3, n0 * cn, ix) * v)
end

# (X6) restricted: rules 3–4 on the totals, then 2·e_α(n/2, σ/4, τ/2). The density is raised to n_thr
# only to keep the cube root in its domain; every point that the raise moves is cut off.
@inline function _energy_density(f::M06Exchange, ρ, σ, τ)
    n = _raise(ρ, f.thresholds.density)
    g, t = _mgga_floors(f, n, σ, τ)
    return 2 * _m06_x_term(f, n / 2, g / 4, t / 2)
end

# (X6) polarized: each channel from its own n_σ, σ_σσ and τ_σ (A1); σ_αβ does not enter.
@inline function _energy_density(f::M06Exchange, ρ::Tuple, σ::Tuple, τ::Tuple)
    return _m06_x_channel(f, ρ[1], σ[1], τ[1]) + _m06_x_channel(f, ρ[2], σ[3], τ[2])
end

# A channel's term of (X6), or zero for n_σ ≤ n_thr (rule 2), after rules 3–4.
@inline function _m06_x_channel(f::M06Exchange, ρσ, σσ, τσ)
    n = _raise(ρσ, f.thresholds.density)
    g, t = _mgga_floors(f, n, σσ, τσ)
    v = _m06_x_term(f, n, g, t)
    return ifelse(_mgga_channel_cut(f, ρσ), zero(v), v)
end

# Rule 2 restricted: n_α = n_β = n/2, so a channel at or below n_thr leaves nothing; this includes
# rule 1.
@inline _cutoff(f::M06Exchange, ρ::Real, σ::Real, τ::Real) = ρ / 2 <= f.thresholds.density
@inline _cutoff(f::M06Exchange, ρ::Tuple, σ::Tuple, τ::Tuple) = _mgga_total_cut(f, ρ)

# The seeds of one channel's density n, σ and τ: the density at max(|n|, n_thr, m); σ at
# max(g, n^(8/3)/c_s, m) with g = min(|σ|, 8n_r·τ_r) the σ after the cap and n^(8/3)/c_s the σ at
# which s² is 1; τ at max(|τ|, τ_thr, K·n^(5/3), m), K·n^(5/3) = τ^LSDA the scale of τ in w and z.
# The seeds of a capped point are those of the point (8n_r·τ_r, τ), so its outputs are those at the
# capped σ bit for bit.
@inline function _m06_x_seeds(f::M06Exchange, n::R, σ::R, τ::R) where {R}
    m = _seed_minimum(R)
    k = _m06_constants(R)
    nr = max(n, convert(R, f.thresholds.density))
    τr = max(τ, convert(R, f.tau_threshold))
    c = fast_cbrt(nr)
    c2 = c * c
    cap = (8 * nr) * τr
    return (_density_seed(f, n, m), max(min(abs(σ), cap), _pow8(c) / k.cs, m), max(abs(τ), τr, k.K * (c2 * c2 * c), m))
end

# Restricted: the channel seeds at (n/2, σ/4, τ/2), scaled back to the totals.
@inline function _seed_scales(f::M06Exchange, ::Val{K}, ρ::R, σ::R, τ::R) where {K, R}
    a = _m06_x_seeds(f, ρ / 2, σ / 4, τ / 2)
    return (2 * a[1], 4 * a[2], 2 * a[3])
end

@inline function _seed_scales(f::M06Exchange, ::Val{K}, ρ::NTuple{2, R}, σ::NTuple{3, R}, τ::NTuple{2, R}) where {K, R}
    a = _m06_x_seeds(f, ρ[1], σ[1], τ[1])
    b = _m06_x_seeds(f, ρ[2], σ[3], τ[2])
    return (a[1], b[1], a[2], max(abs(σ[2]), _seed_minimum(R)), b[2], a[3], b[3])
end

# Polarized derivatives. Each channel's term of (X6) depends on that channel's n_σ, σ_σσ and τ_σ
# alone, so it is formed as a series in those three variables, and the derivatives over the seven
# inputs are merged from the two (`_tpss_x_merge`): every derivative that mixes the channels or
# involves σ_αβ is an exact zero.
@inline function _derivatives_at(f::M06Exchange, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, τ::NTuple{2, Real})
    r, g, t = _mgga_point(_result_type(f, ρ, σ, τ), ρ, σ, τ)
    return _m06_x_polarized(f, k, r, g, t, _seed_scales(f, k, r, g, t))
end

@inline _derivatives_default(f::M06Exchange, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, τ::NTuple{2, Real}) =
    (_derivatives_at(f, k, ρ, σ, τ), false)

@inline function _m06_x_polarized(f::M06Exchange, ::Val{K}, r::NTuple{2, R}, g::NTuple{3, R}, t::NTuple{2, R}, s::NTuple{7, R}) where {K, R}
    a = _seed(Val(K), (r[1], g[1], t[1]), (s[1], s[3], s[6]))
    b = _seed(Val(K), (r[2], g[3], t[2]), (s[2], s[5], s[7]))
    da = derivatives(_m06_x_channel(f, a...), (inv(s[1]), inv(s[3]), inv(s[6])))
    db = derivatives(_m06_x_channel(f, b...), (inv(s[2]), inv(s[5]), inv(s[7])))
    d = _tpss_x_merge(Val(K), da, db)
    cut = _mgga_total_cut(f, r)
    return _outputs(Val(K), Val(2), Val(3), Val(2), ntuple(i -> ifelse(cut, zero(d[i]), d[i]), Val(length(d))))
end

# Measured per entry by `test/scans/point_float32_order.jl` (`mgga m06l_x`): in pure Float32 every
# entry of orders 0 and 1 stays within its bound over the points of `M06Reference.sweep` and
# `M06Reference.skewed`; at orders 2, 3 and 4, 35, 26 and 130 of the 853 points exceed theirs, by up to
# 8.1e4 (v2sigmatau), 5.3e5 and overflow (order 2: τ cross entries near 1e-27 and 1e-17 at a channel
# near n_thr with τ ≫ τ^LSDA). Orders from 2 are evaluated in Float64.
# `mgga m062x_x`, the same points: order 0 stays within its bounds (the worst entry at 0.16 of its bound);
# at orders 1, 2, 3 and 4, 21, 44, 28 and 170 of the 853 points exceed theirs, at order 1 by up to 1.45 (vrho,
# vsigma and vtau, at a channel near n_thr). Orders from 1 are evaluated in Float64.
_float32_max_order(::Type{<:M06Exchange{<:Any, <:Any, Nothing}}) = 0
_float32_max_order(::Type{<:M06Exchange{<:Any, <:Any, <:NTuple{6}}}) = 1

# s²_max of p = s² at orders 0 to 4, measured by `test/scans/mgga_domain.jl` (`K [polarized] m06l_x`),
# restricted and polarized alike. Float64: at order 0 x² overflows above 2^1016;
# at order 1 vsigma, and from order 2 the τ cross entries, near 1e-300 and 1e-190, lose their bound
# first. Float32: at order 0 x² overflows above 2^120, at order 1 vtau, near 1e-33, loses its bound
# above 2^60, and from order 2 the evaluation is in Float64 (`_float32_max_order`): no limit up to
# 2^124. No limit on α was found for α up to 1e30. Tests prove orders 0 to 4 only; an order above 4
# takes the limit of order 4.
const _M06L_X_S2_EXPONENT_FLOAT64 = (1016, 524, 344, 256, 204)
const _M06L_X_S2_EXPONENT_FLOAT32 = (120, 60, 124, 124, 124)
# The same scan with `m062x_x`: the Float64 limits are those below; Float32 at order 0 as for `m06l_x`, and
# from order 1 the evaluation is in Float64 (`_float32_max_order`): no limit up to 2^124.
const _M062X_X_S2_EXPONENT_FLOAT64 = (1016, 528, 344, 256, 204)
const _M062X_X_S2_EXPONENT_FLOAT32 = (120, 124, 124, 124, 124)
_m06_x_s2_exponents(::M06Exchange{<:Any, <:Any, <:NTuple{6}}, ::Type{R}) where {R} = _M06L_X_S2_EXPONENT_FLOAT64
_m06_x_s2_exponents(::M06Exchange{<:Any, <:Any, <:NTuple{6}}, ::Type{Float32}) = _M06L_X_S2_EXPONENT_FLOAT32
_m06_x_s2_exponents(::M06Exchange{<:Any, <:Any, Nothing}, ::Type{R}) where {R} = _M062X_X_S2_EXPONENT_FLOAT64
_m06_x_s2_exponents(::M06Exchange{<:Any, <:Any, Nothing}, ::Type{Float32}) = _M062X_X_S2_EXPONENT_FLOAT32
_m06_x_s2_max(f::M06Exchange, ::Type{R}, ::Val{K}) where {R, K} = ldexp(one(R), _m06_x_s2_exponents(f, R)[min(K, 4) + 1])

# p = s² of a density n (restricted, or one channel) at σ after rules 3–4, with the p constant c of
# `_pbe_x_c3` or `_pbe_x_c6`, from square roots of `abs` so that it throws for no input.
@inline function _m06_x_s2(f::M06Exchange, n::R, σ::R, τ::R, c::R) where {R}
    nr = max(n, convert(R, f.thresholds.density))
    g = min(max(abs(σ), convert(R, f.thresholds.sigma_floor)), (8 * nr) * max(abs(τ), convert(R, f.tau_threshold)))
    return _pbe_x_s2_unchecked(nr, g, c)
end

# The domain of section 7 with the measured limits: n_max of the family and s²_max for each channel
# above n_thr (restricted: n/2 > n_thr).
function _check_mgga_domain(f::M06Exchange, ::Val{K}, ρ::Real, σ::Real, τ::Real) where {K}
    R = _domain_type(f, (ρ, σ, τ))
    n = convert(R, ρ)
    m = _mgga_density_max(f, R, Val(K))
    n > m && _throw_input(lazy"xc: $(_m06_x_name(f)): total density n = $n exceeds $m, the largest a meta-GGA accepts at order $K in $R")
    n / 2 > f.thresholds.density || return nothing
    _check_m06_x_s2(f, :s², _m06_x_s2(f, n, convert(R, σ), convert(R, τ), _pbe_x_c3(R)), _m06_x_s2_max(f, R, Val(K)), Val(K))
    return nothing
end

function _check_mgga_domain(f::M06Exchange, ::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, τ::NTuple{2, Real}) where {K}
    R = _domain_type(f, (ρ..., σ..., τ...))
    a, b = convert(R, ρ[1]), convert(R, ρ[2])
    m = _mgga_density_max(f, R, Val(K))
    a + b > m && _throw_input(lazy"xc: $(_m06_x_name(f)): total density n = $(a + b) exceeds $m, the largest a meta-GGA accepts at order $K in $R")
    c, s, t = _pbe_x_c6(R), _m06_x_s2_max(f, R, Val(K)), f.thresholds.density
    a > t && _check_m06_x_s2(f, :s²_α, _m06_x_s2(f, a, convert(R, σ[1]), convert(R, τ[1]), c), s, Val(K))
    b > t && _check_m06_x_s2(f, :s²_β, _m06_x_s2(f, b, convert(R, σ[3]), convert(R, τ[2]), c), s, Val(K))
    return nothing
end

@inline function _mgga_domain_ok(f::M06Exchange, ::Val{K}, ρ::Real, σ::Real, τ::Real) where {K}
    R = _domain_type(f, (ρ, σ, τ))
    n = convert(R, ρ)
    s2 = _m06_x_s2(f, n, convert(R, σ), convert(R, τ), _pbe_x_c3(R))
    return !(n > _mgga_density_max(f, R, Val(K))) & (!(n / 2 > f.thresholds.density) | (s2 <= _m06_x_s2_max(f, R, Val(K))))
end

@inline function _mgga_domain_ok(f::M06Exchange, ::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, τ::NTuple{2, Real}) where {K}
    R = _domain_type(f, (ρ..., σ..., τ...))
    a, b = convert(R, ρ[1]), convert(R, ρ[2])
    c, s, t = _pbe_x_c6(R), _m06_x_s2_max(f, R, Val(K)), f.thresholds.density
    oka = !(a > t) | (_m06_x_s2(f, a, convert(R, σ[1]), convert(R, τ[1]), c) <= s)
    okb = !(b > t) | (_m06_x_s2(f, b, convert(R, σ[3]), convert(R, τ[2]), c) <= s)
    return !(a + b > _mgga_density_max(f, R, Val(K))) & oka & okb
end

@inline _mgga_domain_excess(ok::Bool, f::M06Exchange, k::Val, ρ, σ, τ) =
    max(_excess(ok), _mgga_s2_excess(f, k, _m06_x_s2_max(f, _domain_type(f, (ρ..., σ..., τ...)), k), ρ, σ))

function _check_m06_x_s2(f::M06Exchange, name::Symbol, x::R, m::R, ::Val{K}) where {R, K}
    x <= m || _throw_input(lazy"xc: $(_m06_x_name(f)): reduced gradient $name = $x exceeds $m, the largest accepted at order $K in $R")
    return nothing
end

# The polarized outputs hold runs of exact zeros (`_store_all_dense!`).
_round_robin_stores(::M06Exchange) = true
_round_robin_in_xc(::M06Exchange) = true

# The instantiations the StrictMode policy checks, at the default functionals in Float64 and Float32:
# plain values, and series of orders 1 to 4 over the three variables (n_σ, σ_σσ, τ_σ) of one channel
# (the restricted point, or one channel of the polarized case), each variable alone (`V1`–`V3`) and
# the three together (`S`). Built by a top-level loop, which defines no method of the package.
const _M06_X_SIGNATURES = let s = (term = [], fx = [], channel = [], energy = [], h = [], tail = [], name = [], default = [], seeds = [], scales = [], polarized = [], at = [], cutoff = [], s2 = [], check_s2 = [], s2_max = [], domain = [], domain_ok = [])
    for T in (Float64, Float32)
        types = Any[(T, T, T, T)]
        push!(s.fx, (T, T, T, T))
        for K in 1:4
            V1 = variable(Val(3), Val(K), Val(1), one(T))
            V2 = variable(Val(3), Val(K), Val(2), one(T))
            V3 = variable(Val(3), Val(K), Val(3), one(T))
            push!(s.fx, (typeof(variable(Val(1), Val(K), Val(1), one(T))), T, T, T))
            push!(types, (typeof(V1), typeof(V2), typeof(V3), typeof(V1 + V2 + V3)))
        end
        for F in (typeof(m06l_x(T)), typeof(m062x_x(T))), (V1, V2, V3, S) in types
            push!(s.term, (F, V1, V2, V3))
            push!(s.channel, (F, V1, V2, V3))
            push!(s.energy, (F, V1, V2, V3))
            F === typeof(m06l_x(T)) && push!(s.h, (F, S, S))
            push!(s.tail, (F, S, S, S))
        end
        for F in (typeof(m06l_x(T)), typeof(m062x_x(T)))
            push!(s.name, (F,))
            push!(s.default, (F,))
            push!(s.energy, (F, NTuple{2, T}, NTuple{3, T}, NTuple{2, T}))
            push!(s.seeds, (F, T, T, T))
            push!(s.cutoff, (F, T, T, T))
            push!(s.cutoff, (F, NTuple{2, T}, NTuple{3, T}, NTuple{2, T}))
            push!(s.s2, (F, T, T, T, T))
            for K in 0:4
                push!(s.scales, (F, Val{K}, T, T, T))
                push!(s.scales, (F, Val{K}, NTuple{2, T}, NTuple{3, T}, NTuple{2, T}))
                push!(s.polarized, (F, Val{K}, NTuple{2, T}, NTuple{3, T}, NTuple{2, T}, NTuple{7, T}))
                push!(s.at, (F, Val{K}, NTuple{2, T}, NTuple{3, T}, NTuple{2, T}))
                push!(s.check_s2, (F, Symbol, T, T, Val{K}))
                push!(s.s2_max, (F, Type{T}, Val{K}))
                for d in (s.domain, s.domain_ok)
                    push!(d, (F, Val{K}, T, T, T))
                    push!(d, (F, Val{K}, NTuple{2, T}, NTuple{3, T}, NTuple{2, T}))
                end
            end
        end
    end
    s
end
@strict_function signatures = _M06_X_SIGNATURES.term _m06_x_term
@strict_function signatures = _M06_X_SIGNATURES.fx _m06_pbe_fx
@strict_function signatures = _M06_X_SIGNATURES.channel _m06_x_channel
@strict_function signatures = _M06_X_SIGNATURES.energy _energy_density
@strict_function signatures = _M06_X_SIGNATURES.h _m06_h
@strict_function signatures = _M06_X_SIGNATURES.tail _m06_x_tail
@strict_function signatures = _M06_X_SIGNATURES.name _m06_x_name
@strict_function signatures = _M06_X_SIGNATURES.default _m06_x_default
@strict_function signatures = _M06_X_SIGNATURES.seeds _m06_x_seeds
@strict_function signatures = _M06_X_SIGNATURES.scales _seed_scales
@strict_function signatures = _M06_X_SIGNATURES.polarized _m06_x_polarized
@strict_function signatures = _M06_X_SIGNATURES.at _derivatives_at
@strict_function signatures = _M06_X_SIGNATURES.cutoff _cutoff
@strict_function signatures = _M06_X_SIGNATURES.s2 _m06_x_s2
@strict_function signatures = _M06_X_SIGNATURES.check_s2 _check_m06_x_s2
@strict_function signatures = _M06_X_SIGNATURES.s2_max _m06_x_s2_max
@strict_function signatures = _M06_X_SIGNATURES.domain _check_mgga_domain
@strict_function signatures = _M06_X_SIGNATURES.domain_ok _mgga_domain_ok
