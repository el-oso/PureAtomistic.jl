# Lee–Yang–Parr correlation in the form of Miehlich, Savin, Stoll and Preuss, from the spec
# `gga/gga_c_lyp.md`. Equation labels (E1)–(E4) are those of the spec.

"""
    LYPCorrelation{T}(a, b, c, d, thresholds)

Lee–Yang–Parr correlation, Libxc's `gga_c_lyp`, with the parameters `a`, `b`, `c` and `d` in the
number type `T` and the thresholds in its value type (`T` itself, or the coefficient type of a
`Taylor` number type, so that a parameter can be a series variable). A plain parameter given for a
`Taylor` number type is a constant series. The `ε_ζ` of the thresholds is stored and not used: the
energy has no factor (1 ± ζ)^p (rule 4 of the spec). `c` must not be negative, which would make
exp(−c·n^(−1/3)) grow out of the domain of `fast_exp`; it is not checked, because the constructor runs in the point loop. Built by [`lyp_c`](@ref PureXC.lyp_c).
"""
struct LYPCorrelation{T, V} <: AbstractGGA{T}
    a::T
    b::T
    c::T
    d::T
    thresholds::Thresholds{V}
    LYPCorrelation{T}(a, b, c, d, thresholds) where {T} = new{T, _value_type(T)}(
        _to_number_type(T, a), _to_number_type(T, b), _to_number_type(T, c), _to_number_type(T, d), thresholds
    )
end

"""
    lyp_c(T = Float64)

LYP correlation, Libxc's `gga_c_lyp`: a = 0.04918, b = 0.132, c = 0.2533 and d = 0.349, with the
default thresholds, in the number type `T`. In BigFloat a, b, c and d are these decimals (to 256
bits), in other types their Float64 values converted.
"""
lyp_c(::Type{T} = Float64) where {T} = LYPCorrelation{T}(
    _lyp_c_params(T)..., default_thresholds(T, 1.0e-14, 2.1544346900318888e-19, 2.220446049250313e-16)
)

# a, b, c and d of spec section 5.
_lyp_c_params(::Type{T}) where {T} = (0.04918, 0.132, 0.2533, 0.349)
_lyp_c_params(::Type{BigFloat}) = (big"0.04918", big"0.132", big"0.2533", big"0.349")

kind(::LYPCorrelation) = :correlation

_with_number_type(f::LYPCorrelation, ::Type{S}) where {S} = LYPCorrelation{S}(
    convert(S, f.a), convert(S, f.b), convert(S, f.c), convert(S, f.d), _thresholds_in(S, f.thresholds)
)
# `lyp_c` built in S where `f` holds its parameters (`_widened`).
@inline function _widened(f::LYPCorrelation, ::Type{S}) where {S}
    d = lyp_c(_number_type(f))
    (f.a, f.b, f.c, f.d) === (d.a, d.b, d.c, d.d) || return _with_number_type(f, S)
    w = lyp_c(S)
    return LYPCorrelation{S}(w.a, w.b, w.c, w.d, _thresholds_in(S, f.thresholds))
end

# Rule 1: the total density below n_thr (strict), restricted and polarized; polarized, the exact sum
# n_α + n_β (`_sum_below`). Restricted input is not raised and has no per-channel cutoff.
@inline _cutoff(f::LYPCorrelation, ρ::Real, σ::Real) = ρ < f.thresholds.density
@inline _cutoff(f::LYPCorrelation, ρ::Tuple, σ::Tuple) = _sum_below(ρ[1], ρ[2], f.thresholds.density)

# C_F = (3/10)(3π²)^(2/3) and 2^(11/3)·C_F in 256-bit BigFloat, each rounded once to Float64 and
# Float32 at load.
const _LYP_CF_EXACT = 3 / big(10) * cbrt(3 * big(π)^2)^2
const _LYP_CF2_EXACT = 2^(big(11) / 3) * _LYP_CF_EXACT
const _LYP_CF = (Float32(_LYP_CF_EXACT), Float64(_LYP_CF_EXACT))
const _LYP_CF2 = (Float32(_LYP_CF2_EXACT), Float64(_LYP_CF2_EXACT))
@inline _lyp_cf(::Type{R}) where {R} = convert(R, _LYP_CF_EXACT)
@inline _lyp_cf(::Type{Float32}) = _LYP_CF[1]
@inline _lyp_cf(::Type{Float64}) = _LYP_CF[2]
@inline _lyp_cf2(::Type{R}) where {R} = convert(R, _LYP_CF2_EXACT)
@inline _lyp_cf2(::Type{Float32}) = _LYP_CF2[1]
@inline _lyp_cf2(::Type{Float64}) = _LYP_CF2[2]

# x^(8/3), with the value x²·∛x², as one power series for a `Taylor`.
@inline _pow83(x::Real) = (x * x) * _pow23(x)
@inline _pow83(x::Taylor) = power_series(x, convert(typeof(value(x)), 8) / 3, _pow83(value(x)))

# The bound D of the argument of `fast_exp` (|x| ≤ D), 700 in Float64 and 85 in Float32. Base's
# `exp`, which the other types use, has no such bound.
@inline _lyp_exp_bound(::Type{R}) where {R} = convert(R, Inf)
@inline _lyp_exp_bound(::Type{Float64}) = 700.0
@inline _lyp_exp_bound(::Type{Float32}) = 85.0f0

# e^v for v ≤ D, with `fast_exp` called only inside its domain: e^v = e^a·e^(v − a) with
# a = max(v, −D). For −2D ≤ v < −D, v − a = v + D is exact (Sterbenz) and lies in [−D, 0); below
# −2D, e^v is below the smallest subnormal and is 0. The product of the two normal factors is
# rounded once, to a subnormal where e^v is one.
@inline function _lyp_exp(v::R) where {R <: Union{Float32, Float64}}
    D = _lyp_exp_bound(R)
    a = max(v, -D)
    r = v - a
    return ifelse(r < -D, zero(R), fast_exp(a) * fast_exp(max(r, -D)))
end
@inline _lyp_exp(v::Real) = exp(v)

# The floor D_X of the argument of X in `_lyp_exponential` (X ≥ e^(−D_X)): D in Float64 and the
# other types, D/2 = 42.5 in Float32. In Float32 e^(−85) is only about 10 times floatmin, so the
# density coefficients of X, X·(c·m/3)·(s/n) and smaller, are subnormal at a channel near n_thr
# where X is at its floor; e^(−42.5) is about 2^64 above floatmin and leaves them normal. The
# deficit e^(−Δ), Δ up to 2D below which it is 0, is carried by q and W. The tests' bounds do not
# separate the two floors at the orders evaluated in Float32 (0 and 1, `_float32_max_order`):
# measured over total densities 2^(−46.5) to 2^(−21) in steps of 2^(1/4), restricted and at five
# splits, at seven s² from 0 to s²_max and the σ_αβ of the tests, the largest error is 0.39 (order 0)
# and 0.22 (order 1) of its per-entry Float32 bound and 0.42 of `point_bound` with 42.5, and 0.35,
# 0.20 and 0.45 with 85.
@inline _lyp_x_bound(::Type{R}) where {R} = _lyp_exp_bound(R)
@inline _lyp_x_bound(::Type{Float32}) = 42.5f0

# X·e^(−δ) to first order in δ, the rounding error of the exponent cm = c·m: with r = 1 − n·m³ of the rounded m = n^(−1/3),
# c·n^(−1/3) = cm + δ, δ = cm·r/3 + (c·m − cm), where the residuals of the products come from fused multiply-adds. e^(−cm) amplifies
# a relative error of cm by cm, up to 700, and at orders 3 and 4 the σ term reaches densities below 1e-9 (`_lyp_c_s2_max`), where
# without this factor an error of 0.75 eps of cm exceeds the bounds of the tests. The other orders keep X.
@inline _lyp_exponent_residual(f::LYPCorrelation, X, n, m, cm) = X
@inline function _lyp_exponent_residual(f::LYPCorrelation, X, n::Union{Taylor{N, 3, M, R}, Taylor{N, 4, M, R}}, m, cm) where {N, M, R <: Union{Float32, Float64}}
    n0, m0, cm0, c = value(n), value(m), value(cm), convert(R, value(f.c))
    m2 = m0 * m0
    m3 = m2 * m0
    r = fma(-n0, m3, one(R)) - n0 * (fma(m2, m0, -m3) + fma(m0, m0, -m2) * m0)
    return X * (1 - (cm0 * r / 3 + fma(c, m0, -cm0)))
end

# The factors of the exponential e^(−cm) of (E2), m = n^(−1/3), with the powers of n it multiplies.
# The series of e^(−cm) is formed with its value raised to e^(−D_X) (`_lyp_x_bound`, `fast_exp` in
# its domain), and the deficit e^(−Δ), Δ = max(cm − D_X, 0), is moved into the factors that
# multiply it:
#     e^(−cm) = X·q,   e^(−cm)·n^(−5/3) = X·W,
# with X = exp(max(−cm, −D_X)) as a series, q = e^(−Δ) and W the series of n^(−5/3) with value
# e^(−Δ)·n^(−5/3) (`_lyp_w`), formed as one exponential. W is normal wherever e^(−cm)·n^(−5/3) is
# above e^(−D_X)·floatmin, so W·σ is accurate wherever e^(−cm)·n^(−5/3)·σ is representable, while
# e^(−cm) alone may not be; X is the last factor applied (see `_energy_density`), so the product is
# rounded once. Returns (X, q, W).
@inline function _lyp_exponential(f::LYPCorrelation, n, m)
    R = typeof(value(n))
    D = _lyp_x_bound(R)
    cm = f.c * m
    X = _lyp_exponent_residual(f, fast_exp(_raise(-cm, -D)), n, m, cm)
    Δ = max(value(cm) - D, zero(R))
    q = _lyp_exp(-Δ)
    n0 = value(n)
    w = ifelse(Δ > 0, _lyp_exp(-Δ - convert(R, 5) / 3 * fast_log(n0)), inv(n0 * _pow23(n0)))
    return X, q, _lyp_powm53(n, w)
end

# `_lyp_exponential` where Δ = 0 (c·m ≤ D_X): X = e^(−cm), q = 1 and W = n^(−5/3), the same
# operations with q = e^0 = 1 and the deficit left out.
@inline function _lyp_exponential_normal(f::LYPCorrelation, n, m)
    R = typeof(value(n))
    cm = f.c * m
    X = _lyp_exponent_residual(f, fast_exp(_raise(-cm, -_lyp_x_bound(R))), n, m, cm)
    n0 = value(n)
    return X, one(R), _lyp_powm53(n, inv(n0 * _pow23(n0)))
end

# The series of n^(−5/3) with the value w (a number: w itself).
@inline _lyp_powm53(n::Taylor, w) = power_series(n, -convert(typeof(value(n)), 5) / 3, w)
@inline _lyp_powm53(::Real, w) = w

# 1/(1 + dm) and δ = cm + dm/(1 + dm) of (E2).
@inline function _lyp_aux(f::LYPCorrelation, m)
    dm = f.d * m
    i = inv(1 + dm)
    return i, f.c * m + dm * i
end

# (E4), second form, with the factors of `_lyp_exponential` (e^(−cm) = X·q, e^(−cm)·n^(−5/3) = X·W):
#     e = −a·i·n − X·{a·b·i·[C_F·(n·q) − (3 + 7δ)/72·(W·σ)]},   i = 1/(1 + dm),
# so that no power of n beyond n^(−5/3) is formed. σ is raised to the floor σ_thr² (rule 3). The
# σ term is formed as W·((a·b·(3 + 7δ)/72)·σ): W·σ alone overflows in Float32 where σ is near
# floatmax at n near 1, inside s²_max, since its density coefficients exceed its value by up to
# |C(−5/3, k)|, while a·b·(3 + 7δ)/72·σ is below floatmax/1000 there. The density is raised to
# n_thr only to keep the fast functions in their domains; every point that the raise moves is cut
# off (rule 1).
@inline _energy_density(f::LYPCorrelation, ρ, σ) = _lyp_restricted(f, ρ, σ, Val(true))

# The restricted energy at the default seeds where `_seeds_raised` is false: Δ = 0 there
# (`_lyp_exponential_normal`), which gives the outputs of `_energy_density` bit for bit.
@inline _energy_density_default(f::LYPCorrelation, ρ::Taylor, σ::Taylor) = (_lyp_restricted(f, ρ, σ, Val(false)), false)

@inline function _lyp_restricted(f::LYPCorrelation, ρ, σ, deficit::Val)
    R = typeof(value(ρ))
    n = _raise(ρ, f.thresholds.density)
    g = _raise(σ, f.thresholds.sigma_floor)
    m = fast_invcbrt(n)
    i, δ = _lyp_aux(f, m)
    X, q, W = deficit isa Val{true} ? _lyp_exponential(f, n, m) : _lyp_exponential_normal(f, n, m)
    ab = f.a * f.b
    Y = i * (ab * (_lyp_cf(R) * (n * q)) - W * ((ab * (3 + 7 * δ) / 72) * g))
    return -((f.a * i) * n) - X * Y
end

# (E1) with the last three brace terms in the right-hand form of (E3), and with ω combined with the
# density powers it multiplies: with x_σ = n_σ/n and P = x_α·x_β,
#     e = −4a·i·n·P − X·{a·b·i·[2^(11/3)·C_F·(n·q)·P·(x_α^(8/3) + x_β^(8/3)) + W·S]},
#     S = P·[(47 − 7δ)/18·σ − (45 − δ)/18·(σ_αα + σ_ββ) − (δ − 11)/9·(x_α·σ_αα + x_β·σ_ββ)]
#         − (4/3)·σ_αβ − x_α²·σ_ββ − x_β²·σ_αα,
# σ = σ_αα + 2σ_αβ + σ_ββ, i, X, q and W as in the restricted form. S is evaluated with σ
# substituted, as one coefficient per σ component:
#     S = c_αα·σ_αα + c_αβ·σ_αβ + c_ββ·σ_ββ,   c_αβ = P·(47 − 7δ)/9 − 4/3,
#     c_αα = P·[(1 − 3δ)/9 − (δ − 11)/9·x_α] − x_β²,   c_ββ = P·[(1 − 3δ)/9 − (δ − 11)/9·x_β] − x_α²,
# each c carrying the factor a·b, and the sum multiplied by W: W·(a·b·S). The terms of the bracket
# as written exceed S by up to the factor (47/18)/((3 + 7δ)/72) (at n_α = n_β), and overflow where
# W·σ is within that factor of floatmax; the coefficients c are formed from P, δ and x_σ alone. W·σ
# itself overflows in Float32 where σ is near floatmax at n near 1, inside s²_max: its density
# coefficients exceed its value by up to |C(−5/3, k)| (5/3 at order 1, 20/9 at order 2), while
# a·b·c·σ, with a·b about 1/150 and |c| ≤ 4/3, stays below floatmax/100 there. The two terms of
# c_αβ cancel where P·(47 − 7δ)/9 is near 4/3, to −1/36 at n_α = n_β and δ → 0 (large n). Every
# term of S is proportional to n_β or n_β² as n_β → 0 (E3), so nothing cancels there.
#
# Along the larger channel the derivatives of n·P = n_α·n_β/n are of the order of x_min², the
# square of the smaller channel's fraction x_min = n_min/n, while those of each fraction x_σ are of
# order x_min; formed from n_α/n and n_β/n, they would be differences of terms of order x_min. So
# the fraction of the smaller channel is formed as its quotient x_min, that of the larger as
# 1 − x_min, and n·P as n_min·(1 − x_min) (`_lyp_fractions`): along the larger channel the
# coefficients of x_min come from the quotient recurrence and those of 1 − x_min are theirs
# negated, so no coefficient of n·P, P or x_σ is a difference of nearly equal terms. This covers
# −4a·i·n·P and (n·q)·P·(x_α^(8/3) + x_β^(8/3)) of (E1), and P and x_σ in S.
#
# Rule 2: each channel is raised to n_thr
# and the derivatives are those of the energy at the raised channels, n_r·ε; the value is n·ε with
# the caller's n. Rule 3: σ_αα and σ_ββ are raised to the floor and σ_αβ is used as given.
@inline function _energy_density(f::LYPCorrelation, ρ::Tuple, σ::Tuple)
    e, n = _lyp_polarized(f, ρ, σ, Val(true), false)
    return _lyp_caller_density(e, value(ρ[1]) + value(ρ[2]), value(n), ρ)
end

# The polarized energy at the default seeds where `_seeds_raised` is false: Δ = 0 there
# (`_lyp_exponential_normal`), which gives the outputs of `_energy_density` bit for bit.
@inline function _energy_density_default(f::LYPCorrelation, ρ::Tuple, σ::Tuple)
    e, n = _lyp_polarized(f, ρ, σ, Val(true), false, Val(false))
    return _lyp_caller_density(e, value(ρ[1]) + value(ρ[2]), value(n), ρ), false
end

# The polarized e at the raised channels and the total n of the raised channels. With `Val(true)`
# the brace holds x_α^(8/3) + x_β^(8/3); with `Val(false)` it holds only the term of the larger
# channel, x_α^(8/3) where `beta` (n_β the smaller channel), x_β^(8/3) otherwise. With
# `deficit = Val(false)` the exponential is `_lyp_exponential_normal`.
@inline function _lyp_polarized(f::LYPCorrelation, ρ::Tuple, σ::Tuple, both::Val, beta::Bool, deficit::Val = Val(true))
    thr = f.thresholds
    R = typeof(value(ρ[1]))
    na = _raise(ρ[1], thr.density)
    nb = _raise(ρ[2], thr.density)
    saa = _raise(σ[1], thr.sigma_floor)
    sab = σ[2]
    sbb = _raise(σ[3], thr.sigma_floor)
    n = na + nb
    xa, xb, nP = _lyp_fractions(na, nb, n)
    P = xa * xb
    m = fast_invcbrt(n)
    i, δ = _lyp_aux(f, m)
    X, q, W = deficit isa Val{true} ? _lyp_exponential(f, n, m) : _lyp_exponential_normal(f, n, m)
    c1 = (1 - 3 * δ) / 9
    c2 = (δ - 11) / 9
    ab = f.a * f.b
    caa = ab * (P * (c1 - c2 * xa) - xb * xb)
    cab = ab * (P * (47 - 7 * δ) / 9 - convert(R, 4) / 3)
    cbb = ab * (P * (c1 - c2 * xb) - xa * xa)
    WS = W * (caa * saa + cab * sab + cbb * sbb)
    Y = i * ((((_lyp_cf2(R) * q) * ab) * nP) * _lyp_pow83s(both, beta, xa, xb) + WS)
    return -((4 * (f.a * i)) * nP) - X * Y, n
end

# (x_α, x_β, n·P) of (E1) at the channels n_α, n_β and their total n: x_min = n_min/n for the
# smaller channel (n_β where value(n_α) ≥ value(n_β), otherwise n_α), 1 − x_min for the larger,
# and n·P = n_min·(1 − x_min) (see `_energy_density`). n_α and n_β may be series of different
# variable masks; adding the other's zero gives both operands of the select the joint mask, so
# n_min has one concrete type (a select of two types is a Union).
@inline function _lyp_fractions(na, nb, n)
    larger_a = value(na) >= value(nb)
    nmin = ifelse(larger_a, nb + zero(na), na + zero(nb))
    xmin = nmin / n
    xmax = 1 - xmin
    return ifelse(larger_a, xmax, xmin), ifelse(larger_a, xmin, xmax), nmin * xmax
end

@inline _lyp_pow83s(::Val{true}, beta, xa, xb) = _pow83(xa) + _pow83(xb)
@inline _lyp_pow83s(::Val{false}, beta, xa, xb) = _pow83(ifelse(beta, xa, xb))

# The brace term of the smaller channel σ (n_β where `beta`),
# −X·a·b·i·2^(11/3)·C_F·(n·q)·P·x_σ^(8/3) of (E1) with X, q, i and n·P as in `_lyp_polarized`, as (t, E)
# with the term equal to t·2^E. x_σ^(8/3) is formed as (x_σ·2^(−3j))^(8/3)·2^(8j), j = (e − 1) ÷ 3
# (truncated toward zero) with e the exponent of `frexp` (x_σ ∈ [2^(e−1), 2^e)), which leaves
# x_σ·2^(−3j) in [2^(−2), 2) for x_σ ≤ 1, so that the series t has a value near that of n_σ·x_σ times the other
# factors, and its coefficients stay normal where x_σ^(8/3) itself is below floatmin: x_σ =
# n_thr/n_max is 2e-129 in Float64 at order 10, and x_σ^(8/3) about 6e-344.
@inline function _lyp_minority_term(f::LYPCorrelation, ρ::Tuple, beta::Bool)
    thr = f.thresholds
    R = typeof(value(ρ[1]))
    na = _raise(ρ[1], thr.density)
    nb = _raise(ρ[2], thr.density)
    n = na + nb
    xa, xb, nP = _lyp_fractions(na, nb, n)
    m = fast_invcbrt(n)
    i, _ = _lyp_aux(f, m)
    X, q, _ = _lyp_exponential(f, n, m)
    x = ifelse(beta, xb, xa)
    j = (frexp(value(x))[2] - 1) ÷ 3
    M = _pow83(x * ldexp(one(R), -3 * j))
    return -(X * (i * ((((_lyp_cf2(R) * q) * (f.a * f.b)) * nP) * M))), 8 * j
end

# The energy e_r at the raised channels with the value n·ε, ε = e_r/n_r, for the caller's total n:
# for `Taylor` inputs only the value changes (the derivatives are those of e_r); for plain inputs
# (a functional with `Taylor` parameters) the whole series is n·ε. Where no channel was raised,
# e_r is returned unchanged.
@inline _lyp_caller_density(e, n, nr, ::Tuple{Taylor, Taylor}) = _with_value(e, ifelse(n == nr, value(e), n * (value(e) / nr)))
@inline _lyp_caller_density(e, n, nr, ::Tuple{Real, Real}) = ifelse(n == nr, e, e * (n / nr))

# The seeds: the default GGA seeds (`_seed_scales` of `AbstractGGA`), polarized at the channels
# raised to n_thr (rule 2), so that every point whose raised channels agree is the same computation
# and its derivatives agree bit for bit; and each σ component seeded at least at `_lyp_sigma_seed`.
@inline function _seed_scales(f::LYPCorrelation, k::Val, ρ::R, σ::R) where {R}
    s = @invoke _seed_scales(f::AbstractGGA, k::Val, ρ::R, σ::R)
    g = _lyp_sigma_seed(f, max(ρ, convert(R, f.thresholds.density)))
    return (s[1], max(s[2], g))
end

@inline function _seed_scales(f::LYPCorrelation, k::Val, ρ::NTuple{2, R}, σ::NTuple{3, R}) where {R}
    t = convert(R, f.thresholds.density)
    a, b = max(ρ[1], t), max(ρ[2], t)
    s = @invoke _seed_scales(f::AbstractGGA, k::Val, (a, b)::NTuple{2, R}, σ::NTuple{3, R})
    g = _lyp_sigma_seed(f, a + b)
    return (s[1], s[2], max(s[3], g), max(s[4], g), max(s[5], g))
end

# The smallest σ seed scale at the total density n (raised): 2^32·floatmin(R)/v with
# v = a·b·e^(−cm)·n^(−5/3)·(3 + 7δ)/(72(1 + dm)), the restricted vsigma, formed as one exponential
# of its logarithm and clamped to [e^(−D), 2^(⌊e/2⌋)], e = exponent(floatmax(R)). e is affine in σ,
# so the σ seed s scales only the coefficients of first order in σ, which are vsigma·s times the
# density factors. With the default seed, 4(3π²)^(2/3)·n^(8/3), those coefficients are below
# floatmin where e^(−cm) is small (Float64 n near 4e-11, Float32 near 2e-8) while vsigma and
# v2rhosigma are normal, and they lose their digits; with s ≥ 2^32·floatmin/v the coefficient of
# vsigma is at least 2^32·floatmin. The factor 2^32 covers the polarized σ coefficients, which are
# smaller than that of vsigma by the factor |c_σσ|·72/(3 + 7δ) (c_σσ of the polarized form, about
# proportional to the other channel's fraction n_σ'/n for the larger channel σ); it covers the σ
# coefficients only. The density coefficients of X, which multiply the σ coefficients of Y in the
# cross derivatives in ρ and σ, are kept normal by the floor of X (`_lyp_x_bound`). Where v is
# normal the bound is at most 2^32, so the upper clamp applies only where vsigma underflows; it
# keeps s and 1/s finite. The σ coefficient of W·σ is W·s, at most about
# v·s/(X·a·b·i·(3 + 7δ)/72) with X ≥ e^(−D_X) of `_lyp_exponential`, which is finite in both types.
@inline function _lyp_sigma_seed(f::LYPCorrelation, n::R) where {R}
    m = fast_invcbrt(n)
    c, d = convert(R, value(f.c)), convert(R, value(f.d))
    cm, dm = c * m, d * m
    i = inv(1 + dm)
    v0 = (convert(R, value(f.a)) * convert(R, value(f.b)) * i) * (3 + 7 * (cm + dm * i)) / 72
    L = 32 * log(convert(R, 2)) + log(floatmin(R)) + cm + convert(R, 5) / 3 * fast_log(n) - fast_log(v0)
    hi = (exponent(floatmax(R)) ÷ 2) * log(convert(R, 2))
    return fast_exp(clamp(L, -_lyp_exp_bound(R), hi))
end

# The value of the series W of `_lyp_exponential` at the total density n: e^(−Δ)·n^(−5/3).
@inline function _lyp_w(f::LYPCorrelation, n::R) where {R}
    Δ = max(convert(R, value(f.c)) * fast_invcbrt(n) - _lyp_x_bound(R), zero(R))
    return ifelse(Δ > 0, _lyp_exp(-Δ - convert(R, 5) / 3 * fast_log(n)), inv(n * _pow23(n)))
end

# The seed of a density with the default seed s at the total n of the raised channels, at order K:
# the coefficients of W in that density are those of `_coefficients_low` with a = 5/3, x = n and w
# the value of W. Where w ≥ L (`_coefficient_floor`) and one of orders 1 to K is below L, the seed
# is raised (`_raised_seed`) to at most n, which suffices since |C(−5/3, k)| ≥ 1; otherwise it is s.
# It is the smaller channel of a nearly polarized point at a large total density that is raised:
# its default seed is n_σ or n_thr, and (n_σ/n)^k falls below L/w.
@inline function _lyp_channel_seed(k::Val, n::R, w::R, s::R) where {R}
    _lyp_channel_low(k, n, w, s) || return s
    return _raised_seed(k, convert(R, 5) / 3, n, fast_log(w), s, n)
end

# Whether `_lyp_channel_seed` raises the seed s.
@inline function _lyp_channel_low(k::Val, n::R, w::R, s::R) where {R}
    L = _coefficient_floor(R)
    return (w >= L) & _coefficients_low(k, convert(R, 5) / 3, s / n, w, L)
end

# The density seeds of a polarized point at order K with the default seeds s (`_seed_scales`),
# each raised by `_lyp_channel_seed`.
@inline function _lyp_density_seeds(f::LYPCorrelation, k::Val, ρ::NTuple{2, R}, s::Tuple) where {R}
    t = convert(R, f.thresholds.density)
    n = max(ρ[1], t) + max(ρ[2], t)
    w = _lyp_w(f, n)
    return _lyp_channel_seed(k, n, w, s[1]), _lyp_channel_seed(k, n, w, s[2])
end

# Whether `_lyp_density_seeds` raises one of the seeds `s`, free of branches.
@inline function _lyp_density_low(f::LYPCorrelation, k::Val, ρ::NTuple{2, R}, s::Tuple) where {R}
    t = convert(R, f.thresholds.density)
    n = max(ρ[1], t) + max(ρ[2], t)
    w = _lyp_w(f, n)
    return _lyp_channel_low(k, n, w, s[1]) | _lyp_channel_low(k, n, w, s[2])
end

# Polarized derivatives. Where neither density seed is raised (`_lyp_density_seeds`), the series of
# `_energy_density` at the seeds `_seed_scales`. Where the seed of the smaller channel σ is raised
# above its default, a seed that keeps the coefficients of W normal makes those of x_σ^(8/3) grow
# as (s/n_σ)^k, past floatmax at high orders and large n. The energy is then the sum of two series:
# e without the brace term in x_σ^(8/3), at the raised seeds, and that term (`_lyp_minority_term`),
# t·2^E, at the default seeds. Each is converted to derivatives at its own seeds, the derivatives of
# t are scaled by 2^E (exact where the result is normal), and the two are added entry by
# entry. Inlined into `_evaluate` up to order 4; above, with both paths, a polarized call takes many
# times longer to compile inlined (order 10), so it is called.
@inline _derivatives_at(f::LYPCorrelation, k::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) where {K} =
    K <= 4 ? _lyp_derivatives_at(f, k, ρ, σ) : _lyp_derivatives_at_called(f, k, ρ, σ)

@noinline _lyp_derivatives_at_called(f, k, ρ, σ) = _lyp_derivatives_at(f, k, ρ, σ)

@inline function _lyp_derivatives_at(f::LYPCorrelation, ::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) where {K}
    R = _result_type(f, ρ, σ)
    r = (convert(R, ρ[1]), convert(R, ρ[2]))
    g = (convert(R, σ[1]), convert(R, σ[2]), convert(R, σ[3]))
    x = (r..., g...)
    s = _seed_scales(f, Val(K), r, g)
    K < _LYP_FINITE_ORDER && return _lyp_derive_polarized(f, Val(K), x, s)
    return _lyp_finite_derivatives(f, Val(K), Val(2), Val(3), x, s)
end

# The polarized derivatives at the seeds `s` (see `_derivatives_at`).
@inline function _lyp_derive_polarized(f::LYPCorrelation, ::Val{K}, x::NTuple{5, R}, s::NTuple{5, R}) where {K, R}
    _lyp_may_split(R, Val(K)) || return _lyp_derive_unsplit(f, Val(K), x, s)
    sa, sb = _lyp_density_seeds(f, Val(K), (x[1], x[2]), s)
    ((sa == s[1]) & (sb == s[2])) && return _lyp_derive_unsplit(f, Val(K), x, s)
    return _lyp_split_derive(f, Val(K), x, (sa, sb, s[3], s[4], s[5]), s, sb != s[2])
end

# `_lyp_derivatives_at` on the unsplit side of `_lyp_derive_polarized`. `_raised_split` holds where
# `_lyp_density_low` does: at least every point where it splits (`_raised_seed` may still return the
# seed unchanged).
@inline function _derivatives_raised(f::LYPCorrelation, ::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) where {K}
    _may_raised_split(f, Val(K), typeof(ρ)) || return _derivatives_at(f, Val(K), ρ, σ)
    R = _result_type(f, ρ, σ)
    r = (convert(R, ρ[1]), convert(R, ρ[2]))
    g = (convert(R, σ[1]), convert(R, σ[2]), convert(R, σ[3]))
    return _lyp_derive_unsplit(f, Val(K), (r..., g...), _seed_scales(f, Val(K), r, g))
end
@inline function _raised_split(f::LYPCorrelation, ::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) where {K}
    R = _result_type(f, ρ, σ)
    r = (convert(R, ρ[1]), convert(R, ρ[2]))
    g = (convert(R, σ[1]), convert(R, σ[2]), convert(R, σ[3]))
    return _may_raised_split(f, Val(K), typeof(ρ)) & _lyp_density_low(f, Val(K), r, _seed_scales(f, Val(K), r, g))
end
@inline _may_raised_split(f::LYPCorrelation, k::Val{K}, ::Type{X}) where {K, X <: NTuple{2, Real}} =
    (K < _LYP_FINITE_ORDER) & _lyp_may_split(promote_type(_number_type(f), eltype(X)), k)

# `_derive` polarized. Above order 4 the output fields are formed from the energy series in a
# function of their own (`_lyp_derived_called`). With the two in one function, LLVM's optimization
# of that function, mostly InstCombine, takes 4.5 GB at order 10, and the allocation proof of
# order 11 (AllocCheck, which optimizes the whole call graph) peaks near 27 GB resident; with them
# separated, the proof peaks near 2.3 GB. The outputs are the same bit for bit.
@inline _lyp_derive_unsplit(f::LYPCorrelation, k::Val{K}, x, s) where {K} = K <= 4 ? _derive(f, k, Val(2), Val(3), x, s) :
    _lyp_derived_called(f, k, x, s, _energy_density(f, _group(Val(2), Val(3), _seed(k, x, s))...))

@noinline _lyp_derived_called(f::LYPCorrelation, k::Val, x, s, e) = _derived(f, k, Val(2), Val(3), x, s, e)

# Restricted derivatives: those of `AbstractGGA` below `_LYP_FINITE_ORDER`, and from it on the
# entries of `_lyp_finite_derivatives`.
@inline function _derivatives_at(f::LYPCorrelation, k::Val{K}, ρ::Real, σ::Real) where {K}
    R = _result_type(f, ρ, σ)
    x = (convert(R, ρ), convert(R, σ))
    s = _seed_scales(f, k, x...)
    K < _LYP_FINITE_ORDER && return _derive(f, k, Val(1), Val(1), x, s)
    return _lyp_finite_derivatives(f, k, Val(1), Val(1), x, s)
end

# The derivatives at the seeds `s`, polarized (`nρ` = 2, `nσ` = 3) or restricted (1, 1). From
# `_LYP_FINITE_ORDER` on, `_lyp_finite_derivatives` evaluates them inlined at the default seeds, and
# called at the second seeds, which are formed only at points with a non-finite entry.
@inline _lyp_derive(f::LYPCorrelation, k::Val, ::Val{2}, ::Val{3}, x, s) = _lyp_derive_polarized(f, k, x, s)
@inline _lyp_derive(f::LYPCorrelation, k::Val, ::Val{1}, ::Val{1}, x, s) = _derive(f, k, Val(1), Val(1), x, s)
@noinline _lyp_derive_called(f::LYPCorrelation, k::Val, nρ::Val, nσ::Val, x, s) = _lyp_derive(f, k, nρ, nσ, x, s)

# The lowest order at which an entry of first order in σ can overflow in its conversion while its
# value is finite. `derivatives` forms the entry ∂^α∂_σ e (α a multi-index in the densities) as
# c·Π_ρ·(1/s_σ), with c its coefficient and Π_ρ the density factors j/s_n, applied first; the
# partial product c·Π_ρ equals the entry times the σ seed s_σ. With s_σ ≥ |σ| (`_sigma_seed`) it is
# at least as large as σ·∂^α∂_σ e, the σ part of the density derivative ∂^α e, one order lower. The
# σ parts of ∂^α e may each exceed floatmax where ∂^α e does not: with σ_αβ = −√σ_αα·√σ_ββ they
# cancel. In Float64 at order 4, at (n_α, n_β) = (9.5367431640625e-7, 1e-6),
# σ = (7.058318925817854e291, −7.51913407432727e291, 8.010034375311026e291) (s² just below
# s²_max(Float64, 4)), two entries of v4rho3sigma (exact 2.7e16) have the partial product 2.0e308
# and are +Inf. Measured over every power of 2^(1/2) of the total density from 2^−46 to n_max, five
# splits, s² = (1 − 2^−10)·s²_max and the σ_αβ of the tests (`sigma_ab_variants`), the largest
# partial product |∂^α∂_σ e|·s_σ of the exact entries is 2^1032 at order 4 and at most 2^850 at
# orders 1 to 3, where s²_max is 2^756 or less; in Float32, 2^116 at order 1, above which Float32
# is evaluated in Float64 (`_float32_max_order`).
const _LYP_FINITE_ORDER = 4

# From `_LYP_FINITE_ORDER` on, the entries of first order in σ. Above order 10 the limits of order
# 10 apply (`_lyp_c_s2_max`), and the partial products reach past floatmax at the σ of those limits
# as well: at n = 1e-6, σ = 7.900298020365633e252 (s² = s²_max(Float64, 10)) v10rho10 is +Inf at
# order 10 and the partial product of v11rho10sigma (exact 3.2e61) is 2.5e314.
#
# The derivatives are therefore formed twice: at the seeds `s` (d), and at the seeds with each σ
# seed s_σ = m·2^E, m ∈ [1, 2), replaced by m (`_lyp_unit_sigma_seeds`, u). e is affine in σ and no
# product in `_energy_density` has two factors that depend on σ, so every coefficient of first order
# in a σ component is linear in that component's seed, and every other coefficient is independent
# of it: each coefficient of u is that of d times 2^(−E), exactly wherever both are normal, and
# 1/m = 2^E·(1/s_σ) likewise, so u equals d bit for bit there. In u the partial product c·Π_ρ is
# the entry times m < 2: it overflows only with the entry. Each entry is that of d where it is
# finite, and that of u elsewhere (`_lyp_finite`). Where an entry of d overflows and the entry is
# finite, |entry| > floatmax/s_σ, and its coefficient in u, (entry)·m/Π_ρ, is above
# floatmax/(s_σ·Π_ρ), which is above floatmin wherever s_σ·Π_ρ ≤ 2^(2·exponent(floatmax) − 1). With
# s_σ < 2^(exponent(floatmax) + 1) that holds while Π_ρ ≤ 2^(exponent(floatmax) − 2); in Float64,
# Π_ρ ≤ (K − 1)!/n_thr^(K − 1) (each density seed is at least n_thr) is below 2^488 at order 11 and
# below 2^1020 to order 21 with the default n_thr of 1e-14. The coefficient is then normal and the
# entry keeps its digits.
#
# u is formed only where some entry of d is not finite (`_lyp_all_finite`); elsewhere the result is d.
@inline function _lyp_finite_derivatives(f::LYPCorrelation, k::Val, nρ::Val, nσ::Val, x, s)
    d = _lyp_derive(f, k, nρ, nσ, x, s)
    _lyp_all_finite(d) && return d
    return _lyp_finite(d, _lyp_derive_called(f, k, nρ, nσ, x, _lyp_unit_sigma_seeds(s, nρ)))
end

# Field by field in generated code, as `_outputs_in`: an `ntuple` over the fields, which differ in
# type, infers a non-concrete result at 78 fields (polarized, order 11).
@generated function _lyp_finite(d::NamedTuple{names}, u::NamedTuple{names}) where {names}
    return CodeGen._lyp_finite(names)
end
@inline _lyp_finite(d::NTuple{L, Real}, u::NTuple{L, Real}) where {L} = ntuple(i -> _lyp_finite(d[i], u[i]), Val(L))
@inline _lyp_finite(d::Real, u::Real) = ifelse(isfinite(d), d, u)

@generated function _lyp_all_finite(d::NamedTuple{names}) where {names}
    return CodeGen._lyp_all_finite(names)
end
@inline _lyp_all_finite(d::NTuple{L, Real}) where {L} = all(isfinite, d)
@inline _lyp_all_finite(d::Real) = isfinite(d)

# The seeds `s` with each σ seed m·2^E, m ∈ [1, 2), replaced by m; `nρ` density seeds come first.
@inline _lyp_unit_sigma_seeds(s::Tuple, ::Val{nρ}) where {nρ} = ntuple(i -> i <= nρ ? s[i] : significand(s[i]), Val(length(s)))

# The default seeds of `_lyp_derivatives_at` are those of `_seed_scales` with neither density seed
# raised and, below, no σ seed raised. `_seeds_raised` is true wherever the test of
# `_lyp_channel_seed` is, for either channel:
# with Δ = 0, w = n^(−5/3) is at least w_lb = 1/n for n ≤ 1 and 1/n² above, and the test
# `_coefficients_low` falls with w (its condition w ≥ L is left out); Δ > 0 needs c·n^(−1/3) > D_X,
# n < (c/D_X)³, and below twice that the test is `_lyp_band_raised`. Outside that band, one
# division and no root.
# From `_LYP_FINITE_ORDER` on the default path is `_derivatives_at` itself, and no point is tested.
@inline _may_raise(::LYPCorrelation, ::Type{S}, k::Val{K}) where {S, K} =
    (K < _LYP_FINITE_ORDER) & (_lyp_may_split(S, k) | _lyp_plain_default(S, k))
@inline _derivatives_default(f::LYPCorrelation, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) = _lyp_derivatives_default(f, k, ρ, σ)
# In Float64 below `_LYP_FINITE_ORDER` the default path, restricted and polarized, has neither the
# deficit of `_lyp_exponential` nor the σ seed of `_lyp_sigma_seed` (`_lyp_plain_default`), and
# `_seeds_raised` is true below n_d = 2·(c/D_X)³ = 9.5e-11 at the total density n of the raised
# channels. At n ≥ n_d, c·n^(−1/3) is at most 2^(−1/3)·D_X, so Δ = 0; and the σ seed of
# `_lyp_sigma_seed`, e^L, is below every default σ seed, which is at least 4(3π²)^(2/3)·n^(8/3):
# L − log(4(3π²)^(2/3)·n^(8/3)) = 32·log 2 + log floatmin − log(4(3π²)^(2/3)) + c·n^(−1/3) − log n
# − log v₀ falls with n but for −log v₀, which rises by less than 0.5 from n_d up (to
# −log(3ab/72) = 8.2), and is −104 at n_d in Float64 and −12.5 in Float32. Both seeds and the
# energy are then those of `_derivatives_at`.
@inline _lyp_plain_default(::Type, ::Val) = false
@inline _lyp_plain_default(::Type{Float64}, ::Val{K}) where {K} = K < _LYP_FINITE_ORDER
# In Float32, n_d = 4.2e-7 lies inside the densities of a grid: about 28 % of the points of the
# speed bench's grid draw are below it, and testing them and evaluating them again costs more than
# the deficit and the σ seed at every point. The default path is then `_derivatives_raised`, free of
# branches: `_derivatives_at` but for the split of polarized derivatives, whose points
# `_seeds_raised` tests (`_raised_split_possible`).
@inline function _lyp_derivatives_default(f::LYPCorrelation, k::Val{K}, x::Vararg{Any, N}) where {K, N}
    K < _LYP_FINITE_ORDER || return (_derivatives_at(f, k, x...), false)
    _lyp_plain_default(_result_type(f, x...), k) && return _gga_derivatives_default(f, k, x...)
    return (_derivatives_raised(f, k, x...), false)
end
@inline _default_seed_scales(f::LYPCorrelation, k::Val, ρ::R, σ::R) where {R} = @invoke _seed_scales(f::AbstractGGA, k::Val, ρ::R, σ::R)
@inline function _default_seed_scales(f::LYPCorrelation, k::Val, ρ::NTuple{2, R}, σ::NTuple{3, R}) where {R}
    t = convert(R, f.thresholds.density)
    return @invoke _seed_scales(f::AbstractGGA, k::Val, (max(ρ[1], t), max(ρ[2], t))::NTuple{2, R}, σ::NTuple{3, R})
end
@inline _derivatives_default(f::LYPCorrelation, k::Val, ρ::Real, σ::Real) = _lyp_derivatives_default(f, k, ρ, σ)
@inline function _seeds_raised(f::LYPCorrelation, k::Val, ρ::Real, σ::Real)
    R = _result_type(f, ρ, σ)
    n = max(convert(R, ρ), convert(R, f.thresholds.density))
    return _lyp_plain_default(R, k) & (n < 2 * (convert(R, value(f.c)) / _lyp_x_bound(R))^3)
end
@inline _seeds_raised(f::LYPCorrelation, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) = first(_seeds_raised_split(f, k, ρ, σ))
@inline function _seeds_raised_split(f::LYPCorrelation, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real})
    p, lowd = _lyp_seed_tests(f, k, ρ, σ)
    return p | (_lyp_plain_default(_result_type(f, ρ, σ), k) & lowd), p
end

# The two parts of `_seeds_raised`, from one computation: the test of the density seeds of
# `_lyp_channel_seed` (`_raised_split_possible`), true wherever `_lyp_density_low` is, so wherever
# `_raised_split` is; and whether n is in the band n < 2·(c/D_X)³.
@inline function _lyp_seed_tests(f::LYPCorrelation, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real})
    R = _result_type(f, ρ, σ)
    r = (convert(R, ρ[1]), convert(R, ρ[2]))
    t = convert(R, f.thresholds.density)
    m = _seed_minimum(R)
    ra, rb = max(r[1], t), max(r[2], t)
    n = ra + rb
    v = inv(n)
    w = ifelse(n <= 1, v, v * v)
    a = convert(R, 5) / 3
    L = _coefficient_floor(R)
    @inline low(x) = _coefficients_low(k, a, _density_seed(f, x, m) * v, w, L)
    lowd = n < 2 * (convert(R, value(f.c)) / _lyp_x_bound(R))^3
    # The coefficients of `_coefficients_low` grow with r, and the seed with the channel: the smaller
    # channel decides.
    x = min(ra, rb)
    return _lyp_may_split(R, k) & (_lyp_band_raised(f, k, n, x, m, lowd) | (!lowd & low(x))), lowd
end

# `_seeds_raised` in the band n < 2·(c/D_X)³ (`lowd`), where Δ may be positive: true there. In
# Float32 that band reaches n = 4e-7, inside the densities of a grid, and the test there is that of
# `_lyp_channel_seed`, (w ≥ L) & `_coefficients_low`, with log w = −Δ − (5/3)·log n bounded from
# above for w ≥ L and from below, as a power of two, for the coefficients, and r = s/n from below,
# each with the binary exponents of n and of the seeds s (log₂ x ∈ [e, e + 1)) and with a margin of
# 1 in log w for the roundings: both conditions then hold wherever those of `_lyp_channel_seed` do
# (below 2^(−126) the power is 2^(−126), which is below L, where w ≥ L). Free of calls: the
# exponential and logarithms of `_lyp_w` cost more than the rest of the test.
@inline _lyp_band_raised(f::LYPCorrelation, k::Val, n::R, x::R, m::R, lowd::Bool) where {R} = lowd
@inline function _lyp_band_raised(f::LYPCorrelation, k::Val, n::Float32, x::Float32, m::Float32, lowd::Bool)
    l2 = log(2.0f0)
    Δ = max(convert(Float32, value(f.c)) * fast_invcbrt(n) - _lyp_x_bound(Float32), 0.0f0)
    en = _exponent2(n)
    a = 5.0f0 / 3
    L = _coefficient_floor(Float32)
    lw = -Δ - a * (en + 1) * l2 - 1
    wl = _pow2(floor(lw / l2))
    big = -Δ - a * en * l2 + 1 >= log(L)
    nu = 2 * _pow2_floor(n)
    return lowd & big & _coefficients_low(k, a, _pow2_floor(_density_seed(f, x, m)) / nu, wl, L)
end


# Whether `_derivatives_at` can take the split path in the type R at order K: in Float32 and Float64
# from order 1. At order 0 no seed is raised (`_coefficients_low`), and in the other types (BigFloat)
# L = 2^(p+2)·floatmin(R) lies far below every coefficient, so neither compiles that path.
@inline _lyp_may_split(::Type{R}, ::Val{K}) where {R, K} = false
@inline _lyp_may_split(::Type{<:Union{Float32, Float64}}, ::Val{K}) where {K} = K > 0

# Not inlined into `_derivatives_at`: it is the rare path, and inlined beside the series of `_derive`
# it makes the compilation of a polarized call at order 6 and above many times slower.
@noinline function _lyp_split_derive(f::LYPCorrelation, ::Val{K}, x::NTuple{5, R}, s::NTuple{5, R}, s0::NTuple{5, R}, beta::Bool) where {K, R}
    ρ, σ = _group(Val(2), Val(3), _seed(Val(K), x, s))
    e, n = _lyp_polarized(f, ρ, σ, Val(false), beta)
    ρ0, _ = _group(Val(2), Val(3), _seed(Val(K), x, s0))
    t, E = _lyp_minority_term(f, ρ0, beta)
    d = derivatives(e, map(inv, s))
    d0 = derivatives(t, map(inv, s0))
    nc, nr = x[1] + x[2], value(n)
    # 2^E as the product of four powers of two near 2^(E/4), each normal:
    # E ≥ (8/3)·log₂(n_thr/n_max) − 8, above −1500 in Float64 and −260 in Float32. Each product is
    # exact where its result is normal.
    q = ldexp(one(R), E ÷ 4)
    q4 = ldexp(one(R), E - 3 * (E ÷ 4))
    vr = d[1] + ((d0[1] * q) * q) * q * q4
    v = ifelse(nc == nr, vr, nc * (vr / nr))
    cut = _cutoff(f, (x[1], x[2]), (x[3], x[4], x[5]))
    out = ntuple(i -> ifelse(cut, zero(R), i == 1 ? v : d[i] + ((d0[i] * q) * q) * q * q4), Val(length(d)))
    return _outputs(Val(K), Val(2), Val(3), out)
end

# Measured per entry by `test/scans/point_float32_order.jl` (`run`, and `failures lyp_c 2`), with
# each polarized point at the four σ_αβ of `sigma_ab_variants`: in pure Float32 every entry of
# orders 0 and 1 stays within its bound (at most 0.52 of it) up to n_max = 2^45 and each order's
# s²_max. At order 2 four entries exceed their bounds, each v2rho2_αβ at n_α = n_β = 0.03125 with
# σ_αβ = 0, a remainder of the mixed density derivatives of the σ_αα and σ_ββ terms:
#
#     σ_αα = σ_ββ     error (eps(Float32))   bound (eps(Float32))
#     24.116854       66.8                   38.7
#     2.5288354e7     55.0                   39.5
#     2.7153163e16    55.1                   39.5
#     2.985522e28     55.1                   39.5
#
# At order 3, at (n_α, n_β) = (1.22e-4, 2e-15), σ = (1.19e29, 0, 2.07), an entry of v3rho2sigma
# is −Inf where its exact value is −3.13e9. Orders 2 and above are evaluated in Float64.
_float32_max_order(::Type{<:LYPCorrelation}) = 1

"""
    _lyp_c_s2_max(R, Val(K))

s²_max(R, K), the largest reduced gradient s² = σ/(4(3π²)^(2/3)·n^(8/3)) that `lyp_c` accepts at
order `K` in the type `R`, a power of two: `2^_LYP_C_S2_EXPONENT_FLOAT32[K + 1]` in Float32,
`2^_LYP_C_S2_EXPONENT_FLOAT64[K + 1]` in Float64 and the other types. n is the total density
(polarized: of the channels raised to n_thr), and σ is the restricted σ or each of σ_αα and σ_ββ,
raised to the floor: e is affine in σ with the coefficient e^(−cm)·n^(−5/3) times a function of n
and ζ, so its σ terms are of size n·s² and every σ component is limited at the scale of the total
density. Each is measured by `test/scans/gga_domain.jl` (`lyp-run`, `lyp-summary`) as the largest
power of two at which every output at order `K` is within the bound of the tests against BigFloat
at every power of two up to it, restricted and at four polarized splits, at densities from n_thr to
n_max, and at every point of the tests' sweep at every fourth power of two within 160 of the top;
where the measured limit lies between two such powers, the lower one is taken. Above the limit, in
Float64 at orders 0 to 3 the σ terms dominate e at densities from 1e-10 to 1e-9, where e^(−cm)
(cm from 546 to 253) amplifies the rounding of cm by cm and the error exceeds the bound: first at
2^456 ((n_α, n_β) = (2.5e-10, 2.5e-10)), 2^448 (the same), 2^442 (n = 5e-10) and 2^760
((1e-10, 0)), the last without `_lyp_exponent_residual`. At orders 4 to 10 in Float64 the limit is the s² of the first scan point whose finite
series gives, in its conversion to derivatives (`derivatives`) at the seeds of `_seed_scales`, an
output that is not finite; inside the limit `_lyp_finite_derivatives` (`_LYP_FINITE_ORDER`) forms
an entry of first order in σ again where that conversion overflows. In Float32 the product of a σ component with the series W of `_lyp_exponential` overflows. Float32
above `_float32_max_order` is evaluated in Float64. Orders above 10 are not measured and take the
order-10 value.
"""
_lyp_c_s2_max(::Type{R}, ::Val{K}) where {R, K} = ldexp(one(R), _LYP_C_S2_EXPONENT_FLOAT64[min(K, 10) + 1])
_lyp_c_s2_max(::Type{Float32}, ::Val{K}) where {K} = ldexp(1.0f0, _LYP_C_S2_EXPONENT_FLOAT32[min(K, 10) + 1])

const _LYP_C_S2_EXPONENT_FLOAT32 = (123, 122, 121, 127, 127, 127, 127, 127, 127, 127, 127)
const _LYP_C_S2_EXPONENT_FLOAT64 = (452, 444, 440, 756, 1015, 996, 972, 952, 932, 908, 888)

# s² = σ/(c·n^(8/3)) of `_lyp_c_s2_max` as (√σ/(√c·n^(4/3)))², for a density of at least n_thr; with
# the square root of `abs` of σ, which equals σ for σ ≥ 0.
@inline function _lyp_c_s2(n::R, σ::R) where {R}
    r = fast_sqrt(abs(σ)) / (fast_sqrt(_pbe_x_c3(R)) * _pow43(n))
    return r * r
end

function _check_gga_domain(f::LYPCorrelation, ::Val{K}, ρ::Real, σ::Real) where {K}
    R = _domain_type(f, (ρ, σ))
    thr = _thresholds_in(R, f.thresholds)
    n = convert(R, ρ)
    _check_gga_density_max(f, Val(K), n)
    n < thr.density && return nothing
    _check_reduced_gradient(:s², _lyp_c_s2(n, max(convert(R, σ), thr.sigma_floor)), _lyp_c_s2_max(R, Val(K)), Val(K))
    return nothing
end

function _check_gga_domain(f::LYPCorrelation, ::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) where {K}
    R = _domain_type(f, (ρ..., σ...))
    thr = _thresholds_in(R, f.thresholds)
    a, b = convert(R, ρ[1]), convert(R, ρ[2])
    _check_gga_density_max(f, Val(K), a + b)
    _sum_below(a, b, thr.density) && return nothing
    n = max(a, thr.density) + max(b, thr.density)
    m = _lyp_c_s2_max(R, Val(K))
    _check_reduced_gradient(:s²_αα, _lyp_c_s2(n, max(convert(R, σ[1]), thr.sigma_floor)), m, Val(K))
    _check_reduced_gradient(:s²_ββ, _lyp_c_s2(n, max(convert(R, σ[3]), thr.sigma_floor)), m, Val(K))
    return nothing
end

@inline function _gga_domain_ok(f::LYPCorrelation, ::Val{K}, ρ::Real, σ::Real) where {K}
    R = _domain_type(f, (ρ, σ))
    thr = _thresholds_in(R, f.thresholds)
    n = convert(R, ρ)
    s2 = _lyp_c_s2(max(n, thr.density), max(convert(R, σ), thr.sigma_floor))
    return !(n > _gga_density_max(f, R, Val(K))) & ((n < thr.density) | (s2 <= _lyp_c_s2_max(R, Val(K))))
end

@inline function _gga_domain_ok(f::LYPCorrelation, ::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) where {K}
    R = _domain_type(f, (ρ..., σ...))
    thr = _thresholds_in(R, f.thresholds)
    a, b = convert(R, ρ[1]), convert(R, ρ[2])
    n = max(a, thr.density) + max(b, thr.density)
    m = _lyp_c_s2_max(R, Val(K))
    ok = (_lyp_c_s2(n, max(convert(R, σ[1]), thr.sigma_floor)) <= m) & (_lyp_c_s2(n, max(convert(R, σ[3]), thr.sigma_floor)) <= m)
    return !(a + b > _gga_density_max(f, R, Val(K))) & (_sum_below(a, b, thr.density) | ok)
end

# The reduced-gradient limits of `_gga_domain_ok` as an excess: each limit on s² = σ/(c·n^(8/3)),
# c = `_pbe_x_c3`, decided by `_ratio_excess`; polarized, one bound on the larger of the two σ
# components covers both. Where the limit decides (n at least n_thr), the raised density is at most
# n_max restricted and 2·n_max polarized.
@inline function _gga_domain_excess(f::LYPCorrelation, ::Val{K}, ρ::Real, σ::Real) where {K}
    R = _domain_type(f, (ρ, σ))
    thr = _thresholds_in(R, f.thresholds)
    n = convert(R, ρ)
    nmax = _gga_density_max(f, R, Val(K))
    s2 = _ratio_excess(convert(R, σ), n, Val(8), Val(4), _pbe_x_c3(R), exponent(_lyp_c_s2_max(R, Val(K))), nmax; σfloor = thr.sigma_floor, nfloor = thr.density)
    return ifelse(n < thr.density, oftype(s2, -1), s2)
end

@inline function _gga_domain_excess(f::LYPCorrelation, ::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) where {K}
    R = _domain_type(f, (ρ..., σ...))
    thr = _thresholds_in(R, f.thresholds)
    a, b = convert(R, ρ[1]), convert(R, ρ[2])
    n = max(a, thr.density) + max(b, thr.density)
    g = max(convert(R, σ[1]), convert(R, σ[3]), thr.sigma_floor)
    nmax = _gga_density_max(f, R, Val(K))
    s2 = _ratio_excess(g, n, Val(8), Val(4), _pbe_x_c3(R), exponent(_lyp_c_s2_max(R, Val(K))), 2 * nmax)
    return ifelse(_sum_below(a, b, thr.density), oftype(s2, -1), s2)
end
