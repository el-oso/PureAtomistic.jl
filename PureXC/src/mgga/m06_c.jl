# The M06 correlation of Zhao and Truhlar, from `docs/superpowers/specs/2026-12-05-purexc-m06.md`
# and the per-functional spec `mgga/mgga_c_m06_l.md`. Labels (C1)–(C9), (A1)–(A3) and the rules 1–8
# of the correlation rule are those of the M06 spec.

"""
    M06Correlation{T}(css, cab, dss, dab, γss, γab, αss, αab, cD, thresholds, tau_threshold)

M06-type correlation in the number type `T`: the coefficients `css` and `cab` (c₀…c₄) of the
same-spin and opposite-spin g of (C4), `dss` and `dab` (d₀…d₅) of their VS98 h of (C5), the
γ of each g, the α of each h, the constant `cD` of the small-τ factor `F_σ` of (C7), the thresholds
and the τ threshold. The uniform-gas energies are those of [`lda_c_pw_mod`](@ref). Throws an
`ArgumentError` for a `Taylor` number type and unless every parameter is finite with γ > 0, α ≥ 0
and `c_D > 0`. Built by [`m06l_c`](@ref).
"""
struct M06Correlation{T} <: AbstractMGGA{T}
    css::NTuple{5, T}
    cab::NTuple{5, T}
    dss::NTuple{6, T}
    dab::NTuple{6, T}
    γss::T
    γab::T
    αss::T
    αab::T
    cD::T
    thresholds::Thresholds{T}
    tau_threshold::T
    function M06Correlation{T}(css, cab, dss, dab, γss, γab, αss, αab, cD, thresholds, tau_threshold) where {T}
        T <: Taylor && _throw_input(lazy"xc: M06 correlation needs a number type that is not a Taylor, got $T")
        cv(x) = convert(T, x)
        c1 = map(cv, Tuple(css))::NTuple{5, T}
        c2 = map(cv, Tuple(cab))::NTuple{5, T}
        d1 = map(cv, Tuple(dss))::NTuple{6, T}
        d2 = map(cv, Tuple(dab))::NTuple{6, T}
        p = map(cv, (γss, γab, αss, αab, cD))
        _check_m06_c_parameters(c1, c2, d1, d2, p...)
        return new{T}(c1, c2, d1, d2, p..., thresholds, cv(tau_threshold))
    end
end

function _check_m06_c_parameters(css, cab, dss, dab, γss, γab, αss, αab, cD)
    all(isfinite, (css..., cab..., dss..., dab..., γss, γab, αss, αab, cD)) ||
        _throw_input(lazy"xc: M06 correlation parameters must be finite, got css = $css, cab = $cab, dss = $dss, dab = $dab, γss = $γss, γab = $γab, αss = $αss, αab = $αab, cD = $cD")
    γss > 0 || _throw_input(lazy"xc: M06 correlation needs γss > 0, got γss = $γss")
    γab > 0 || _throw_input(lazy"xc: M06 correlation needs γab > 0, got γab = $γab")
    αss >= 0 || _throw_input(lazy"xc: M06 correlation needs αss ≥ 0, got αss = $αss")
    αab >= 0 || _throw_input(lazy"xc: M06 correlation needs αab ≥ 0, got αab = $αab")
    cD > 0 || _throw_input(lazy"xc: M06 correlation needs cD > 0, got cD = $cD")
    return nothing
end

"""
    m06l_c(T = Float64)

M06-L correlation, Libxc's `mgga_c_m06_l`: c_σσ = (0.5349466, 0.5396620, −31.61217, 51.49592,
−29.19613), c_αβ = (0.6042374, 177.6783, −251.3252, 76.35173, −12.55699), d_σσ = (0.4650534,
0.1617589, 0.1833657, 0.0004692100, −0.004990573, 0), d_αβ = (0.3957626, −0.5614546, 0.01403963,
0.0009831442, −0.003577176, 0), γ_σσ = 0.06, γ_αβ = 0.0031, α_σσ = 0.00515088, α_αβ = 0.00304966
and c_D = 1e-10, with the thresholds n_thr = 1e-12, σ_thr = 1.0000000000000021e-16,
ε_ζ = 2.220446049250313e-16 and τ_thr = 1e-20, in the number type `T`. In BigFloat the parameters
are these decimals (to 256 bits), in other types their Float64 values converted.
"""
m06l_c(::Type{T} = Float64) where {T} = M06Correlation{T}(
    _m06l_c_params(T)...,
    default_thresholds(T, 1.0e-12, 1.0000000000000021e-16, 2.220446049250313e-16),
    convert(T, 1.0e-20),
)

# c_σσ, c_αβ, d_σσ, d_αβ, γ_σσ, γ_αβ, α_σσ, α_αβ and c_D of M06-L, spec section 6.
_m06l_c_params(::Type{T}) where {T} = (
    (0.5349466, 0.539662, -31.61217, 51.49592, -29.19613),
    (0.6042374, 177.6783, -251.3252, 76.35173, -12.55699),
    (0.4650534, 0.1617589, 0.1833657, 0.00046921, -0.004990573, 0.0),
    (0.3957626, -0.5614546, 0.01403963, 0.0009831442, -0.003577176, 0.0),
    0.06, 0.0031, 0.00515088, 0.00304966, 1.0e-10,
)
_m06l_c_params(::Type{BigFloat}) = (
    (big"0.5349466", big"0.539662", big"-31.61217", big"51.49592", big"-29.19613"),
    (big"0.6042374", big"177.6783", big"-251.3252", big"76.35173", big"-12.55699"),
    (big"0.4650534", big"0.1617589", big"0.1833657", big"0.00046921", big"-0.004990573", big"0.0"),
    (big"0.3957626", big"-0.5614546", big"0.01403963", big"0.0009831442", big"-0.003577176", big"0.0"),
    big"0.06", big"0.0031", big"0.00515088", big"0.00304966", big"1.0e-10",
)

"""
    m062x_c(T = Float64)

M06-2X correlation, Libxc's `mgga_c_m06_2x`: `c_σσ` = (0.3097855, −5.528642, 13.4742, −32.13623,
28.46742), `c_αβ` = (0.8833596, 33.57972, −70.43548, 49.78271, −18.52891), `d_σσ` = (0.6902145,
0.09847204, 0.2214797, −0.001968264, −0.006775479, 0), `d_αβ` = (0.1166404, −0.09120847,
−0.06726189, 6.72058e-5, 0.0008448011, 0), and the γ, α, `c_D` and thresholds of [`m06l_c`](@ref),
in the number type `T`. In BigFloat the parameters are these decimals (to 256 bits), in other types
their Float64 values converted.
"""
m062x_c(::Type{T} = Float64) where {T} = M06Correlation{T}(
    _m062x_c_params(T)...,
    default_thresholds(T, 1.0e-12, 1.0000000000000021e-16, 2.220446049250313e-16),
    convert(T, 1.0e-20),
)

# The parameters of M06-2X in the order of `_m06l_c_params`, spec section 5.
_m062x_c_params(::Type{T}) where {T} = (
    (0.3097855, -5.528642, 13.4742, -32.13623, 28.46742),
    (0.8833596, 33.57972, -70.43548, 49.78271, -18.52891),
    (0.6902145, 0.09847204, 0.2214797, -0.001968264, -0.006775479, 0.0),
    (0.1166404, -0.09120847, -0.06726189, 6.72058e-5, 0.0008448011, 0.0),
    0.06, 0.0031, 0.00515088, 0.00304966, 1.0e-10,
)
_m062x_c_params(::Type{BigFloat}) = (
    (big"0.3097855", big"-5.528642", big"13.4742", big"-32.13623", big"28.46742"),
    (big"0.8833596", big"33.57972", big"-70.43548", big"49.78271", big"-18.52891"),
    (big"0.6902145", big"0.09847204", big"0.2214797", big"-0.001968264", big"-0.006775479", big"0.0"),
    (big"0.1166404", big"-0.09120847", big"-0.06726189", big"6.72058e-5", big"0.0008448011", big"0.0"),
    big"0.06", big"0.0031", big"0.00515088", big"0.00304966", big"1.0e-10",
)

kind(::M06Correlation) = :correlation

_m06_c_parameters(f::M06Correlation) = (f.css, f.cab, f.dss, f.dab, f.γss, f.γab, f.αss, f.αab, f.cD)

_with_number_type(f::M06Correlation, ::Type{S}) where {S} = M06Correlation{S}(
    map(p -> p isa Tuple ? map(x -> convert(S, x), p) : convert(S, p), _m06_c_parameters(f))...,
    _thresholds_in(S, f.thresholds), convert(S, f.tau_threshold),
)

# `m06l_c` built in S where `f` holds its parameters (`_widened`); the thresholds of `f` are kept.
@inline function _widened(f::M06Correlation, ::Type{S}) where {S}
    _m06_c_parameters(f) === _m06_c_parameters(m06l_c(_number_type(f))) || return _with_number_type(f, S)
    return M06Correlation{S}(_m06l_c_params(S)..., _thresholds_in(S, f.thresholds), convert(S, f.tau_threshold))
end

# x² = σ·n^(−8/3) and t̃ = τ·n^(−5/3) of one channel at its density n, as compositions of n from one
# cube root (`_scan_power`). In Float32 σ is multiplied by n^(−4/3) twice: the coefficients of
# n^(−8/3) leave the Float32 range near n_thr.
@inline function _m06_c_xt(n, σ, τ)
    R = typeof(value(n))
    n0 = value(n)
    y = last(_scan_cbrt(n0, Val(_scan_order(n))))
    y2 = y * y
    ix = y2 * y
    y4 = y2 * y2
    x2 = if R === Float32
        m = _scan_power(n, convert(R, -4) / 3, y4, ix)
        (σ * m) * m
    else
        σ * _scan_power(n, convert(R, -8) / 3, y4 * y4, ix)
    end
    return x2, _m06_t(τ, _scan_power(n, convert(R, -5) / 3, y4 * y, ix))
end

# The same-spin term e_σσ^UEG·[g_σσ(x²)F_σ + h_σσ(x², z)]·D_σ of (C9) at one channel's density n, σ
# and τ after rules 2–4, with e_σσ^UEG, x² and z (A1). F_σ multiplies g_σσ alone (C7).
@inline function _m06_c_same(f::M06Correlation, n, σ, τ)
    R = typeof(value(n))
    x2, t = _m06_c_xt(n, σ, τ)
    z = _m06_z(t, _m06_constants(R).CF)
    cD, X = f.cD, _scan_cutoff(R)
    F = _scan_through(@inline(s -> _m06_F(s, cD, X)), t)
    ess = _ueg_same(_scan_c_pw(R), n)
    g, h, D = _b97_g(f.css, f.γss, x2), _vs98_h(f.αss, f.dss, x2, z), _m06_D(n, σ, τ)
    _scan_order(x2) < 3 && return ess * ((g * F + h) * D), ess, x2, z
    # From order 3, g_σσ·D_σ = g_σσ − x²g_σσ/(8t̃) (x²/t̃ = σ/(nτ)): where x² is large (g_σσ ≈ A + B/x²,
    # D_σ linear in σ) the product g_σσ·D_σ cancels in its σ²τ derivatives (`test/scans/mgga_domain.jl`:
    # v3sigma2tau off by 2.5e-6 at s² = 2^32, τ = 1e30·τ_unif), x²g_σσ formed by `_b97_yg` does not. Up
    # to order 2 no entry loses its bound to it, and the product costs 5–10% less per point (Apple M6).
    return ess * (F * (g - _b97_yg(f.css, f.γss, x2) / (8 * t)) + h * D), ess, x2, z
end

# The opposite-spin term E·[g_αβ(Y) + h_αβ(Y, Z)] of (C9), E = e_αβ^UEG, Y = x_α² + x_β²,
# Z = z_α + z_β (C2).
@inline _m06_c_opposite(f::M06Correlation, E, Y, Z) = E * (_b97_g(f.cab, f.γab, Y) + _vs98_h(f.αab, f.dab, Y, Z))

# (C9) restricted, after rules 1–5: n_σ = n/2, σ_σσ = σ/4, τ_σ = τ/2 after the floors and the cap on
# the totals, e_αβ^UEG = n·G₀(r_s(n)) − 2e_σσ^UEG(n/2), and both channels screened for n/2 ≤ n_thr
# (rule 5). The density is raised to n_thr only to keep the fast functions in their domains; every
# point that the raise moves is cut off (rule 1).
@inline function _energy_density(f::M06Correlation, ρ, σ, τ)
    thr = f.thresholds
    n = _raise(ρ, thr.density)
    g, t = _mgga_floors(f, n, σ, τ)
    same, ess, x2, z = _m06_c_same(f, n / 2, g / 4, t / 2)
    rs = _seitz_radius(n)
    pw = _scan_c_pw(typeof(value(n)))
    screened = value(ρ) / 2 <= thr.density
    E = n * _pw92_G(rs, fast_sqrt(rs), pw.params[1]) - ifelse(screened, zero(ess), 2 * ess)
    return _m06_c_opposite(f, E, 2 * x2, 2 * z) + ifelse(screened, zero(same), 2 * same)
end

@inline _cutoff(f::M06Correlation, ρ::Real, σ::Real, τ::Real) = ρ < f.thresholds.density
@inline _cutoff(f::M06Correlation, ρ::Tuple, σ::Tuple, τ::Tuple) = _mgga_total_cut(f, ρ)

# The seeds of a density n (restricted, the total; polarized, one channel with k = 2), its σ and its
# τ: the density at max(n, n_thr, m); σ at max(g, σ_unif, m) with g the σ after the floor and the cap
# and σ_unif = 4(3π²)^(2/3)(kn)^(8/3)/k² the σ at which s = 1; τ at max(τ_r, τ_unif, m) with τ_r the τ
# after the floor and τ_unif = (3/10)(3π²)^(2/3)(kn)^(5/3)/k. The seeds of a capped point are those
# of the point (8nτ_r, τ), so its outputs are those at the capped σ bit for bit.
@inline function _m06_c_seeds(f::M06Correlation, n::R, σ::R, τ::R, k::Int) where {R}
    m = _seed_minimum(R)
    nr = max(n, convert(R, f.thresholds.density))
    t = max(τ, convert(R, f.tau_threshold))
    g = min(max(abs(σ), convert(R, f.thresholds.sigma_floor)), (8 * nr) * t)
    return (max(nr, m), max(g, _sigma_size(k * nr) / (k * k), m), max(t, _tau_size(k * nr) / k, m))
end

@inline _seed_scales(f::M06Correlation, ::Val{K}, ρ::R, σ::R, τ::R) where {K, R} = _m06_c_seeds(f, ρ, σ, τ, 1)

@inline function _seed_scales(f::M06Correlation, ::Val{K}, ρ::NTuple{2, R}, σ::NTuple{3, R}, τ::NTuple{2, R}) where {K, R}
    a = _m06_c_seeds(f, ρ[1], σ[1], τ[1], 2)
    b = _m06_c_seeds(f, ρ[2], σ[3], τ[2], 2)
    return (a[1], b[1], a[2], max(abs(σ[2]), _seed_minimum(R)), b[2], a[3], b[3])
end

# The derivatives of one channel's same-spin term over its (n_σ, σ_σσ, τ_σ) at the values x after
# rules 2–4 and the seeds s; zero for a screened channel (rule 5).
@inline function _m06_c_same_channel(f::M06Correlation, ::Val{K}, x::NTuple{3, R}, s::NTuple{3, R}, screened::Bool) where {K, R}
    v = _seed(Val(K), x, s)
    d = derivatives(first(_m06_c_same(f, v...)), map(inv, s))
    # ntuple with a Val length: `map` over a tuple longer than 32 is not inferred.
    return ntuple(@inline(i -> ifelse(screened, zero(d[i]), d[i])), Val(length(d)))
end

# e_αβ^UEG of (C8) at the raised channels a and b, with n_σ'·G₁(r_s(n_σ')) added back for each
# screened channel (rule 5). With Val(false) the plain difference n·ε_c(r_s(n), ζ) − Σ_σ e_σσ^UEG over
# the unscreened channels, which loses about eps·n_max/n_min relative to e_αβ^UEG; with Val(true) by
# (A3) (`_ueg_opposite`, rule 6 inside) where `a3` (`_m06_c_a3`) holds and the plain difference
# elsewhere, so that a point has the same outputs on either path of the array layer.
@inline function _m06_c_ueg(::Val{true}, pw, a, b, ea, eb, εζ, scra::Bool, scrb::Bool, a3::Bool)
    p = _m06_c_ueg(Val(false), pw, a, b, ea, eb, εζ, scra, scrb, a3)
    za = zero(_tpss_c_like(ea, eb))
    e = _ueg_opposite(pw, a, b, εζ) + ifelse(scra, _tpss_c_like(ea, eb), za) + ifelse(scrb, _tpss_c_like(eb, ea), za)
    return ifelse(a3, e, p)
end

@inline function _m06_c_ueg(::Val{false}, pw, a, b, ea, eb, εζ, scra::Bool, scrb::Bool, a3::Bool)
    n = a + b
    ζ, up, um = _zeta_parts(a, b)
    e = n * _pw92_eps(pw, _seitz_radius(n), ζ, value(up), value(um), εζ)
    za = zero(_tpss_c_like(ea, eb))
    return e - (ifelse(scra, za, _tpss_c_like(ea, eb)) + ifelse(scrb, za, _tpss_c_like(eb, ea)))
end

# The share u = 2n_min/n of the smaller channel below which e_αβ^UEG is formed by (A3): above it the
# plain difference loses at most about 128 eps relative to e_αβ^UEG.
const _M06_C_A3_SHARE = 0.015625

# `_tpss_c_combine` with each derivative scaled as `derivatives` scales it: the coefficient times the
# inverse seed scales one at a time, never their product, which overflows in Float32 at a channel of
# density n_thr with σ at its floor (1e12 · 1.6e30) where the derivative itself is finite. No piece
# of the opposite-spin term depends on σ_αβ (variable 4), so every derivative in it is zero; it is
# not scaled, as the inverse seed scale of σ_αβ = 0 is infinite in BigFloat.
@inline _m06_c_combine(k::Val{K}, G, u, is::Tuple{R, Vararg{R, N}}) where {K, N, R} =
    K <= 2 ? _m06_c_scaled(k, _tpss_c_chain(k, G, u, ntuple(_ -> one(R), Val(N + 1))), is, Val(4)) : derivatives(substitute(G, u), is)

# The entries d of `multi_indices(Val(N), Val(K))` (K ≤ 2) times their inverse seed scales, left to
# right: d·is_i at order 1, (d·is_i)·is_j at order 2; zero where the order includes variable z.
@generated function _m06_c_scaled(::Val{K}, d::Tuple, is::NTuple{N}, ::Val{z}) where {K, N, z}
    return CodeGen._m06_c_scaled(K, N, z)
end

# Whether (A3) applies at the caller's channel densities a and b (`_M06_C_A3_SHARE`). The test reads
# no field of the functional, so that it stays a pure function of the inputs in the point loop.
@inline _m06_c_a3(a::Real, b::Real) = 2 * min(a, b) < _M06_C_A3_SHARE * (a + b)

# (C9) polarized after rules 1–8 at the inputs x = (ρα, ρβ, σαα, σαβ, σββ, τα, τβ) and the seeds s.
# Each same-spin term is a series in its channel's three variables (A1), merged into the seven inputs
# (`_tpss_x_merge`). The opposite-spin term is G(E, Y, Z) = E·[g_αβ(Y) + h_αβ(Y, Z)], a series in its
# own three variables, combined at the output (`_tpss_c_combine`) with the pieces E = e_αβ^UEG (over
# n_α, n_β), Y and Z (over n_α, n_β and the channels' σ or τ), so that no series over seven variables
# is formed below order 3. zk = e/n is e_r/n_r at the raised channels (rule 8).
@inline function _m06_c_polarized(f::M06Correlation, ::Val{K}, x::NTuple{7, R}, s::NTuple{7, R}, a3::Val) where {K, R}
    thr = f.thresholds
    nthr = convert(R, thr.density)
    a0, b0 = max(x[1], nthr), max(x[2], nthr)
    ga, ta = _mgga_floors(f, a0, x[3], x[6])
    gb, tb = _mgga_floors(f, b0, x[5], x[7])
    scra, scrb = x[1] <= nthr, x[2] <= nthr
    same = _tpss_x_merge(
        Val(K),
        _m06_c_same_channel(f, Val(K), (a0, ga, ta), (s[1], s[3], s[6]), scra),
        _m06_c_same_channel(f, Val(K), (b0, gb, tb), (s[2], s[5], s[7]), scrb),
    )
    v = _seed(Val(K), (a0, b0, ga, x[4], gb, ta, tb), s)
    a, b = v[1], v[2]
    xa, tta = _m06_c_xt(a, v[3], v[6])
    xb, ttb = _m06_c_xt(b, v[5], v[7])
    pw = _scan_c_pw(R)
    E = _m06_c_ueg(a3, pw, a, b, _ueg_same(pw, a), _ueg_same(pw, b), convert(R, thr.zeta), scra, scrb, _m06_c_a3(x[1], x[2]))
    CF = _m06_constants(R).CF
    u = (E, xa + xb, _m06_z(tta, CF) + _m06_z(ttb, CF))
    # G's seed scales: the magnitude of E, and at least 1 for Y and Z.
    m, o = _seed_minimum(R), one(R)
    c = (max(abs(value(u[1])), m), max(abs(value(u[2])), o), max(abs(value(u[3])), o))
    w = _seed(Val(K), map(value, u), c)
    G = _m06_c_opposite(f, w...)
    opp = _m06_c_combine(Val(K), G, map(@inline((ui, ci) -> ui * inv(ci)), u, c), map(inv, s))
    # ntuple with a Val length: `map` over two tuples longer than 32 is not inferred.
    d = ntuple(@inline(i -> opp[i] + same[i]), Val(length(same)))
    cut = _mgga_total_cut(f, (x[1], x[2]))
    e = d[1] * ((x[1] + x[2]) / (a0 + b0))
    return _outputs(Val(K), Val(2), Val(3), Val(2), ntuple(i -> ifelse(cut, zero(d[i]), i == 1 ? e : d[i]), Val(length(d))))
end

@inline function _derivatives_at(f::M06Correlation, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, τ::NTuple{2, Real})
    r, g, t = _mgga_point(_result_type(f, ρ, σ, τ), ρ, σ, τ)
    return _m06_c_polarized(f, k, (r..., g..., t...), _seed_scales(f, k, r, g, t), Val(true))
end

# The array layer's point loop evaluates every polarized point with the plain difference, so that the
# cost of (A3) falls only on the points near full polarization: those where (A3) applies
# (`_seeds_raised`, the same test on the inputs in the number type of `f`) are evaluated again by
# `_derivatives_at` in the raised pass.
@inline function _derivatives_default(f::M06Correlation, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, τ::NTuple{2, Real})
    r, g, t = _mgga_point(_result_type(f, ρ, σ, τ), ρ, σ, τ)
    return _m06_c_polarized(f, k, (r..., g..., t...), _seed_scales(f, k, r, g, t), Val(false)), false
end

@inline _may_raise(::M06Correlation, ::Type{S}, ::Val) where {S} = S <: Union{Float32, Float64}
@inline _seeds_raised(f::M06Correlation, ::Val, ρ::Real, σ::Real, τ::Real) = false
@inline function _seeds_raised(f::M06Correlation, ::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, τ::NTuple{2, Real})
    R = _number_type(f)
    return _m06_c_a3(convert(R, ρ[1]), convert(R, ρ[2]))
end

# Restricted inputs never take (A3) (`_seeds_raised`), so the array layer tests no point of them.
@inline _tested_functionals(::M06Correlation, ::Val, ::AbstractVector, ::AbstractVector, ::AbstractVector) = ()

# The polarized outputs hold runs of exact zeros, every derivative in σ_αβ (`_store_all_dense!`):
# stored field by field into Float64 outputs, LLVM merges them into a memset and the point loop at
# order 2 does not vectorize; round robin makes it 1.6x faster (Apple M6). Into Float32 outputs the
# loop vectorizes field by field, and round robin makes order 2 6% slower there.
@inline _store_all_dense!(::M06Correlation, p::Tuple{Vararg{Ptr{Float64}}}, r::NamedTuple, j) = _store_round_robin_dense!(p, r, j)

# Pure Float32 exceeds the per-entry bound at every order (test/scans/point_float32_order.jl, mode
# m06l_c, 3000 grid points): order 0 at 117 points, up to 4.72 times (g_αβ + h_αβ is a difference:
# 0.94 from 31.9 and −31.0 at one of them); order 1 at 251 points; order 2 at 426, with entries
# non-finite below floatmax(Float32).
# Every order is evaluated in Float64.
_float32_max_order(::Type{<:M06Correlation}) = -1

# s²_max of p = s² at orders 0 to 4, measured by `test/scans/mgga_domain.jl` (`K [polarized] m06l_c`),
# the smaller of the restricted and polarized values. Float64: at orders 0 and 1 the outputs are not
# finite above 2^1012, where x_σ² comes within a factor 5 of floatmax; from order 2 entries near
# floatmin lose their bound first (v2sigma2 ≈ 6e-281 above 2^344, v3rhosigma2 ≈ 6e-192 above
# 2^256, v4rho2sigma2 ≈ 2e-135 above 2^204). Float32 is evaluated in Float64 and rounded once
# (`_float32_max_order`): no failure up to the largest s² of the scan, 2^124. Tests prove orders 0
# to 4 only; an order above 4 takes the limit of order 4.
const _M06_C_S2_EXPONENT_FLOAT64 = (1012, 1012, 344, 256, 204)
const _M06_C_S2_EXPONENT_FLOAT32 = (124, 124, 124, 124, 124)
_m06_c_s2_max(::Type{R}, ::Val{K}) where {R, K} = ldexp(one(R), _M06_C_S2_EXPONENT_FLOAT64[min(K, 4) + 1])
_m06_c_s2_max(::Type{Float32}, ::Val{K}) where {K} = ldexp(1.0f0, _M06_C_S2_EXPONENT_FLOAT32[min(K, 4) + 1])

# p = s² of a density n (restricted, or one channel) at σ after rules 2–4, with the p constant c of
# `_pbe_x_c3` or `_pbe_x_c6`, from square roots of `abs` so that it throws for no input.
@inline function _m06_c_s2(f::M06Correlation, n::R, σ::R, τ::R, c::R) where {R}
    nr = max(n, convert(R, f.thresholds.density))
    g = min(max(abs(σ), convert(R, f.thresholds.sigma_floor)), (8 * nr) * max(abs(τ), convert(R, f.tau_threshold)))
    return _pbe_x_s2_unchecked(nr, g, c)
end

# The domain with the measured limits: n_max of the family and s²_max for each channel above n_thr
# (restricted: n/2 > n_thr).
function _check_mgga_domain(f::M06Correlation, ::Val{K}, ρ::Real, σ::Real, τ::Real) where {K}
    R = _domain_type(f, (ρ, σ, τ))
    n = convert(R, ρ)
    m = _mgga_density_max(f, R, Val(K))
    n > m && _throw_input(lazy"xc: M06 correlation: total density n = $n exceeds $m, the largest a meta-GGA accepts at order $K in $R")
    n / 2 > f.thresholds.density || return nothing
    _check_m06_c_s2(:s², _m06_c_s2(f, n, convert(R, σ), convert(R, τ), _pbe_x_c3(R)), _m06_c_s2_max(R, Val(K)), Val(K))
    return nothing
end

function _check_mgga_domain(f::M06Correlation, ::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, τ::NTuple{2, Real}) where {K}
    R = _domain_type(f, (ρ..., σ..., τ...))
    a, b = convert(R, ρ[1]), convert(R, ρ[2])
    m = _mgga_density_max(f, R, Val(K))
    a + b > m && _throw_input(lazy"xc: M06 correlation: total density n = $(a + b) exceeds $m, the largest a meta-GGA accepts at order $K in $R")
    c, s, t = _pbe_x_c6(R), _m06_c_s2_max(R, Val(K)), f.thresholds.density
    a > t && _check_m06_c_s2(:s²_α, _m06_c_s2(f, a, convert(R, σ[1]), convert(R, τ[1]), c), s, Val(K))
    b > t && _check_m06_c_s2(:s²_β, _m06_c_s2(f, b, convert(R, σ[3]), convert(R, τ[2]), c), s, Val(K))
    return nothing
end

@inline function _mgga_domain_ok(f::M06Correlation, ::Val{K}, ρ::Real, σ::Real, τ::Real) where {K}
    R = _domain_type(f, (ρ, σ, τ))
    n = convert(R, ρ)
    s2 = _m06_c_s2(f, n, convert(R, σ), convert(R, τ), _pbe_x_c3(R))
    return !(n > _mgga_density_max(f, R, Val(K))) & (!(n / 2 > f.thresholds.density) | (s2 <= _m06_c_s2_max(R, Val(K))))
end

@inline function _mgga_domain_ok(f::M06Correlation, ::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, τ::NTuple{2, Real}) where {K}
    R = _domain_type(f, (ρ..., σ..., τ...))
    a, b = convert(R, ρ[1]), convert(R, ρ[2])
    c, s, t = _pbe_x_c6(R), _m06_c_s2_max(R, Val(K)), f.thresholds.density
    oka = !(a > t) | (_m06_c_s2(f, a, convert(R, σ[1]), convert(R, τ[1]), c) <= s)
    okb = !(b > t) | (_m06_c_s2(f, b, convert(R, σ[3]), convert(R, τ[2]), c) <= s)
    return !(a + b > _mgga_density_max(f, R, Val(K))) & oka & okb
end

@inline _mgga_domain_excess(ok::Bool, f::M06Correlation, k::Val, ρ, σ, τ) =
    max(_excess(ok), _mgga_s2_excess(f, k, _m06_c_s2_max(_domain_type(f, (ρ..., σ..., τ...)), k), ρ, σ))

function _check_m06_c_s2(name::Symbol, x::R, m::R, ::Val{K}) where {R, K}
    x <= m || _throw_input(lazy"xc: M06 correlation: reduced gradient $name = $x exceeds $m, the largest accepted at order $K in $R")
    return nothing
end

# The instantiations the StrictMode policy checks of the generic kernels above, in Float64 and
# Float32: plain values, and series of orders 0 to 4 over the variables each takes, the three of
# the restricted point or of one channel (`V1`–`V3`; Y and Z of the restricted opposite-spin term
# over (n, σ) and (n, τ)) and the seven of the polarized point (channel α: 1, 3, 6; channel β: 2, 5,
# 7). Built by a top-level loop, which defines no method of the package.
const _M06_C_SIGNATURES = let s = (xt = [], same = [], opposite = [], ueg = [], a3 = [])
    for T in (Float64, Float32)
        F = M06Correlation{T}
        push!(s.xt, (T, T, T))
        push!(s.same, (F, T, T, T))
        push!(s.opposite, (F, T, T, T))
        push!(s.a3, (T, T))
        for K in 0:4
            V1, V2, V3 = variable(Val(3), Val(K), Val(1), one(T)), variable(Val(3), Val(K), Val(2), one(T)), variable(Val(3), Val(K), Val(3), one(T))
            P = (
                variable(Val(7), Val(K), Val(1), one(T)), variable(Val(7), Val(K), Val(2), one(T)), variable(Val(7), Val(K), Val(3), one(T)),
                variable(Val(7), Val(K), Val(4), one(T)), variable(Val(7), Val(K), Val(5), one(T)), variable(Val(7), Val(K), Val(6), one(T)),
                variable(Val(7), Val(K), Val(7), one(T)),
            )
            push!(s.xt, (typeof(V1), typeof(V2), typeof(V3)))
            push!(s.xt, (typeof(P[1]), typeof(P[3]), typeof(P[6])))
            push!(s.xt, (typeof(P[2]), typeof(P[5]), typeof(P[7])))
            push!(s.same, (F, typeof(V1), typeof(V2), typeof(V3)))
            push!(s.opposite, (F, typeof(V1), typeof(V1 + V2), typeof(V1 + V3)))
            push!(s.opposite, (F, typeof(V1), typeof(V2), typeof(V3)))
            A, B = typeof(P[1]), typeof(P[2])
            for a3 in (Val{true}, Val{false})
                push!(s.ueg, (a3, PW92Correlation{T}, A, B, A, B, T, Bool, Bool, Bool))
            end
        end
    end
    s
end
@strict_function signatures = _M06_C_SIGNATURES.xt _m06_c_xt
@strict_function signatures = _M06_C_SIGNATURES.same _m06_c_same
@strict_function signatures = _M06_C_SIGNATURES.opposite _m06_c_opposite
@strict_function signatures = _M06_C_SIGNATURES.ueg _m06_c_ueg
@strict_function signatures = _M06_C_SIGNATURES.a3 _m06_c_a3
