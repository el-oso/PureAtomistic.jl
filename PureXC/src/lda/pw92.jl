# Perdew–Wang 1992 correlation of the uniform electron gas, from the specs `lda/lda_c_pw.md` and
# `lda/lda_c_pw_mod.md`. Equation labels (E1)–(E5) are those of `lda/lda_c_pw.md`.

"""
    PW92Correlation{T}(params, fz20, thresholds)

Perdew–Wang 1992 correlation in the number type `T`. `params` holds the three parameter sets of
the fit G, for ε_c(r_s, 0), ε_c(r_s, 1) and −α_c(r_s) in that order, each as
`(A, α₁, β₁, β₂, β₃, β₄)` with the exponent p = 1. `fz20` is f''(0) and `thresholds` gives the
density threshold and the spin-polarization threshold. Built by [`lda_c_pw`](@ref) and
[`lda_c_pw_mod`](@ref).
"""
struct PW92Correlation{T} <: AbstractLDA{T}
    params::NTuple{3, NTuple{6, T}}
    fz20::T
    thresholds::Thresholds{T}
end

# A named constant, as `_FLOAT32_MAX_ORDER` (driver.jl).
kind(::PW92Correlation) = _PW92_KIND
const _PW92_KIND = :correlation

_with_number_type(pw::PW92Correlation, ::Type{S}) where {S} = PW92Correlation{S}(
    map(p -> map(x -> convert(S, x), p), pw.params), convert(S, pw.fz20), _thresholds_in(S, pw.thresholds)
)
# `lda_c_pw` or `lda_c_pw_mod` built in S where `pw` holds that variant's parameters (`_widened`).
@inline function _widened(pw::PW92Correlation, ::Type{S}) where {S}
    T = _number_type(pw)
    _same_pw92(pw, lda_c_pw(T)) && return _pw92_in(pw, lda_c_pw(S))
    _same_pw92(pw, lda_c_pw_mod(T)) && return _pw92_in(pw, lda_c_pw_mod(S))
    return _with_number_type(pw, S)
end
@inline _same_pw92(a::PW92Correlation, b::PW92Correlation) = (a.params, a.fz20) === (b.params, b.fz20)
# The parameters of `w` with the thresholds of `pw`, in the number type of `w`.
@inline _pw92_in(pw::PW92Correlation, w::PW92Correlation{S}) where {S} =
    PW92Correlation{S}(w.params, w.fz20, _thresholds_in(S, pw.thresholds))

# Measured per entry with `test/scans/point_float32_order.jl`: in pure Float32 every entry of orders
# 0 and 1 stays within its bound over the splits of `_lda_density_max` (at most 0.37 of it). At
# order 2 every error is within its bound (at most 0.55), but for lda_c_pw an entry near its own
# zero has a bound above 1/eps(Float32), so no correct bit: v2rho2_αα at (0.03125f0, 0.003125f0),
# with κ_in 2.6e4 and κ_nζ 1.5e5, has the bound 1.2e7 eps(Float32) (measured error 1.3e5, 1.5%).
# lda_c_pw_mod shares the method; there the same entry has the bound 7.6e6, below 1/eps(Float32)
# (measured error 5.0e4). Orders from 2 are evaluated in Float64.
# A named constant, as `_FLOAT32_MAX_ORDER` (driver.jl).
_float32_max_order(::Type{<:PW92Correlation}) = _PW92_FLOAT32_MAX_ORDER
const _PW92_FLOAT32_MAX_ORDER = 1

# α₁, β₁, β₂, β₃, β₄ of the sets ε_c(r_s, 0), ε_c(r_s, 1), −α_c(r_s): [PW92] Table I, the same for
# both variants.
const _PW92_ALPHA_BETA = (
    (0.2137, 7.5957, 3.5876, 1.6382, 0.49294),
    (0.20548, 14.1189, 6.1977, 3.3662, 0.62517),
    (0.11125, 10.357, 3.6231, 0.88026, 0.49671),
)

_pw92_params(::Type{T}, A) where {T} =
    ntuple(i -> convert.(T, (A[i], _PW92_ALPHA_BETA[i]...)), Val(3))

# In BigFloat the decimals of the specs themselves, to 256 bits.
const _PW92_ALPHA_BETA_DECIMAL = (
    (big"0.2137", big"7.5957", big"3.5876", big"1.6382", big"0.49294"),
    (big"0.20548", big"14.1189", big"6.1977", big"3.3662", big"0.62517"),
    (big"0.11125", big"10.357", big"3.6231", big"0.88026", big"0.49671"),
)
_pw92_params(::Type{BigFloat}, A) = ntuple(i -> (A[i], _PW92_ALPHA_BETA_DECIMAL[i]...), Val(3))

# A of the three sets and f''(0) of `lda_c_pw`, and A of `lda_c_pw_mod` (spec section 5 of each).
_pw92_a(::Type{T}) where {T} = (0.031091, 0.015545, 0.016887)
_pw92_a(::Type{BigFloat}) = (big"0.031091", big"0.015545", big"0.016887")
_pw92_fz20(::Type{T}) where {T} = convert(T, 1.709921)
_pw92_fz20(::Type{BigFloat}) = big"1.709921"
_pw92_mod_a(::Type{T}) where {T} = (0.0310907, 0.01554535, 0.0168869)
_pw92_mod_a(::Type{BigFloat}) = (big"0.0310907", big"0.01554535", big"0.0168869")

# An LDA has no σ threshold.
_pw92_thresholds(::Type{T}) where {T} = default_thresholds(T, 1.0e-15, 0.0, 2.220446049250313e-16)

# f''(0) = 4/(9(2^(1/3) − 1)) of `lda/lda_c_pw_mod.md`, in 256-bit BigFloat, and rounded to Float64
# (1.7099209341613657) and Float32 once at load, so that building the functional in these types
# converts no BigFloat.
const _FZ20_EXACT = 4 / (9 * (cbrt(big(2)) - 1))
const _FZ20_EXACT_FLOAT64 = Float64(_FZ20_EXACT)
const _FZ20_EXACT_FLOAT32 = Float32(_FZ20_EXACT)
@inline _fz20_exact(::Type{T}) where {T} = convert(T, _FZ20_EXACT)
@inline _fz20_exact(::Type{Float64}) = _FZ20_EXACT_FLOAT64
@inline _fz20_exact(::Type{Float32}) = _FZ20_EXACT_FLOAT32

"""
    lda_c_pw(T = Float64)

Perdew–Wang 1992 correlation, Libxc's `lda_c_pw`: the constants as printed in [PW92] Table I and
f''(0) = 1.709921, with the default thresholds, in the number type `T`. In BigFloat the constants
are these decimals (to 256 bits), in other types their Float64 values converted.
"""
lda_c_pw(::Type{T} = Float64) where {T} = PW92Correlation{T}(_pw92_params(T, _pw92_a(T)), _pw92_fz20(T), _pw92_thresholds(T))

"""
    lda_c_pw_mod(T = Float64)

Perdew–Wang 1992 correlation with the constants used by PBE, Libxc's `lda_c_pw_mod`: the A values
0.0310907, 0.01554535, 0.0168869 and the exact f''(0) = 4/(9(2^(1/3) − 1)) rounded to `T`, with the
default thresholds. In BigFloat the decimal constants are the decimals themselves (to 256 bits),
in other types their Float64 values converted.
"""
lda_c_pw_mod(::Type{T} = Float64) where {T} = PW92Correlation{T}(_pw92_params(T, _pw92_mod_a(T)), _fz20_exact(T), _pw92_thresholds(T))

# (E1) with p = 1: G = −2A(1 + α₁ r_s) ln[1 + 1/(2A(β₁ r_s^(1/2) + β₂ r_s + β₃ r_s^(3/2) + β₄ r_s²))],
# with `r` = r_s^(1/2).
@inline function _pw92_G(rs, r, (A, α₁, β₁, β₂, β₃, β₄))
    q = r * (β₁ + r * (β₂ + r * (β₃ + r * β₄)))
    return -2A * (1 + α₁ * rs) * fast_log1p(inv(2A * q))
end

"""
    _pw92_eps(pw, rs, ζ, up, um[, εζ])
    _pw92_eps(pw, rs)

ε_c(r_s, ζ) of (E4), the correlation energy per electron of `pw` at the Seitz radius `rs` and the
spin polarization `ζ` ∈ [−1, 1], with the ζ-factor rule 3 applied in f(ζ) at the threshold `εζ`
(by default that of `pw`; a functional built on PW92 passes its own). `up` and `um` are the values
of 1 + ζ and 1 − ζ formed from the channels (`_zeta_parts`), which 1 ± ζ take in f(ζ) and in
1 − ζ⁴. Without `ζ`, the unpolarized ε_c(r_s, 0) = G(r_s; set 0) of (E2). `rs` and `ζ` are numbers
or `Taylor` numbers over the same variables; `R` is the promotion of their value types, and a
plain `ζ`, `up`, `um` and ε_ζ are converted to `R`.
"""
@inline function _pw92_eps(pw::PW92Correlation, rs, ζ, up, um, εζ = pw.thresholds.zeta)
    R = promote_type(typeof(value(rs)), typeof(value(ζ)))
    ζ = _in_value_type(R, ζ)
    up, um = convert(R, up), convert(R, um)
    r = fast_sqrt(rs)
    # (E2): the three instances of G; set 2 fits −α_c.
    ε0 = _pw92_G(rs, r, pw.params[1])
    ε1 = _pw92_G(rs, r, pw.params[2])
    αc = -_pw92_G(rs, r, pw.params[3])
    # (E3)
    f = _zeta_f(ζ, up, um, convert(R, εζ))
    # (E4)
    ζ2 = ζ * ζ
    return ε0 + αc * f / pw.fz20 * _one_minus_zeta4(ζ, ζ2, up, um) + (ε1 - ε0) * f * (ζ2 * ζ2)
end

@inline _pw92_eps(pw::PW92Correlation, rs) = _pw92_G(rs, fast_sqrt(rs), pw.params[1])

@inline _eps_c(pw::PW92Correlation, rs) = _pw92_eps(pw, rs)
@inline _eps_c(pw::PW92Correlation, rs, ζ, up, um, εζ) = _pw92_eps(pw, rs, ζ, up, um, εζ)

# 2^(4/3) of f(ζ) (E3), in 256-bit BigFloat and rounded once to Float64 and Float32 at load.
const _PW92_C43_EXACT = cbrt(BigFloat(16; precision = 256))
const _PW92_C43_FLOAT64 = Float64(_PW92_C43_EXACT)
const _PW92_C43_FLOAT32 = Float32(_PW92_C43_EXACT)
@inline _pw92_c43(::Type{R}) where {R} = convert(R, _PW92_C43_EXACT)
@inline _pw92_c43(::Type{Float64}) = _PW92_C43_FLOAT64
@inline _pw92_c43(::Type{Float32}) = _PW92_C43_FLOAT32

# D_PW = ε_c(r_s, ζ) − G₁(r_s,m) of (E4) at the larger channel `nm` and the smaller `no` (n = nm + no),
# formed from the smaller channel's share u = 2n_o/n without the cancellation of the plain
# difference, which subtracts two numbers of the size of ε_c that agree to a factor u^(2/3): with
# l = log(n_m/n) = log1p(−u/2),
#     D_PW = [G₁(r_s) − G₁(r_s,m)] + (G₀ − G₁)(r_s)·(1 − f ζ⁴) + α_c(r_s)·f·(1 − ζ⁴)/f″(0),
#     1 − f = [−2^(4/3)·expm1(4l/3) − u^(4/3)]/(2^(4/3) − 2),   1 − ζ⁴ = u·(2 − u)·(1 + ζ²),
# with u^(4/3) replaced by ε_ζ^(4/3) for u < ε_ζ (rule 3). Returns (D_PW, G₁(r_s,m), l, u).
@inline function _pw92_major_difference(pw::PW92Correlation, nm, no, n, εζ)
    R = typeof(value(n))
    u = 2 * no / n
    half, third = inv(convert(R, 2)), inv(convert(R, 3))
    l = fast_log1p(u * -half)
    rsm = _seitz_radius(nm)
    rs = _seitz_radius(n)
    dx = rsm * fast_expm1(l * third)
    r, rm = fast_sqrt(rs), fast_sqrt(rsm)
    ε0 = _pw92_G(rs, r, pw.params[1])
    ε1 = _pw92_G(rs, r, pw.params[2])
    αc = -_pw92_G(rs, r, pw.params[3])
    εm = _pw92_G(rsm, rm, pw.params[2])
    dε1 = _pw92_G_difference(rs, r, rsm, rm, dx, pw.params[2])
    c43 = _pw92_c43(R)
    omf = (-c43 * fast_expm1(l * (4 * third)) - _zeta_pow43(u, εζ)) * inv(c43 - 2)
    f = 1 - omf
    ζ = 1 - u
    omz4 = (u * (2 - u)) * (1 + ζ * ζ)
    return dε1 + (ε0 - ε1) * (omf + f * omz4) + (αc * f) * omz4 * inv(pw.fz20), εm, l, u
end

# The same with G₁(r_s,m) given as `εm`.
@inline function _pw92_major_difference_given(pw::PW92Correlation, nm, no, n, εζ, εm)
    R = typeof(value(n))
    u = 2 * no / n
    half, third = inv(convert(R, 2)), inv(convert(R, 3))
    l = fast_log1p(u * -half)
    rsm = _seitz_radius(nm)
    rs = _seitz_radius(n)
    dx = rsm * fast_expm1(l * third)
    r, rm = fast_sqrt(rs), fast_sqrt(rsm)
    ε0 = _pw92_G(rs, r, pw.params[1])
    ε1 = _pw92_G(rs, r, pw.params[2])
    αc = -_pw92_G(rs, r, pw.params[3])
    dε1 = _pw92_G_difference(rs, r, rsm, rm, dx, pw.params[2])
    c43 = _pw92_c43(R)
    omf = (-c43 * fast_expm1(l * (4 * third)) - _zeta_pow43(u, εζ)) * inv(c43 - 2)
    f = 1 - omf
    ζ = 1 - u
    omz4 = (u * (2 - u)) * (1 + ζ * ζ)
    return dε1 + (ε0 - ε1) * (omf + f * omz4) + (αc * f) * omz4 * inv(pw.fz20), εm, l, u
end

# G(x) − G(y) of (E1) at r_s = x and y (`rx`, `ry` their square roots, `dxy` = x − y), as
# −2A[α₁(x − y)L(x) + (1 + α₁y)(L(x) − L(y))], L = log1p(1/(2AQ)), with L(x) − L(y) a log1p of the
# difference 1/(2AQ(x)) − 1/(2AQ(y)) and Q(x) − Q(y) = (r_x − r_y)·[β₁ + β₂(r_x + r_y) + …].
@inline function _pw92_G_difference(x, rx, y, ry, dxy, (A, α₁, β₁, β₂, β₃, β₄))
    Qx = rx * (β₁ + rx * (β₂ + rx * (β₃ + rx * β₄)))
    Qy = ry * (β₁ + ry * (β₂ + ry * (β₃ + ry * β₄)))
    s = rx + ry
    dQ = (dxy / s) * (β₁ + β₂ * s + β₃ * (rx * rx + rx * ry + ry * ry) + β₄ * (s * (rx * rx + ry * ry)))
    dL = fast_log1p((-dQ / ((2A * Qx) * Qy)) / (1 + inv(2A * Qy)))
    return -2A * ((α₁ * dxy) * fast_log1p(inv(2A * Qx)) + (1 + α₁ * y) * dL)
end

# The same-spin uniform-gas energy per volume of one channel n_σ, the fully polarized gas
# e_σσ = n_σ G(r_s(n_σ); set 1).
@inline function _ueg_same(pw::PW92Correlation, n)
    rs = _seitz_radius(n)
    return n * _pw92_G(rs, fast_sqrt(rs), pw.params[2])
end

# The opposite-spin uniform-gas energy per volume e_αβ = n ε_c(r_s(n), ζ) − e_αα − e_ββ of the
# channels `na` and `nb`, without the cancellation of that difference: with m the larger channel
# by value and o the smaller,
#     e_αβ = n·D_PW + n_o·[G₁(r_s(n_m)) − G₁(r_s(n_o))]
# (D_PW of `_pw92_major_difference`), the same function for either order of the channels, and
# zero, with every derivative, where the smaller channel is zero (a functional raises an empty
# channel to its density threshold before it gets here).
@inline function _ueg_opposite(pw::PW92Correlation, na, nb, εζ)
    # Each channel plus the zero series of the sum, so that `ifelse` sees one type; exact.
    z = zero(na + nb)
    a, b = na + z, nb + z
    R = typeof(value(z))
    alarger = value(a) >= value(b)
    nm, no = ifelse(alarger, a, b), ifelse(alarger, b, a)
    n = nm + no
    dpw, εm = _pw92_major_difference(pw, nm, no, n, convert(R, εζ))
    # The smaller channel raised to a positive density where it is zero, where the result is zero.
    empty = iszero(value(no))
    rso = _seitz_radius(ifelse(empty, nm, no))
    e = n * dpw + no * (εm - _pw92_G(rso, fast_sqrt(rso), pw.params[2]))
    return ifelse(empty, zero(e), e)
end

# G₁(r_s(n)), the fully polarized gas energy per electron at the density n.
@inline function _ueg_g1(pw::PW92Correlation, n)
    rs = _seitz_radius(n)
    return _pw92_G(rs, fast_sqrt(rs), pw.params[2])
end

# `_ueg_opposite` for channels whose G₁(r_s(n_σ)) the caller has already formed (`ga`, `gb`, as in
# `_ueg_same`), both channels positive.
@inline function _ueg_opposite(pw::PW92Correlation, na, nb, εζ, ga, gb)
    z = zero(na + nb)
    a, b = na + z, nb + z
    R = typeof(value(z))
    alarger = value(a) >= value(b)
    nm, no = ifelse(alarger, a, b), ifelse(alarger, b, a)
    gm, go = ifelse(alarger, ga + z, gb + z), ifelse(alarger, gb + z, ga + z)
    n = nm + no
    dpw, εm = _pw92_major_difference_given(pw, nm, no, n, convert(R, εζ), gm)
    return n * dpw + no * (εm - go)
end

# The uniform-gas energies of a restricted density n = 2n_σ, per volume: the same-spin energy
# e_σσ = n_σ G₁(r_s(n_σ)) of each channel and the opposite-spin energy
# e_αβ = n [G₀(r_s(n)) − G₁(r_s(n_σ))], which equals `_ueg_opposite` at n_α = n_β: G₀ and G₁ differ at
# every density, so the difference does not cancel.
@inline function _ueg_restricted(pw::PW92Correlation, n)
    h = n / 2
    rsh = _seitz_radius(h)
    g1 = _pw92_G(rsh, fast_sqrt(rsh), pw.params[2])
    rs = _seitz_radius(n)
    g0 = _pw92_G(rs, fast_sqrt(rs), pw.params[1])
    return h * g1, n * (g0 - g1)
end
