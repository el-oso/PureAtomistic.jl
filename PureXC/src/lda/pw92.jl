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
