# Sums of weighted functionals, such as PBE exchange plus PBE correlation.

"""
    XC(terms; exx = 0, pt2 = (0, 0), nlc = nothing)

The functional Σ wᵢ·fᵢ over `terms = ((w₁, f₁), (w₂, f₂), …)`, with real weights wᵢ, the fraction
`exx` of exact (Hartree–Fock) exchange that a caller adds to it (see [`exx_fraction`](@ref)), and
the fractions `pt2 = (c_os, c_ss)` of opposite-spin and same-spin second-order perturbative (PT2)
correlation that a caller adds to it (see [`pt2_fractions`](@ref)); no output includes exact
exchange or PT2 correlation.

The optional `nlc` is a [`NonlocalCorrelation`](@ref) term that a caller evaluates with
[`nlc_evaluate!`](@ref); [`nonlocal_term`](@ref) returns it, or else the term of a member functional.
It is kept as given and takes no part in the number type; no output of `xc_evaluate!` includes it.

The terms may belong to different families. The XC is a GGA (`family`) when any term is one, and
takes (ρ, σ); an LDA term in it, an XC of LDA terms included, is checked and evaluated at ρ alone,
fills the output fields without a σ derivative and contributes an exact zero to every field with
one. An XC of LDA terms alone is an LDA and takes ρ alone. An XC of meta-GGA terms is a meta-GGA
and takes (ρ, σ, τ); a meta-GGA term cannot be summed with an LDA or GGA term (an `ArgumentError`).

The number type of the XC is the promotion of the number types of its terms and of every weight,
`exx` or `pt2` fraction that is a `Taylor`, where a `Taylor` type wins over a plain one, so that a
`Taylor` term, weight, `exx` or `pt2` fraction makes an `XC{<:Taylor}`; all `Taylor` numbers among
them must share one type. Each other weight, `exx` and `pt2` fraction is converted to the number
type (a constant series where it is a `Taylor`), and `exx` and the two `pt2` fractions are stored in
one type, so that `XC(((0.5, lda_x(Float32)), (0.5, pbe_c(Float32))))` is an `XC{Float32}` with
Float32 weights.

`energy_density`, `xc_derivatives` and `xc_evaluate!` sum the weighted terms. Each term is evaluated
by its own driver in its own evaluation type (`_evaluation_type`), or in Float64 when the XC is
Float32 above its `_float32_max_order`; the weighted terms are summed in the widest of those types,
and each output is rounded once to the result type. A term may itself be an XC: it is evaluated as
its weighted sum, in the evaluation type of the outer XC, and rounded with the outer sum.
"""
struct XC{T, TS <: Tuple, E, N} <: AbstractFunctional{T}
    terms::TS
    exx::E
    pt2::NTuple{2, E}
    nlc::N
    function XC{T, TS, E, N}(terms, exx, pt2, nlc) where {T, TS <: Tuple, E, N}
        isempty(terms) && _throw_empty_xc()
        _any_mgga(terms) & !_all_mgga(terms) && _throw_mixed_mgga()
        return new{T, TS, E, N}(terms, exx, pt2, nlc)
    end
end
XC{T, TS, E}(terms, exx, pt2 = (zero(E), zero(E)), nlc = nothing) where {T, TS <: Tuple, E} = XC{T, TS, E, typeof(nlc)}(terms, exx, pt2, nlc)
@noinline _throw_empty_xc() = throw(ArgumentError("xc: an XC needs at least one term"))
@noinline _throw_mixed_mgga() = throw(ArgumentError("xc: an XC of meta-GGA terms cannot hold an LDA or GGA term"))
@noinline _throw_abstract_xc(T) = throw(ArgumentError("xc: the number type of an XC must be concrete, got $T"))
@noinline _throw_nlc_type(x) = throw(ArgumentError(lazy"xc: nlc must be a NonlocalCorrelation or nothing, got $(typeof(x))"))
@noinline _throw_mixed_taylor(A, B) = throw(ArgumentError(lazy"xc: the Taylor numbers of an XC must share one type, got $A and $B"))
function XC(terms::Tuple{Vararg{Tuple{Real, AbstractFunctional}}}; exx::Real = 0, pt2::NTuple{2, Real} = (0, 0), nlc = nothing)
    isnothing(nlc) || nlc isa NonlocalCorrelation || _throw_nlc_type(nlc)
    isempty(terms) && _throw_empty_xc()
    T = _join_weight(_join_weight(_join_weight(_terms_type(terms), exx), pt2[1]), pt2[2])
    isconcretetype(T) || _throw_abstract_xc(T)
    ws = map(t -> (_xc_number(T, t[1]), t[2]), terms)
    e, p1, p2 = _xc_number(T, exx), _xc_number(T, pt2[1]), _xc_number(T, pt2[2])
    E = _xc_join(_xc_join(typeof(e), typeof(p1)), typeof(p2))
    return XC{T, typeof(ws), E}(ws, convert(E, e), (convert(E, p1), convert(E, p2)), nlc)
end

# The number type of an XC: the join of the number types of its terms and of each `Taylor` weight,
# `exx` or `pt2` fraction. A `Taylor` type wins the join with a plain type, keeping its coefficient
# type; two plain types join by `promote_type`. Two `Taylor` types join by `promote_type` when they have the same
# number of variables and order. Of any other pair PureTaylor's promotion throws its own error, so
# the join refuses the pair with the XC's message before promoting.
_xc_join(::Type{A}, ::Type{B}) where {A, B} = promote_type(A, B)
_xc_join(::Type{A}, ::Type{B}) where {A <: Taylor, B} = A
_xc_join(::Type{A}, ::Type{B}) where {A, B <: Taylor} = B
_xc_join(::Type{A}, ::Type{B}) where {A <: Taylor, B <: Taylor} = _throw_mixed_taylor(A, B)
_xc_join(::Type{A}, ::Type{B}) where {N, K, A <: Taylor{N, K}, B <: Taylor{N, K}} = promote_type(A, B)
_join_weight(::Type{T}, ::Real) where {T} = T
_join_weight(::Type{T}, w::Taylor) where {T} = _xc_join(T, typeof(w))
_terms_type(terms::Tuple{Any}) = _join_weight(_number_type(terms[1][2]), terms[1][1])
_terms_type(terms::Tuple) = _xc_join(_terms_type((terms[1],)), _terms_type(Base.tail(terms)))

# A weight, `exx` or `pt2` fraction in the number type T of the XC: a `Taylor` unchanged, any other
# converted (`_to_number_type`: a constant series where T is a `Taylor`).
_xc_number(::Type{T}, x::Real) where {T} = _to_number_type(T, x)
_xc_number(::Type{T}, x::Taylor) where {T} = x

"""
    pbe(T = Float64)

PBE exchange plus PBE correlation, Libxc's `gga_x_pbe` + `gga_c_pbe`, in the number type `T`.
"""
pbe(::Type{T} = Float64) where {T} = XC(((1, pbe_x(T)), (1, pbe_c(T))))

"""
    b3lyp(T = Float64; a0 = 0.2, ax = 0.72, ac = 0.81)

The semilocal part of B3LYP, Libxc's `hyb_gga_xc_b3lyp`, in the number type `T`: the XC of
`lda_x`, `b88_x`, `lda_c_vwn_rpa` and `lyp_c` with the weights 1 − a0 − ax, ax, 1 − ac and ac, and
the exact-exchange fraction a0 (`exx_fraction`), which no output includes. The weights and the
fraction are formed in the promotion of `T` and the types of a0, ax and ac, and then converted to
the number type of the XC where they are not `Taylor` numbers; in Float64 the first and third
weights are 0.08000000000000007 and 0.18999999999999995.
"""
function b3lyp(::Type{T} = Float64; a0::Real = 0.2, ax::Real = 0.72, ac::Real = 0.81) where {T}
    S = promote_type(T, typeof(a0), typeof(ax), typeof(ac))
    a0s, axs, acs = convert(S, a0), convert(S, ax), convert(S, ac)
    terms = ((1 - a0s - axs, lda_x(T)), (axs, b88_x(T)), (1 - acs, lda_c_vwn_rpa(T)), (acs, lyp_c(T)))
    return XC(terms; exx = a0s)
end

"""
    b2plyp(T = Float64; ax = 0.53, c = 0.27)

The semilocal part of the double hybrid B2PLYP in the number type `T`: the XC of `b88_x` and
`lyp_c` with the weights 1 − ax and 1 − c, the exact-exchange fraction ax (`exx_fraction`) and the
PT2 fractions (c, c) (`pt2_fractions`); no output includes exact exchange or PT2 correlation. Libxc
has no B2PLYP. The weights and fractions are formed in the promotion of `T` and the types of ax and
c, and then converted to the number type of the XC where they are not `Taylor` numbers; in Float64
the weights are 0.47 and 0.73.
"""
function b2plyp(::Type{T} = Float64; ax::Real = 0.53, c::Real = 0.27) where {T}
    S = promote_type(T, typeof(ax), typeof(c))
    axs, cs = convert(S, ax), convert(S, c)
    return XC(((1 - axs, b88_x(T)), (1 - cs, lyp_c(T))); exx = axs, pt2 = (cs, cs))
end

"""
    dsd_pbep86(T = Float64; ax = 0.70, cc = 0.43, co = 0.53, cs = 0.25)

The semilocal part of the spin-component-scaled double hybrid DSD-PBEP86 in the number type `T`:
the XC of `pbe_x` and `p86_c` with the weights 1 − ax and cc, the exact-exchange fraction ax
(`exx_fraction`) and the PT2 fractions (co, cs), opposite-spin and same-spin (`pt2_fractions`); no
output includes exact exchange, PT2 correlation or a dispersion correction. The defaults are the
parameter set B of Kozuch and Martin (2011), the set recommended with D3BJ dispersion;
[`DSD_PBEP86_SET_A`](@ref) is their set A. The correlation weight cc is its own parameter, not tied
to co or cs. Libxc has no DSD-PBEP86. The weights and fractions are formed in the promotion of `T`
and the types of the fractions, and then converted to the number type of the XC where they are not
`Taylor` numbers; in Float64 the set-B weights are 0.30000000000000004 and 0.43.
"""
function dsd_pbep86(::Type{T} = Float64; ax::Real = 0.7, cc::Real = 0.43, co::Real = 0.53, cs::Real = 0.25) where {T}
    S = promote_type(T, typeof(ax), typeof(cc), typeof(co), typeof(cs))
    axs, ccs, cos, css = convert(S, ax), convert(S, cc), convert(S, co), convert(S, cs)
    return XC(((1 - axs, pbe_x(T)), (ccs, p86_c(T))); exx = axs, pt2 = (cos, css))
end

"""
    DSD_PBEP86_SET_A

The parameter set A of DSD-PBEP86 (Kozuch and Martin 2011, Table 1, fitted with D2 dispersion),
`(ax = 0.68, cc = 0.45, co = 0.51, cs = 0.23)`, for `dsd_pbep86(; DSD_PBEP86_SET_A...)`: the
exact-exchange fraction ax, the correlation weight cc and the PT2 fractions co and cs. In Float64
the weights are 0.31999999999999995 and 0.45.
"""
const DSD_PBEP86_SET_A = (ax = 0.68, cc = 0.45, co = 0.51, cs = 0.23)

"""
    mpw2plyp(T = Float64; ax = 0.55, c = 0.25)

The semilocal part of the double hybrid mPW2PLYP in the number type `T`: the XC of `mpw91_x` and
`lyp_c` with the weights 1 − ax and 1 − c, the exact-exchange fraction ax (`exx_fraction`) and the
PT2 fractions (c, c) (`pt2_fractions`); no output includes exact exchange or PT2 correlation. Libxc
has no mPW2PLYP. The weights and fractions are formed in the promotion of `T` and the types of ax
and c, and then converted to the number type of the XC where they are not `Taylor` numbers; in
Float64 the weights are 0.44999999999999996 and 0.75.
"""
function mpw2plyp(::Type{T} = Float64; ax::Real = 0.55, c::Real = 0.25) where {T}
    S = promote_type(T, typeof(ax), typeof(c))
    axs, cs = convert(S, ax), convert(S, c)
    return XC(((1 - axs, mpw91_x(T)), (1 - cs, lyp_c(T))); exx = axs, pt2 = (cs, cs))
end

"""
    tpss(T = Float64)

TPSS exchange plus TPSS correlation, Libxc's `mgga_x_tpss` + `mgga_c_tpss`, in the number type `T`:
a meta-GGA, evaluated at (ρ, σ, τ).
"""
tpss(::Type{T} = Float64) where {T} = XC(((1, tpss_x(T)), (1, tpss_c(T))))

"""
    scan(T = Float64)

SCAN exchange plus SCAN correlation, Libxc's `mgga_x_scan` + `mgga_c_scan`, in the number type `T`:
a meta-GGA, evaluated at (ρ, σ, τ).
"""
scan(::Type{T} = Float64) where {T} = XC(((1, scan_x(T)), (1, scan_c(T))))

"""
    m06l(T = Float64)

M06-L exchange plus M06-L correlation, Libxc's `mgga_x_m06_l` + `mgga_c_m06_l`, in the number type
`T`: a meta-GGA, evaluated at (ρ, σ, τ).
"""
m06l(::Type{T} = Float64) where {T} = XC(((1, m06l_x(T)), (1, m06l_c(T))))

"""
    m062x(T = Float64)

M06-2X exchange plus M06-2X correlation, Libxc's `hyb_mgga_x_m06_2x` + `mgga_c_m06_2x`, in the number
type `T`: a meta-GGA, evaluated at (ρ, σ, τ). The exact-exchange fraction 0.54 that a caller adds is
reported by [`exx_fraction`](@ref) from the exchange term; no output includes it.
"""
m062x(::Type{T} = Float64) where {T} = XC(((1, m062x_x(T)), (1, m062x_c(T))))

"""
    pbe_vdw(T = Float64)

The local part of PBE-vdW (Klimeš, Bowler, Michaelides, J. Phys.: Condens. Matter 22, 022201 (2010),
Eq. (1)), in the number type `T`: PBE exchange plus the PW92 LDA correlation, Libxc's `gga_x_pbe` +
`lda_c_pw`. It carries the vdW-DF1 nonlocal correlation of Dion et al. 2004 as its [`nonlocal_term`](@ref)
([`vdw_df1`](@ref)); `xc_evaluate!` does not include it, [`nlc_evaluate!`](@ref) does.
"""
pbe_vdw(::Type{T} = Float64) where {T} = XC(((1, pbe_x(T)), (1, lda_c_pw(T))); nlc = vdw_df1(T))

"""
    b88_vdw(T = Float64)

The local part of B88-vdW (same source as [`pbe_vdw`](@ref)), in the number type `T`: B88 exchange plus
the PW92 LDA correlation, Libxc's `gga_x_b88` + `lda_c_pw`. Its [`nonlocal_term`](@ref) is the vdW-DF1
nonlocal correlation ([`vdw_df1`](@ref)), evaluated by [`nlc_evaluate!`](@ref) only.
"""
b88_vdw(::Type{T} = Float64) where {T} = XC(((1, b88_x(T)), (1, lda_c_pw(T))); nlc = vdw_df1(T))

family(xc::XC) = _any_mgga(xc.terms) ? :mgga : _any_gga(xc.terms) ? :gga : :lda
@inline _any_gga(::Tuple{}) = false
@inline _any_gga(terms::Tuple) = (family(terms[1][2]) === :gga) | _any_gga(Base.tail(terms))
@inline _any_mgga(::Tuple{}) = false
@inline _any_mgga(terms::Tuple) = (family(terms[1][2]) === :mgga) | _any_mgga(Base.tail(terms))
@inline _all_mgga(::Tuple{}) = true
@inline _all_mgga(terms::Tuple) = (family(terms[1][2]) === :mgga) & _all_mgga(Base.tail(terms))

# Whether an XC with the terms `terms` takes N inputs: ρ alone, or (ρ, σ) when a term is a GGA, or
# (ρ, σ, τ) when its terms are meta-GGAs.
@inline _arity_ok(terms::Tuple, ::Val{N}) where {N} = _any_mgga(terms) ? N == 3 : (N == 1) | ((N == 2) & _any_gga(terms))
kind(::XC) = :exchange_correlation
_with_number_type(xc::XC, ::Type{S}) where {S} = XC(map(t -> (t[1], _with_number_type(t[2], S)), xc.terms); exx = xc.exx, pt2 = xc.pt2, nlc = _nlc_in_number_type(xc.nlc, S))
@inline _widened(xc::XC, ::Type{S}) where {S} = XC(map(t -> (t[1], _widened(t[2], S)), xc.terms); exx = xc.exx, pt2 = xc.pt2, nlc = xc.nlc)
# The local evaluation never reads `nlc`; the Float32 evaluation functional leaves it out, which keeps its
# size, and so its code, what it is without a nonlocal term.
@inline _functional_in(xc::XC, ::Type{Float32}, ::Type{Float64}) = XC(map(t -> (t[1], _widened(t[2], Float64)), xc.terms); exx = xc.exx, pt2 = xc.pt2)

"""
    exx_fraction(f)

The fraction of exact (Hartree–Fock) exchange that a caller adds, with the exact exchange energy of
the occupied orbitals, to the semilocal energy of the functional `f`: for an `XC`, its own `exx`
plus Σ wᵢ·exx_fraction(fᵢ) over its terms; zero for every other functional.
"""
exx_fraction(::AbstractFunctional{T}) where {T} = zero(T)
exx_fraction(xc::XC) = xc.exx + _exx_terms(xc.terms)
_exx_terms(terms::Tuple{Any}) = terms[1][1] * exx_fraction(terms[1][2])
_exx_terms(terms::Tuple) = _exx_terms((terms[1],)) + _exx_terms(Base.tail(terms))

"""
    pt2_fractions(f)

The fractions `(c_os, c_ss)` of opposite-spin and same-spin second-order perturbative (PT2)
correlation that a caller adds, with the PT2 correlation energy of the Kohn–Sham orbitals and
eigenvalues, to the semilocal energy of the functional `f`: for an `XC`, its own `pt2` plus
Σ wᵢ·pt2_fractions(fᵢ) over its terms, added in that order; `(0, 0)` in the number type of every
other functional. No output of a functional includes PT2 correlation.
"""
pt2_fractions(::AbstractFunctional{T}) where {T} = (zero(T), zero(T))
function pt2_fractions(xc::XC)
    s = _pt2_terms(xc.terms)
    return (xc.pt2[1] + s[1], xc.pt2[2] + s[2])
end
function _pt2_terms(terms::Tuple{Any})
    p = pt2_fractions(terms[1][2])
    return (terms[1][1] * p[1], terms[1][1] * p[2])
end
function _pt2_terms(terms::Tuple)
    a, b = _pt2_terms((terms[1],)), _pt2_terms(Base.tail(terms))
    return (a[1] + b[1], a[2] + b[2])
end
# An XC is evaluated in Float32 at order 0, and every term in Float64 above it. The orders of its
# terms do not bound it: their outputs can cancel or overflow together. Measured for pbe(Float32)
# over the accepted domain by `test/scans/xc_float32_order.jl` with the per-entry bounds (an order
# passes when every entry is within its bound and every bound is below 1 relative). At order 1,
# vsigma of pbe_x and of pbe_c cancel at small reduced gradient (μ = βπ²/3): 7550 restricted
# entries have bounds of at least 1/eps(Float32) through the cancellation of the sum alone,
# κ_sum = Σ|wᵢ·eᵢ|/|Σ wᵢ·eᵢ|; polarized, 1490 entries reach such bounds the same way. Orders 2 and 3 have entries beyond their bounds as well (v2sigma2 at
# (1.0f-12, 1.5777218f-30)). At order 0 every entry is within its bound (at most 0.18 of it) and
# every bound is below 1 relative, over polarized points with σαβ = +c, 0, −c and −prevfloat(c)
# (c = √σαα·√σββ), where pbe_c's input condition is taken in (n_α, n_β, σ_tot) wherever its
# Float32 σ_tot = σαα + 2σαβ + σββ is exact; at 2010 polarized entries the condition in σαα, σαβ
# and σββ as given is at least 1/eps(Float32), where σ_tot nearly cancels.
_float32_max_order(::Type{<:XC}) = 0

# An XC stores its outputs round robin (`_store_all_dense!`) when a term needs it there
# (`_round_robin_in_xc`): TPSS exchange, whose polarized zeros keep an XC's Float64 point loop at
# orders 1 and 2 scalar when stored field by field. A GGA exchange does not: pbe, b3lyp, b2plyp,
# dsd_pbep86 and mpw2plyp vectorize field by field, and round robin doubles the fdiv and sqrt of
# their polarized order-2 loops (`test/codeshape_tests.jl`).
_round_robin_stores(xc::XC) = any(t -> _round_robin_in_xc(t[2]), xc.terms)
_round_robin_in_xc(f) = false
_round_robin_in_xc(::TPSSExchange) = true
_round_robin_in_xc(xc::XC) = _round_robin_stores(xc)

# An XC of scan_x and scan_c (`scan`) is evaluated in Float64 at every order of a Float32 call.
# Measured for scan(Float32) by `test/scans/xc_float32_order.jl` (`run scan`) with the per-entry
# bounds: already at order 0 entries are out of their bound over the accepted domain (the worst at
# σ = 1.5e24, τ = 1.9e38, where the bounds reach 1e75 eps), and the measured limit is -1.
_float32_max_order(::Type{<:XC{<:Any, <:Tuple{Tuple{Real, SCANExchange}, Tuple{Real, SCANCorrelation}}}}) = -1

# An XC of m06l_x and m06l_c (`m06l`) is evaluated in Float64 at every order of a Float32 call:
# its pure Float32 form evaluates m06l_c in pure Float32, which exceeds the per-entry bound already
# at order 0 (`_float32_max_order(::Type{<:M06Correlation})`).
_float32_max_order(::Type{<:XC{<:Any, <:Tuple{Tuple{Real, M06Exchange}, Tuple{Real, M06Correlation}}}}) = -1

# An XC of lda_x, b88_x, lda_c_vwn_rpa and lyp_c, in this order (`b3lyp`), is evaluated in Float32
# to order 1. Measured for b3lyp(Float32) at its default fractions by `test/scans/xc_float32_order.jl`
# (`run b3lyp`) with the per-entry bounds: at orders 0 and 1 every entry is within its bound (at most
# 0.37 of it) and every bound is below 1 relative (at most 5.9e5 eps(Float32)), over 14179 and 12899
# restricted and 475976 and 426060 polarized points. At order 2 the entry v2sigma2 at
# (1e-14, 4.038968e-28) is Inf in pure Float32: b88_x's term is 4.10e38, beyond floatmax(Float32),
# while the weighted sum is 2.95e38; polarized, v2sigma2[6] at ((1e-14, 2e-15), (2.5849394e-26,
# −3.0233635e-27, 3.5361475e-28)) likewise (exact 3.14e38).
_float32_max_order(::Type{<:XC{<:Any, <:Tuple{Tuple{Real, LDAExchange}, Tuple{Real, B88Exchange}, Tuple{Real, VWNRPACorrelation}, Tuple{Real, LYPCorrelation}}}}) = 1
# An XC of b88_x and lyp_c, in this order (`b2plyp`), is evaluated in Float32 to order 1. Measured
# for b2plyp(Float32) at its default fractions by `test/scans/xc_float32_order.jl` (`run b2plyp`)
# with the per-entry bounds: at orders 0 and 1 every entry is within its bound (at most 0.40 of it)
# and every bound is below 1 relative (at most 1.1e6 eps(Float32)), over 14179 and 12899 restricted
# and 477006 and 427010 polarized points. At order 2 the entry v2sigma2 at (2.910383e-11, 1e-38) is
# Inf in pure Float32: b88_x's term is 5.90e38, beyond floatmax(Float32), while the weighted sum is
# 2.77e38; polarized, v2sigma2[6] at ((1e-14, 2e-15), (2.5849394e-26, −3.0233635e-27,
# 3.5361475e-28)) likewise (exact 2.05e38).
_float32_max_order(::Type{<:XC{<:Any, <:Tuple{Tuple{Real, B88Exchange}, Tuple{Real, LYPCorrelation}}}}) = 1
# An XC of mpw91_x and lyp_c, in this order (`mpw2plyp`), is evaluated in Float32 to order 1, the
# largest order either term evaluates in Float32. Measured for mpw2plyp(Float32) at its default
# fractions by `test/scans/xc_float32_order.jl` (`run mpw2plyp`) with the per-entry bounds: at orders
# 0 and 1 every entry is within its bound (at most 0.71 of it) and every bound is below 1 relative
# (at most 5.3e5 eps(Float32)), over 14203 and 14179 restricted and 477522 and 477106 polarized
# points.
_float32_max_order(::Type{<:XC{<:Any, <:Tuple{Tuple{Real, MPW91Exchange}, Tuple{Real, LYPCorrelation}}}}) = 1
# An XC of pbe_x and p86_c, in this order (`dsd_pbep86`), is evaluated in Float32 to order 1, the
# largest order p86_c evaluates in Float32. Measured for dsd_pbep86(Float32) at its default
# fractions by `test/scans/xc_float32_order.jl` (`run dsd_pbep86`) with the per-entry bounds: at
# orders 0 and 1 every entry is within its bound (at most 0.49 of it) and every bound is below 1
# relative (at most 6.2e5 eps(Float32)), over 14384 restricted and 482324 polarized points. At order
# 2 the entry v2sigma2 at (1e-12, 0) is Inf in pure Float32, where pbe_x's term is Inf32; polarized,
# v2sigma2[6] at ((1e-15, 2e-15), (1e-36, 2.5198423e-36, 6.3496045e-36)) is Inf as well.
_float32_max_order(::Type{<:XC{<:Any, <:Tuple{Tuple{Real, PBEExchange}, Tuple{Real, P86Correlation}}}}) = 1

# The inputs of an XC are checked term by term, after the number of inputs (`_arity_ok`); an XC term
# is checked through its terms, at the inputs of the outer XC.
function _check_inputs(xc::XC, k::Val, x::Vararg{Any, N}) where {N}
    _check_arity(xc, x...)
    _check_terms(xc.terms, k, x...)
    return nothing
end
function _check_arity(xc::XC, x::Vararg{Any, N}) where {N}
    _arity_ok(xc.terms, Val(N)) && return nothing
    _any_mgga(xc.terms) && _throw_input("xc: an XC of meta-GGA terms takes (ρ, σ, τ)")
    _any_gga(xc.terms) && _throw_input("xc: an XC with a GGA term takes ρ or (ρ, σ), not τ")
    return _throw_input("xc: an XC of LDA terms takes ρ alone")
end
function _check_terms(terms::Tuple, k::Val, x::Vararg{Any, N}) where {N}
    foreach(t -> _check_term(t[2], k, x...), terms)
    return nothing
end
_check_term(f, k::Val, x::Vararg{Any, N}) where {N} = _check_inputs(f, k, x...)
_check_term(xc::XC, k::Val, x::Vararg{Any, N}) where {N} = _check_terms(xc.terms, k, x...)
@inline _inputs_ok(xc::XC, k::Val, x::Vararg{Any, N}) where {N} = _arity_ok(xc.terms, Val(N)) & _terms_ok(xc.terms, k, x...)
@inline _terms_ok(::Tuple{}, k, x::Vararg{Any, N}) where {N} = true
@inline _terms_ok(terms::Tuple, k, x::Vararg{Any, N}) where {N} = _term_ok(terms[1][2], k, x...) & _terms_ok(Base.tail(terms), k, x...)
@inline _term_ok(f, k::Val, x::Vararg{Any, N}) where {N} = _inputs_ok(f, k, x...)
@inline _term_ok(xc::XC, k::Val, x::Vararg{Any, N}) where {N} = _terms_ok(xc.terms, k, x...)
@inline _inputs_excess(xc::XC, k::Val, x::Vararg{Any, N}) where {N} = max(_excess(_arity_ok(xc.terms, Val(N))), _terms_excess(xc.terms, k, x...))
@inline _terms_excess(::Tuple{}, k, x::Vararg{Any, N}) where {N} = Int32(-1)
@inline _terms_excess(terms::Tuple, k, x::Vararg{Any, N}) where {N} = max(_term_excess(terms[1][2], k, x...), _terms_excess(Base.tail(terms), k, x...))
@inline _term_excess(f, k::Val, x::Vararg{Any, N}) where {N} = _inputs_excess(f, k, x...)
@inline _term_excess(xc::XC, k::Val, x::Vararg{Any, N}) where {N} = _terms_excess(xc.terms, k, x...)
# The keys of an XC are the largest of its terms' keys and its limits the smallest of their limits.
@inline _inputs_key(xc::XC, k::Val, x::Vararg{Any, N}) where {N} = _terms_key(xc.terms, k, x...)
@inline _terms_key(::Tuple{}, k, x::Vararg{Any, N}) where {N} = (UInt32(0), UInt32(0))
@inline _terms_key(terms::Tuple, k, x::Vararg{Any, N}) where {N} = map(max, _term_key(terms[1][2], k, x...), _terms_key(Base.tail(terms), k, x...))
@inline _term_key(f, k::Val, x::Vararg{Any, N}) where {N} = _inputs_key(f, k, x...)
@inline _term_key(xc::XC, k::Val, x::Vararg{Any, N}) where {N} = _terms_key(xc.terms, k, x...)
@inline _inputs_key_limit(xc::XC, k::Val, x::Vararg{Any, N}) where {N} = _terms_key_limit(xc.terms, k, x...)
@inline _terms_key_limit(::Tuple{}, k, x::Vararg{Any, N}) where {N} = (typemax(UInt64), typemax(UInt64))
@inline _terms_key_limit(terms::Tuple, k, x::Vararg{Any, N}) where {N} = map(min, _term_key_limit(terms[1][2], k, x...), _terms_key_limit(Base.tail(terms), k, x...))
@inline _term_key_limit(f, k::Val, x::Vararg{Any, N}) where {N} = _inputs_key_limit(f, k, x...)
@inline _term_key_limit(xc::XC, k::Val, x::Vararg{Any, N}) where {N} = _terms_key_limit(xc.terms, k, x...)

# An LDA term of a GGA sum, given (ρ, σ), is checked at ρ alone.
_check_inputs(f::AbstractLDA, k::Val, ρ::Real, ::Real) = _check_inputs(f, k, ρ)
_check_inputs(f::AbstractLDA, k::Val, ρ::NTuple{2, Real}, ::NTuple{3, Real}) = _check_inputs(f, k, ρ)
@inline _inputs_ok(f::AbstractLDA, k::Val, ρ::Real, ::Real) = _inputs_ok(f, k, ρ)
@inline _inputs_ok(f::AbstractLDA, k::Val, ρ::NTuple{2, Real}, ::NTuple{3, Real}) = _inputs_ok(f, k, ρ)
@inline _inputs_excess(f::AbstractLDA, k::Val, ρ::Base.IEEEFloat, ::Base.IEEEFloat) = _inputs_excess(f, k, ρ)
@inline _inputs_excess(f::AbstractLDA, k::Val, ρ::NTuple{2, Base.IEEEFloat}, ::NTuple{3, Base.IEEEFloat}) = _inputs_excess(f, k, ρ)
@inline _inputs_key(f::AbstractLDA, k::Val, ρ::Base.IEEEFloat, ::Base.IEEEFloat) = _inputs_key(f, k, ρ)
@inline _inputs_key(f::AbstractLDA, k::Val, ρ::NTuple{2, Base.IEEEFloat}, ::NTuple{3, Base.IEEEFloat}) = _inputs_key(f, k, ρ)
@inline _inputs_key_limit(f::AbstractLDA, k::Val, ρ::Base.IEEEFloat, ::Base.IEEEFloat) = _inputs_key_limit(f, k, ρ)
@inline _inputs_key_limit(f::AbstractLDA, k::Val, ρ::NTuple{2, Base.IEEEFloat}, ::NTuple{3, Base.IEEEFloat}) = _inputs_key_limit(f, k, ρ)

# The inputs at which a term is evaluated: an LDA given (ρ, σ) takes ρ alone.
@inline _term_inputs(f, x::Vararg{Any, N}) where {N} = x
@inline _term_inputs(::AbstractLDA, ρ, σ) = (ρ,)

# The outputs `r` of a term evaluated at `_term_inputs(f, x...)` in the layout of the inputs x: an
# LDA's outputs given (ρ, σ) in the GGA layout (`_lda_in_gga`), any other unchanged.
@inline _in_layout(f, k::Val, r, x::Vararg{Any, N}) where {N} = r
@inline _in_layout(::AbstractLDA, k::Val, r, ρ::Real, σ::Real) = _lda_in_gga(k, Val(1), r)
@inline _in_layout(::AbstractLDA, k::Val, r, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) = _lda_in_gga(k, Val(2), r)

"""
    _lda_in_gga(Val(K), Val(nρ), r)

The outputs `r` of an LDA to order `K` with nρ density variables (1 restricted, 2 polarized) in the
field layout of a GGA's outputs (`_outputs`, with one σ variable restricted and three polarized):
each field without a σ derivative is the field of `r` of the same name, and each field with b ≥ 1 σ
derivatives is an exact zero of its shape (a number, or a tuple over the density multisets of size
a and the σ multisets of size b).
"""
@generated function _lda_in_gga(::Val{K}, ::Val{nρ}, r::NamedTuple{names}) where {K, nρ, names}
    return CodeGen._lda_in_gga(K, nρ, names)
end

# Σ wᵢ·rᵢ over the NamedTuples rᵢ of the terms, field by field.
@generated function _weighted(w::Real, r::NamedTuple{names}) where {names}
    return CodeGen._weighted(names)
end
@generated function _sum(a::NamedTuple{names}, b::NamedTuple{names}) where {names}
    return CodeGen._sum(names)
end
_scale(w, x::Real) = oftype(x, w) * x
_scale(w, x::Tuple) = ntuple(i -> _scale(w, x[i]), Val(length(x)))
_plus(x::Real, y::Real) = x + y
_plus(x::Tuple, y::Tuple) = ntuple(i -> x[i] + y[i], Val(length(x)))

# The weighted sum of the terms, each evaluated in its own evaluation type and not rounded to the
# result type: `_plus` promotes, so the sum is formed in the widest evaluation type of the terms.
# Rounding each term to the result type first would turn two terms beyond floatmax(Float32) with
# opposite signs into Inf - Inf = NaN, where their sum may be finite.
# `ev` evaluates a term that is not an XC: `_evaluate_unrounded` (`_term_sum_flagged` is the form
# whose evaluators also return a flag). `ev::E`: Julia does not specialize on a function argument
# that is only passed on, and the call then allocates.
@inline _term_sum(ev::E, terms::Tuple{Any}, k, x::Vararg{Any, N}) where {E, N} = _weighted(terms[1][1], _term_outputs(ev, terms[1][2], k, x...))
@inline function _term_sum(ev::E, terms::Tuple, k, x::Vararg{Any, N}) where {E, N}
    head = _weighted(terms[1][1], _term_outputs(ev, terms[1][2], k, x...))
    return _sum(head, _term_sum(ev, Base.tail(terms), k, x...))
end
@inline _term_outputs(ev::E, f, k::Val, x::Vararg{Any, N}) where {E, N} =
    _in_layout(f, k, _mirror_term(ev(f, k, _term_inputs(f, x...)...), f, _ruled_fields(f, k), _term_inputs(f, x...)...), x...)
# The rule for equal channels for a term whose own evaluator leaves it out: the loops of the sums are faster with it, except that of scan
# (`_SCAN_UNRULED`).
@inline _mirror_term(r::NamedTuple, f, ::Any, x::Vararg{Any, N}) where {N} = r
@inline _mirror_term(r::NamedTuple, f, ::Val{()}, x::Vararg{Any, N}) where {N} = _mirror_ties(r, x...)
@inline _mirror_term(r::NamedTuple, ::Union{SCANExchange, SCANCorrelation}, ::Val{()}, x::Vararg{Any, N}) where {N} = r
_term_outputs(ev::E, ::AbstractFunctional{<:Taylor}, ::Val, ::Vararg{Any, N}) where {E, N} = _throw_taylor_parameter()
# An XC term is its own weighted sum, not rounded: `_terms_in` has already converted its terms to
# the evaluation type of the outer XC, so the outputs are rounded once, by the outer XC.
@inline _term_outputs(ev::E, xc::XC, k::Val, x::Vararg{Any, N}) where {E, N} =
    _has_taylor(xc) ? _throw_taylor_parameter() : _term_sum(ev, xc.terms, k, x...)

# The terms in the evaluation type S of the XC: unchanged where S is the result type R, each
# in S otherwise (`_functional_in`: Float64 for a Float32 XC above `_float32_max_order`, through
# `_widened`).
# An XC with a `Taylor` term, weight, `exx` or `pt2` fraction is refused (`_has_taylor`, a function
# of the type).
@inline function _xc_derivatives_unchecked(xc::XC, k::Val, x::Vararg{Any, N}) where {N}
    _has_taylor(xc) && _throw_taylor_parameter()
    R = _result_type(xc, x...)
    return _outputs_in(R, _term_sum(_evaluate_unrounded, _terms_in(xc, R, _evaluation_type(xc, R, k)), k, x...))
end

@inline function _xc_derivatives_default(xc::XC, k::Val, x::Vararg{Any, N}) where {N}
    return _xc_derivatives_flagged(_evaluate_unrounded_default, xc, k, x...)
end

@inline function _xc_derivatives_raised(xc::XC, k::Val, x::Vararg{Any, N}) where {N}
    _has_taylor(xc) && _throw_taylor_parameter()
    R = _result_type(xc, x...)
    return _outputs_in(R, _term_sum(_evaluate_unrounded_raised, _terms_in(xc, R, _evaluation_type(xc, R, k)), k, x...))
end

# The weighted sum of the terms as `_xc_derivatives_unchecked` forms it, each term not an XC
# evaluated by `ev`, which returns its outputs and a flag (`_evaluate_unrounded_default`), and the
# flags of the terms combined by `|`.
@inline function _xc_derivatives_flagged(ev::E, xc::XC, k::Val, x::Vararg{Any, N}) where {E, N}
    _has_taylor(xc) && _throw_taylor_parameter()
    R = _result_type(xc, x...)
    r, flag = _term_sum_flagged(ev, _terms_in(xc, R, _evaluation_type(xc, R, k)), k, x...)
    return _outputs_in(R, r), flag
end

@inline function _term_sum_flagged(ev::E, terms::Tuple{Any}, k, x::Vararg{Any, N}) where {E, N}
    r, flag = _term_outputs_flagged(ev, terms[1][2], k, x...)
    return _weighted(terms[1][1], r), flag
end
@inline function _term_sum_flagged(ev::E, terms::Tuple, k, x::Vararg{Any, N}) where {E, N}
    r, flag = _term_outputs_flagged(ev, terms[1][2], k, x...)
    s, rest = _term_sum_flagged(ev, Base.tail(terms), k, x...)
    return _sum(_weighted(terms[1][1], r), s), flag | rest
end
@inline function _term_outputs_flagged(ev::E, f, k::Val, x::Vararg{Any, N}) where {E, N}
    r, flag = ev(f, k, _term_inputs(f, x...)...)
    return _in_layout(f, k, _mirror_term(r, f, _ruled_fields(f, k), _term_inputs(f, x...)...), x...), flag
end
_term_outputs_flagged(ev::E, ::AbstractFunctional{<:Taylor}, ::Val, ::Vararg{Any, N}) where {E, N} = _throw_taylor_parameter()
@inline _term_outputs_flagged(ev::E, xc::XC, k::Val, x::Vararg{Any, N}) where {E, N} =
    _has_taylor(xc) ? _throw_taylor_parameter() : _term_sum_flagged(ev, xc.terms, k, x...)

# The terms as `_xc_derivatives_unchecked` evaluates them: converted by `_terms_in`, then each by
# `_term_outputs`, an XC term through its own terms.
@inline function _raise_tested(xc::XC, k::Val, ::Type{I}) where {I}
    R = promote_type(_number_type(xc), I)
    return _terms_raise_tested(_terms_in(xc, R, _evaluation_type(xc, R, k)), k, I)
end
@inline _term_raise_tested(xc::XC, k::Val, ::Type{I}) where {I} = _terms_raise_tested(xc.terms, k, I)

# On restricted inputs an XC tests only the functionals that test restricted points as functionals
# of their own (`_tested_functionals` of each, at the same inputs): `tpss_c` tests none there, and
# an XC that tested it would carry a raised pass that never runs and does not vectorize.
@inline _tested_functionals(xc::XC, k::Val, ρ::AbstractVector, x::Vararg{AbstractVector, N}) where {N} =
    _restricted_tested(_raise_tested(xc, k, promote_type(eltype(ρ), map(eltype, x)...)), k, ρ, x...)
@inline _restricted_tested(::Tuple{}, ::Val, x::Vararg{AbstractVector, N}) where {N} = ()
@inline _restricted_tested(fs::Tuple, k::Val, x::Vararg{AbstractVector, N}) where {N} =
    ((_tested_functionals(fs[1], k, x...) isa Tuple{} ? () : (fs[1],))..., _restricted_tested(Base.tail(fs), k, x...)...)
@inline _terms_raise_tested(::Tuple{}, ::Val, ::Type) = ()
@inline _terms_raise_tested(terms::Tuple, k::Val, ::Type{I}) where {I} =
    (_term_raise_tested(terms[1][2], k, I)..., _terms_raise_tested(Base.tail(terms), k, I)...)
@inline _terms_in(xc::XC, ::Type{R}, ::Type{R}) where {R} = xc.terms
@inline _terms_in(xc::XC, ::Type{R}, ::Type{S}) where {R, S} = map(t -> (t[1], _functional_in(t[2], R, S)), xc.terms)

# Where `_terms_called` holds, a polarized meta-GGA sum at order 2 or above that is rounded to Float32, the sum must read the outputs of its
# terms from memory, so each term is a call that is not inlined. The SLP vectorizer of LLVM 20 (Julia 1.13) drops lanes in long groups of
# inlined sums (julia#65927): tpss(Float32) at order 2 lost its correlation in two outputs with AVX2 but without AVX-512. The item "tpss equals
# the sum of its terms" guards this with a Haswell target, which CI sets. A lowest supported Julia whose LLVM has the correction makes the
# calls unnecessary. The other sums stay inlined: calls take up to 1.2 times longer there, and their outputs are right on such a target.
@noinline _evaluate_unrounded_call(f, k::Val, x::Vararg{Any, N}) where {N} = _evaluate_unrounded(f, k, x...)
@inline _terms_called(::Val, x::Vararg{Any, N}) where {N} = false
@inline _terms_called(::Val{K}, ::NTuple{2, Real}, ::NTuple{3, Real}, ::NTuple{2, Real}) where {K} = K >= 2
function xc_derivatives(xc::XC, k::Val, x::Vararg{Any, N}) where {N}
    _check_inputs(xc, k, x...)
    _has_taylor(xc) && _throw_taylor_parameter()
    R = _result_type(xc, x...)
    S = _evaluation_type(xc, R, k)
    (_terms_called(k, x...) && R !== S) || return _xc_derivatives_unchecked(xc, k, x...)
    return _outputs_in(R, _term_sum(_evaluate_unrounded_call, _terms_in(xc, R, S), k, x...))
end

# An XC with a `Taylor` term (directly or inside an XC term), weight, `exx` or `pt2` fraction
# (`_has_taylor`): Σ wᵢ·eᵢ over the energy densities of the terms, each a `Taylor` in the parameters
# of its own term or weight, or a plain value, an LDA term at ρ alone. A plain weight scales a
# `Taylor` in its coefficient type, which `*` converts it to. Every other XC sums its terms as
# `xc_derivatives` does.
function energy_density(xc::XC, x::Vararg{Any, N}) where {N}
    _has_taylor(xc) || return xc_derivatives(xc, Val(0), x...).e
    _check_arity(xc, x...)
    return _term_energy(xc.terms, x...)
end
_taylor_term(t::Tuple) = _has_taylor(t[2]) | (t[1] isa Taylor)
_has_taylor(f) = f isa AbstractFunctional{<:Taylor}
_has_taylor(xc::XC) = any(_taylor_term, xc.terms) | (xc.exx isa Taylor) | (xc.pt2[1] isa Taylor) | (xc.pt2[2] isa Taylor)
_term_energy(terms::Tuple{Any}, x::Vararg{Any, N}) where {N} = _scale_energy(terms[1][1], _term_energy_density(terms[1][2], x...))
_term_energy(terms::Tuple, x::Vararg{Any, N}) where {N} =
    _term_energy((terms[1],), x...) + _term_energy(Base.tail(terms), x...)
# The energy density of a term at the inputs of the outer XC: an XC term through its own terms.
_term_energy_density(f, x::Vararg{Any, N}) where {N} = energy_density(f, _term_inputs(f, x...)...)
function _term_energy_density(xc::XC, x::Vararg{Any, N}) where {N}
    _has_taylor(xc) && return _term_energy(xc.terms, x...)
    _check_terms(xc.terms, Val(0), x...)
    return _xc_derivatives_unchecked(xc, Val(0), x...).e
end
_scale_energy(w, e::Real) = _scale(w, e)
_scale_energy(w, e::Taylor) = e * w
_scale_energy(w::Taylor, e::Real) = w * e
_scale_energy(w::Taylor, e::Taylor) = e * w

"""
    zk(e, ρ)

The energy per particle `e/ρ`, or zero where the density ρ is zero. For a polarized density
`(ρα, ρβ)` the total density is used.
"""
zk(e::Real, ρ::Real) = iszero(ρ) ? zero(e / one(ρ)) : e / ρ
zk(e::Real, ρ::Tuple) = zk(e, sum(ρ))

# pbe() and tpss() on Float64 polarized inputs, at order 1 on 128-bit vectors: the point loop with two
# chains, measured faster than with four (Apple M-series; pbe() also faster than with one, tpss() as
# fast as with one); the other composites and Float32 measure slower with two (see
# `_interleave_count`).
const _PBE64 = XC{Float64, Tuple{Tuple{Float64, PBEExchange{Float64, Float64}}, Tuple{Float64, PBECorrelation{Float64}}}, Float64}
_interleave_count(f::_PBE64, ::Val{1}, ρ::Matrix{Float64}) = _VECTOR_BITS <= 128 ? Val(2) : _wide_interleave(f, Val(1), Val(2))
const _TPSS64 = XC{Float64, Tuple{Tuple{Float64, TPSSExchange{Float64, Float64}}, Tuple{Float64, TPSSCorrelation{Float64}}}, Float64}
_interleave_count(f::_TPSS64, ::Val{1}, ρ::Matrix{Float64}) = _VECTOR_BITS <= 128 ? Val(2) : _wide_interleave(f, Val(1), Val(2))
