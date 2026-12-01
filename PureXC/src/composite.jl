# Sums of weighted functionals, such as PBE exchange plus PBE correlation.

"""
    XC(terms)

The functional Σ wᵢ·fᵢ over `terms = ((w₁, f₁), (w₂, f₂), …)`, with real weights wᵢ. All terms
belong to one family (LDA or GGA). `energy_density`, `xc_derivatives` and `xc_evaluate!` sum the
weighted terms. Each term is evaluated by its own driver in its own evaluation type
(`_evaluation_type`), or in Float64 when the XC is Float32 above its `_float32_max_order`; the
weighted terms are summed in the widest of those types, and each output is rounded once to the
result type. A term may itself be an XC: it is evaluated as its weighted sum, in the evaluation type
of the outer XC, and rounded with the outer sum.
"""
struct XC{T, TS <: Tuple} <: AbstractFunctional{T}
    terms::TS
    function XC{T, TS}(terms) where {T, TS <: Tuple}
        isempty(terms) && throw(ArgumentError("xc: an XC needs at least one term"))
        fams = map(t -> family(t[2]), terms)
        all(==(first(fams)), fams) || throw(ArgumentError(lazy"xc: the terms of an XC must share one family, got $fams"))
        return new{T, TS}(terms)
    end
end
XC(terms::Tuple{Vararg{Tuple{Real, AbstractFunctional}}}) =
    XC{promote_type(map(t -> _number_type(t[2]), terms)...), typeof(terms)}(terms)

"""
    pbe(T = Float64)

PBE exchange plus PBE correlation, Libxc's `gga_x_pbe` + `gga_c_pbe`, in the number type `T`.
"""
pbe(::Type{T} = Float64) where {T} = XC(((1, pbe_x(T)), (1, pbe_c(T))))

family(xc::XC) = family(xc.terms[1][2])
kind(::XC) = :exchange_correlation
_with_number_type(xc::XC, ::Type{S}) where {S} = XC(map(t -> (t[1], _with_number_type(t[2], S)), xc.terms))
@inline _widened(xc::XC, ::Type{S}) where {S} = XC(map(t -> (t[1], _widened(t[2], S)), xc.terms))
# An XC is evaluated in Float32 at order 0, and every term in Float64 above it. The orders of its
# terms do not bound it: their outputs can cancel or overflow together. Measured for pbe(Float32)
# over the accepted domain by `test/scans/xc_float32_order.jl` with the per-entry bounds (an order
# passes when every entry is within its bound and every bound is below 1 relative). At order 1,
# vsigma of pbe_x and of pbe_c cancel at small reduced gradient (μ = βπ²/3): 7550 restricted
# entries have bounds of at least 1/eps(Float32) through the cancellation of the sum alone, with
# κ_sum = Σ|wᵢ·eᵢ|/|Σ wᵢ·eᵢ| from 1e5 to 1e17. There the Float32 sum is wrong by 0.2 to 4e10
# relative and the Float64 sum by at most about 5e-16·κ_sum; polarized, 1490 entries reach such
# bounds the same way. Orders 2 and 3 have entries beyond their bounds as well (v2sigma2 at
# (1.0f-12, 1.5777218f-30)). At order 0 every entry is within its bound (at most 0.18 of it) and
# every bound is below 1 relative, over polarized points with σαβ = +c, 0, −c and −prevfloat(c)
# (c = √σαα·√σββ), where pbe_c's input condition is taken in (n_α, n_β, σ_tot) wherever its
# Float32 σ_tot = σαα + 2σαβ + σββ is exact; at 2010 polarized entries the condition in σαα, σαβ
# and σββ as given is at least 1/eps(Float32), where σ_tot nearly cancels.
_float32_max_order(::Type{<:XC}) = 0

function _check_inputs(xc::XC, k::Val, x::Vararg{Any, N}) where {N}
    foreach(t -> _check_inputs(t[2], k, x...), xc.terms)
    return nothing
end
@inline _inputs_ok(xc::XC, k::Val, x::Vararg{Any, N}) where {N} = _terms_ok(xc.terms, k, x...)
@inline _terms_ok(::Tuple{}, k, x::Vararg{Any, N}) where {N} = true
@inline _terms_ok(terms::Tuple, k, x::Vararg{Any, N}) where {N} = _inputs_ok(terms[1][2], k, x...) & _terms_ok(Base.tail(terms), k, x...)

# Σ wᵢ·rᵢ over the NamedTuples rᵢ of the terms, field by field.
@generated function _weighted(w::Real, r::NamedTuple{names}) where {names}
    return :(NamedTuple{$names}($(Expr(:tuple, (:(_scale(w, r.$n)) for n in names)...))))
end
@generated function _sum(a::NamedTuple{names}, b::NamedTuple{names}) where {names}
    return :(NamedTuple{$names}($(Expr(:tuple, (:(_plus(a.$n, b.$n)) for n in names)...))))
end
_scale(w, x::Real) = oftype(x, w) * x
_scale(w, x::Tuple) = ntuple(i -> _scale(w, x[i]), Val(length(x)))
_plus(x::Real, y::Real) = x + y
_plus(x::Tuple, y::Tuple) = ntuple(i -> x[i] + y[i], Val(length(x)))

# The weighted sum of the terms, each evaluated in its own evaluation type and not rounded to the
# result type: `_plus` promotes, so the sum is formed in the widest evaluation type of the terms.
# Rounding each term to the result type first would turn two terms beyond floatmax(Float32) with
# opposite signs into Inf - Inf = NaN, where their sum may be finite.
# `ev` evaluates a term that is not an XC: `_evaluate_unrounded`, or `_evaluate_unrounded_default`
# at the default seeds. `ev::E`: Julia does not specialize on a function argument that is only
# passed on, and the call then allocates.
@inline _term_sum(ev::E, terms::Tuple{Any}, k, x::Vararg{Any, N}) where {E, N} = _weighted(terms[1][1], _term_outputs(ev, terms[1][2], k, x...))
@inline function _term_sum(ev::E, terms::Tuple, k, x::Vararg{Any, N}) where {E, N}
    head = _weighted(terms[1][1], _term_outputs(ev, terms[1][2], k, x...))
    return _sum(head, _term_sum(ev, Base.tail(terms), k, x...))
end
@inline _term_outputs(ev::E, f, k::Val, x::Vararg{Any, N}) where {E, N} = ev(f, k, x...)
_term_outputs(ev::E, ::AbstractFunctional{<:Taylor}, ::Val, ::Vararg{Any, N}) where {E, N} = _throw_taylor_parameter()
# An XC term is its own weighted sum, not rounded: `_terms_in` has already converted its terms to
# the evaluation type of the outer XC, so the outputs are rounded once, by the outer XC.
@inline _term_outputs(ev::E, xc::XC, k::Val, x::Vararg{Any, N}) where {E, N} =
    _has_taylor(xc) ? _throw_taylor_parameter() : _term_sum(ev, xc.terms, k, x...)

# The terms in the evaluation type S of the XC: unchanged where S is the result type R, each
# in S otherwise (`_functional_in`: Float64 for a Float32 XC above `_float32_max_order`, through
# `_widened`).
@inline function _xc_derivatives_unchecked(xc::XC, k::Val, x::Vararg{Any, N}) where {N}
    R = _result_type(xc, x...)
    return _outputs_in(R, _term_sum(_evaluate_unrounded, _terms_in(xc, R, _evaluation_type(xc, R, k)), k, x...))
end

@inline function _xc_derivatives_default(xc::XC, k::Val, x::Vararg{Any, N}) where {N}
    R = _result_type(xc, x...)
    r, raised = _term_sum_default(_terms_in(xc, R, _evaluation_type(xc, R, k)), k, x...)
    return _outputs_in(R, r), raised
end

# `_term_sum` of `_evaluate_unrounded_default`, in the same order, with the flags of the terms
# combined by `|`.
@inline function _term_sum_default(terms::Tuple{Any}, k, x::Vararg{Any, N}) where {N}
    r, raised = _term_outputs_default(terms[1][2], k, x...)
    return _weighted(terms[1][1], r), raised
end
@inline function _term_sum_default(terms::Tuple, k, x::Vararg{Any, N}) where {N}
    r, raised = _term_outputs_default(terms[1][2], k, x...)
    s, rest = _term_sum_default(Base.tail(terms), k, x...)
    return _sum(_weighted(terms[1][1], r), s), raised | rest
end
@inline _term_outputs_default(f, k::Val, x::Vararg{Any, N}) where {N} = _evaluate_unrounded_default(f, k, x...)
_term_outputs_default(::AbstractFunctional{<:Taylor}, ::Val, ::Vararg{Any, N}) where {N} = _throw_taylor_parameter()
@inline _term_outputs_default(xc::XC, k::Val, x::Vararg{Any, N}) where {N} =
    _has_taylor(xc) ? _throw_taylor_parameter() : _term_sum_default(xc.terms, k, x...)

# The terms as `_xc_derivatives_unchecked` evaluates them: converted by `_terms_in`, then each by
# `_term_outputs`, an XC term through its own terms.
@inline function _raise_tested(xc::XC, k::Val, ::Type{I}) where {I}
    R = promote_type(_number_type(xc), I)
    return _terms_raise_tested(_terms_in(xc, R, _evaluation_type(xc, R, k)), k, I)
end
@inline _term_raise_tested(xc::XC, k::Val, ::Type{I}) where {I} = _terms_raise_tested(xc.terms, k, I)
@inline _terms_raise_tested(::Tuple{}, ::Val, ::Type) = ()
@inline _terms_raise_tested(terms::Tuple, k::Val, ::Type{I}) where {I} =
    (_term_raise_tested(terms[1][2], k, I)..., _terms_raise_tested(Base.tail(terms), k, I)...)
@inline _terms_in(xc::XC, ::Type{R}, ::Type{R}) where {R} = xc.terms
@inline _terms_in(xc::XC, ::Type{R}, ::Type{S}) where {R, S} = map(t -> (t[1], _functional_in(t[2], R, S)), xc.terms)

function xc_derivatives(xc::XC, k::Val, x::Vararg{Any, N}) where {N}
    _check_inputs(xc, k, x...)
    return _xc_derivatives_unchecked(xc, k, x...)
end

# An XC with a term whose number type is a `Taylor`, directly or inside an XC term (its own number
# type is then that `Taylor` or, mixed with plain terms, `Real`): Σ wᵢ·eᵢ over the energy densities
# of the terms, each a `Taylor` in the parameters of its own term or a plain value. A weight scales
# a `Taylor` in its coefficient type, which `*` converts it to. Every other XC sums its terms as
# `xc_derivatives` does, which refuses an XC term with a `Taylor`-typed term as it refuses that term.
function energy_density(xc::XC, x::Vararg{Any, N}) where {N}
    any(_taylor_term, xc.terms) || return xc_derivatives(xc, Val(0), x...).e
    return _term_energy(xc.terms, x...)
end
_taylor_term(t::Tuple) = _has_taylor(t[2])
_has_taylor(f) = f isa AbstractFunctional{<:Taylor}
_has_taylor(xc::XC) = any(_taylor_term, xc.terms)
_term_energy(terms::Tuple{Any}, x::Vararg{Any, N}) where {N} = _scale_energy(terms[1][1], energy_density(terms[1][2], x...))
_term_energy(terms::Tuple, x::Vararg{Any, N}) where {N} =
    _term_energy((terms[1],), x...) + _term_energy(Base.tail(terms), x...)
_scale_energy(w, e::Real) = _scale(w, e)
_scale_energy(w, e::Taylor) = e * w

"""
    zk(e, ρ)

The energy per particle `e/ρ`, or zero where the density ρ is zero. For a polarized density
`(ρα, ρβ)` the total density is used.
"""
zk(e::Real, ρ::Real) = iszero(ρ) ? zero(e / one(ρ)) : e / ρ
zk(e::Real, ρ::Tuple) = zk(e, sum(ρ))
