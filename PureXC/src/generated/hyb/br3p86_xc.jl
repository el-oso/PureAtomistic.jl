# Written by gen/convert.jl from math/hyb/br3p86_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:br3p86_xc}) = Val(:br3p86_xc)
_math_external(::Val{:br3p86_xc}) = (:a0, :ax, :ac)
_math_defaults(::Val{:br3p86_xc}, ::Type{Float64}) = (; a0 = 0.22, ac = 0.85, ax = 0.67)
_math_defaults(::Val{:br3p86_xc}, ::Type{Float32}) = (; a0 = 0.22f0, ac = 0.85f0, ax = 0.67f0)
_math_defaults(::Val{:br3p86_xc}, ::Type{BigFloat}) = (; a0 = big"0.22", ac = big"0.85", ax = big"0.67")

@inline function _math_construct(::Val{:br3p86_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; a0, ac, ax) = _q
    _q1 = 1 - a0 - ax
    _q2 = 1 - ac
    return MathLaplacian{:br3p86_xc, _T, _P}((; _q..., _q1, _q2), (; slater_x = lda_x(_P), br89_1_x = _math_build(Val(:br89_1_x), _P, _P), lda_c_vwn = lda_c_vwn(_P), p86vwn_c = _math_build(Val(:p86vwn_c), _P, _P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_total(_f::MathLaplacian{:br3p86_xc}, _p::MathPoint, _a, _b)
    _c = _f.components
    (; _q1, _q2, ac, ax) = _f.params
    _n = _p.n
    _v1 = _n * (_q1 * _component_per_particle(_c.slater_x, _p) + ax * _component_per_particle(_c.br89_1_x, _p) + _q2 * _component_per_particle(_c.lda_c_vwn, _p) + ac * _component_per_particle(_c.p86vwn_c, _p))
    return _v1
end

@inline function _math_total(_f::MathLaplacian{:br3p86_xc}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    (; _q1, _q2, ac, ax) = _f.params
    _n = _p.n
    _v1 = _n * (_q1 * _component_per_particle(_c.slater_x, _p) + ax * _component_per_particle(_c.br89_1_x, _p) + _q2 * _component_per_particle(_c.lda_c_vwn, _p) + ac * _component_per_particle(_c.p86vwn_c, _p))
    return _v1
end

_math_shape(::MathLaplacian{:br3p86_xc}) = _JointTotal()
kind(::MathLaplacian{:br3p86_xc}) = :exchange_correlation

_math_uses_tau(::MathLaplacian{:br3p86_xc}) = Val(true)

@inline function _math_exchange_terms(_f::MathLaplacian{:br3p86_xc, _T, _P}) where {_T, _P}
    (; a0) = _f.params
    return (AttenuatedExchange{:erf, _T}(a0, 0, 0),)
end
