# Written by gen/convert.jl from math/hyb/b86b95_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:b86b95_xc}) = Val(:b86b95_xc)
_math_external(::Val{:b86b95_xc}) = ()
_math_defaults(::Val{:b86b95_xc}, ::Type{Float64}) = (; a0 = 0.28)
_math_defaults(::Val{:b86b95_xc}, ::Type{Float32}) = (; a0 = 0.28f0)
_math_defaults(::Val{:b86b95_xc}, ::Type{BigFloat}) = (; a0 = big"0.28")

@inline function _math_construct(::Val{:b86b95_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; a0) = _q
    _q1 = 1 - a0
    return MathMGGA{:b86b95_xc, _T, _P}((; _q..., _q1), (; b86_x = _math_build(Val(:b86_x), _P, _P), bc95_c = _math_build(Val(:bc95_c), _P, _P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_total(_f::MathMGGA{:b86b95_xc}, _p::MathPoint, _a, _b)
    _c = _f.components
    (; _q1) = _f.params
    _n = _p.n
    return _n * (_q1 * _component_per_particle(_c.b86_x, _p) + _component_per_particle(_c.bc95_c, _p))
end

@inline function _math_total(_f::MathMGGA{:b86b95_xc}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    (; _q1) = _f.params
    _n = _p.n
    return _n * (_q1 * _component_per_particle(_c.b86_x, _p) + _component_per_particle(_c.bc95_c, _p))
end

_math_shape(::MathMGGA{:b86b95_xc}) = _JointTotal()
kind(::MathMGGA{:b86b95_xc}) = :exchange_correlation

@inline function _math_exchange_terms(_f::MathMGGA{:b86b95_xc, _T, _P}) where {_T, _P}
    (; a0) = _f.params
    return (AttenuatedExchange{:erf, _T}(a0, 0, 0),)
end
