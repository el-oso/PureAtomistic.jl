# Written by gen/convert.jl from math/hyb/x1b95_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:x1b95_xc}) = Val(:x1b95_xc)
_math_external(::Val{:x1b95_xc}) = ()
_math_defaults(::Val{:x1b95_xc}, ::Type{Float64}) = (; a0 = 0.3, a1 = 0.675, a2 = 0.235)
_math_defaults(::Val{:x1b95_xc}, ::Type{Float32}) = (; a0 = 0.3f0, a1 = 0.675f0, a2 = 0.235f0)
_math_defaults(::Val{:x1b95_xc}, ::Type{BigFloat}) = (; a0 = big"0.30", a1 = big"0.675", a2 = big"0.235")
_math_file(::Val{:xb1k_xc}) = Val(:x1b95_xc)
_math_external(::Val{:xb1k_xc}) = ()
_math_defaults(::Val{:xb1k_xc}, ::Type{Float64}) = (; a0 = 0.43, a1 = 0.675, a2 = 0.235)
_math_defaults(::Val{:xb1k_xc}, ::Type{Float32}) = (; a0 = 0.43f0, a1 = 0.675f0, a2 = 0.235f0)
_math_defaults(::Val{:xb1k_xc}, ::Type{BigFloat}) = (; a0 = big"0.43", a1 = big"0.675", a2 = big"0.235")

@inline function _math_construct(::Val{:x1b95_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; a0, a1, a2) = _q
    _q1 = a0 * a1
    _q2 = a0 * a2
    return MathMGGA{:x1b95_xc, _T, _P}((; _q..., _q1, _q2), (; b88_x = b88_x(_P), pw91_x = _math_build(Val(:pw91_x), _P, _P), bc95_c = _math_build(Val(:bc95_c), _P, _P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_total(_f::MathMGGA{:x1b95_xc}, _p::MathPoint, _a, _b)
    _c = _f.components
    (; _q1, _q2) = _f.params
    _n = _p.n
    return _n * (_q1 * _component_per_particle(_c.b88_x, _p) + _q2 * _component_per_particle(_c.pw91_x, _p) + _component_per_particle(_c.bc95_c, _p))
end

@inline function _math_total(_f::MathMGGA{:x1b95_xc}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    (; _q1, _q2) = _f.params
    _n = _p.n
    return _n * (_q1 * _component_per_particle(_c.b88_x, _p) + _q2 * _component_per_particle(_c.pw91_x, _p) + _component_per_particle(_c.bc95_c, _p))
end

_math_shape(::MathMGGA{:x1b95_xc}) = _JointTotal()
kind(::MathMGGA{:x1b95_xc}) = :exchange_correlation

@inline function _math_exchange_terms(_f::MathMGGA{:x1b95_xc, _T, _P}) where {_T, _P}
    (; a0) = _f.params
    return (AttenuatedExchange{:erf, _T}(a0, 0, 0),)
end
