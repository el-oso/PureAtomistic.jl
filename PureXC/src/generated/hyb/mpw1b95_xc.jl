# Written by gen/convert.jl from math/hyb/mpw1b95_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:mpw1b95_xc}) = Val(:mpw1b95_xc)
_math_external(::Val{:mpw1b95_xc}) = ()
_math_defaults(::Val{:mpw1b95_xc}, ::Type{Float64}) = (; a0 = 0.31)
_math_defaults(::Val{:mpw1b95_xc}, ::Type{Float32}) = (; a0 = 0.31f0)
_math_defaults(::Val{:mpw1b95_xc}, ::Type{BigFloat}) = (; a0 = big"0.31")
_math_file(::Val{:mpwb1k_xc}) = Val(:mpw1b95_xc)
_math_external(::Val{:mpwb1k_xc}) = ()
_math_defaults(::Val{:mpwb1k_xc}, ::Type{Float64}) = (; a0 = 0.44)
_math_defaults(::Val{:mpwb1k_xc}, ::Type{Float32}) = (; a0 = 0.44f0)
_math_defaults(::Val{:mpwb1k_xc}, ::Type{BigFloat}) = (; a0 = big"0.44")

@inline function _math_construct(::Val{:mpw1b95_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; a0) = _q
    _q1 = 1 - a0
    return MathMGGA{:mpw1b95_xc, _T, _P}((; _q..., _q1), (; mpw91_x = mpw91_x(_P), bc95_c = _math_build(Val(:bc95_c), _P, _P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_total(_f::MathMGGA{:mpw1b95_xc}, _p::MathPoint, _a, _b)
    _c = _f.components
    (; _q1) = _f.params
    _n = _p.n
    return _n * (_q1 * _component_per_particle(_c.mpw91_x, _p) + _component_per_particle(_c.bc95_c, _p))
end

@inline function _math_total(_f::MathMGGA{:mpw1b95_xc}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    (; _q1) = _f.params
    _n = _p.n
    return _n * (_q1 * _component_per_particle(_c.mpw91_x, _p) + _component_per_particle(_c.bc95_c, _p))
end

_math_shape(::MathMGGA{:mpw1b95_xc}) = _JointTotal()
kind(::MathMGGA{:mpw1b95_xc}) = :exchange_correlation

@inline function _math_exchange_terms(_f::MathMGGA{:mpw1b95_xc, _T, _P}) where {_T, _P}
    (; a0) = _f.params
    return (AttenuatedExchange{:erf, _T}(a0, 0, 0),)
end
