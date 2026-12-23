# Written by gen/convert.jl from math/mgga/vcml_rvv10_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:vcml_rvv10_xc}) = Val(:vcml_rvv10_xc)
_math_external(::Val{:vcml_rvv10_xc}) = ()
_math_defaults(::Val{:vcml_rvv10_xc}, ::Type{Float64}) = (;)
_math_defaults(::Val{:vcml_rvv10_xc}, ::Type{Float32}) = (;)
_math_defaults(::Val{:vcml_rvv10_xc}, ::Type{BigFloat}) = (;)

@inline function _math_construct(::Val{:vcml_rvv10_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathMGGA{:vcml_rvv10_xc, _T, _P}(_q, (; vcml_x = _math_build(Val(:vcml_x), _P, _P), regtpss_c = _math_build(Val(:regtpss_c), _P, _P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_total(_f::MathMGGA{:vcml_rvv10_xc}, _p::MathPoint, _a, _b)
    _c = _f.components
    _n = _p.n
    return _n * (_component_per_particle(_c.vcml_x, _p) + _component_per_particle(_c.regtpss_c, _p))
end

@inline function _math_total(_f::MathMGGA{:vcml_rvv10_xc}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _n = _p.n
    return _n * (_component_per_particle(_c.vcml_x, _p) + _component_per_particle(_c.regtpss_c, _p))
end

_math_shape(::MathMGGA{:vcml_rvv10_xc}) = _JointTotal()
kind(::MathMGGA{:vcml_rvv10_xc}) = :exchange_correlation

@inline function nonlocal_term(_f::MathMGGA{:vcml_rvv10_xc, _T, _P}) where {_T, _P}
    return _throw_no_rvv10()
end
