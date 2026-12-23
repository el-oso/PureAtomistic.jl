# Written by gen/convert.jl from math/mgga/scan_rvv10_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:scan_rvv10_c}) = Val(:scan_rvv10_c)
_math_external(::Val{:scan_rvv10_c}) = ()
_math_defaults(::Val{:scan_rvv10_c}, ::Type{Float64}) = (;)
_math_defaults(::Val{:scan_rvv10_c}, ::Type{Float32}) = (;)
_math_defaults(::Val{:scan_rvv10_c}, ::Type{BigFloat}) = (;)

@inline function _math_construct(::Val{:scan_rvv10_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathMGGA{:scan_rvv10_c, _T, _P}(_q, (; scan_c = _math_build(Val(:scan_c), _P, _P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_total(_f::MathMGGA{:scan_rvv10_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _n = _p.n
    return _n * _component_per_particle(_c.scan_c, _p)
end

@inline function _math_total(_f::MathMGGA{:scan_rvv10_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _n = _p.n
    return _n * _component_per_particle(_c.scan_c, _p)
end

_math_shape(::MathMGGA{:scan_rvv10_c}) = _ReducedTotal()
kind(::MathMGGA{:scan_rvv10_c}) = :correlation

@inline function nonlocal_term(_f::MathMGGA{:scan_rvv10_c, _T, _P}) where {_T, _P}
    return _throw_no_rvv10()
end
