# Written by gen/convert.jl from math/mgga/scan_vv10_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:scan_vv10_c}) = Val(:scan_vv10_c)
_math_external(::Val{:scan_vv10_c}) = ()
_math_defaults(::Val{:scan_vv10_c}, ::Type{Float64}) = (;)
_math_defaults(::Val{:scan_vv10_c}, ::Type{Float32}) = (;)
_math_defaults(::Val{:scan_vv10_c}, ::Type{BigFloat}) = (;)
_math_constants(::Val{:scan_vv10_c}, ::Type{Float64}) = (; _c1 = 0.0093)
_math_constants(::Val{:scan_vv10_c}, ::Type{Float32}) = (; _c1 = 0.0093f0)
_math_constants(::Val{:scan_vv10_c}, ::Type{BigFloat}) = (; _c1 = big"0.0093")

@inline function _math_construct(::Val{:scan_vv10_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1) = _math_constants(Val(:scan_vv10_c), _R)
    return MathMix(XC(((convert(_R, 1), _math_semilocal(scan_c(_T))),)), (), VV10Correlation{_T}(14, _c1, 1.0e-15))
end
