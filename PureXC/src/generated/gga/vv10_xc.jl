# Written by gen/convert.jl from math/gga/vv10_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:vv10_xc}) = Val(:vv10_xc)
_math_external(::Val{:vv10_xc}) = (:b, :C)
_math_defaults(::Val{:vv10_xc}, ::Type{Float64}) = (; C = 0.0093, b = 5.9)
_math_defaults(::Val{:vv10_xc}, ::Type{Float32}) = (; C = 0.0093f0, b = 5.9f0)
_math_defaults(::Val{:vv10_xc}, ::Type{BigFloat}) = (; C = big"0.0093", b = big"5.9")

@inline function _math_construct(::Val{:vv10_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; C, b) = _q
    return MathMix(XC(((convert(_R, 1), _math_semilocal(_math_build(Val(:rpw86_x), _T, _P))), (convert(_R, 1), _math_semilocal(pbe_c(_T))))), (), VV10Correlation{_T}(b, C, 1.0e-15))
end
