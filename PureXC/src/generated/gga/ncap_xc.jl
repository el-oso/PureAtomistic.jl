# Written by gen/convert.jl from math/gga/ncap_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:ncap_xc}) = Val(:ncap_xc)
_math_external(::Val{:ncap_xc}) = ()
_math_defaults(::Val{:ncap_xc}, ::Type{Float64}) = (;)
_math_defaults(::Val{:ncap_xc}, ::Type{Float32}) = (;)
_math_defaults(::Val{:ncap_xc}, ::Type{BigFloat}) = (;)

@inline function _math_construct(::Val{:ncap_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    return MathMix(XC(((convert(_R, 1), _math_semilocal(_math_build(Val(:ncap_x), _T, _P))), (convert(_R, 1), _math_semilocal(p86_c(_T))))), (), nothing)
end
