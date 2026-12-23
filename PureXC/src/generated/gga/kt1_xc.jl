# Written by gen/convert.jl from math/gga/kt1_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:kt1_xc}) = Val(:kt1_xc)
_math_external(::Val{:kt1_xc}) = ()
_math_defaults(::Val{:kt1_xc}, ::Type{Float64}) = (;)
_math_defaults(::Val{:kt1_xc}, ::Type{Float32}) = (;)
_math_defaults(::Val{:kt1_xc}, ::Type{BigFloat}) = (;)

@inline function _math_construct(::Val{:kt1_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    return MathMix(XC(((convert(_R, 1), _math_semilocal(_math_build(Val(:kt1_x), _T, _P))), (convert(_R, 1), _math_semilocal(lda_c_vwn(_T))))), (), nothing)
end
