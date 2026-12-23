# Written by gen/convert.jl from math/mgga/hle17_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:hle17_xc}) = Val(:hle17_xc)
_math_external(::Val{:hle17_xc}) = ()
_math_defaults(::Val{:hle17_xc}, ::Type{Float64}) = (;)
_math_defaults(::Val{:hle17_xc}, ::Type{Float32}) = (;)
_math_defaults(::Val{:hle17_xc}, ::Type{BigFloat}) = (;)
_math_constants(::Val{:hle17_xc}, ::Type{Float64}) = (; _c1 = 1.25, _c2 = 0.5)
_math_constants(::Val{:hle17_xc}, ::Type{Float32}) = (; _c1 = 1.25f0, _c2 = 0.5f0)
_math_constants(::Val{:hle17_xc}, ::Type{BigFloat}) = (; _c1 = big"1.25", _c2 = big"0.5")

@inline function _math_construct(::Val{:hle17_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1, _c2) = _math_constants(Val(:hle17_xc), _R)
    return MathMix(XC(((_c1, _math_semilocal(tpss_x(_T))), (_c2, _math_semilocal(tpss_c(_T))))), (), nothing)
end
