# Written by gen/convert.jl from math/hyb/bhandhlyp_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:bhandhlyp_xc}) = Val(:bhandhlyp_xc)
_math_external(::Val{:bhandhlyp_xc}) = (:a0,)
_math_defaults(::Val{:bhandhlyp_xc}, ::Type{Float64}) = (; a0 = 0.5)
_math_defaults(::Val{:bhandhlyp_xc}, ::Type{Float32}) = (; a0 = 0.5f0)
_math_defaults(::Val{:bhandhlyp_xc}, ::Type{BigFloat}) = (; a0 = big"0.50")

@inline function _math_construct(::Val{:bhandhlyp_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; a0) = _q
    return MathMix(XC(((1 - a0, _math_semilocal(b88_x(_T))), (convert(_R, 1), _math_semilocal(lyp_c(_T))))), (AttenuatedExchange{:erf, _T}(a0, 0, 0),), nothing)
end
