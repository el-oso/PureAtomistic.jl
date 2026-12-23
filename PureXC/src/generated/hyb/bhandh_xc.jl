# Written by gen/convert.jl from math/hyb/bhandh_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:bhandh_xc}) = Val(:bhandh_xc)
_math_external(::Val{:bhandh_xc}) = (:a0,)
_math_defaults(::Val{:bhandh_xc}, ::Type{Float64}) = (; a0 = 0.5)
_math_defaults(::Val{:bhandh_xc}, ::Type{Float32}) = (; a0 = 0.5f0)
_math_defaults(::Val{:bhandh_xc}, ::Type{BigFloat}) = (; a0 = big"0.50")

@inline function _math_construct(::Val{:bhandh_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; a0) = _q
    return MathMix(XC(((1 - a0, _math_semilocal(lda_x(_T))), (convert(_R, 1), _math_semilocal(lyp_c(_T))))), (AttenuatedExchange{:erf, _T}(a0, 0, 0),), nothing)
end
