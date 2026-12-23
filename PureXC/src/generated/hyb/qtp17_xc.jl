# Written by gen/convert.jl from math/hyb/qtp17_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:qtp17_xc}) = Val(:qtp17_xc)
_math_external(::Val{:qtp17_xc}) = (:a0, :ac)
_math_defaults(::Val{:qtp17_xc}, ::Type{Float64}) = (; a0 = 0.62, ac = 0.8)
_math_defaults(::Val{:qtp17_xc}, ::Type{Float32}) = (; a0 = 0.62f0, ac = 0.8f0)
_math_defaults(::Val{:qtp17_xc}, ::Type{BigFloat}) = (; a0 = big"0.62", ac = big"0.80")

@inline function _math_construct(::Val{:qtp17_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; a0, ac) = _q
    return MathMix(XC(((1 - a0, _math_semilocal(lda_x(_T))), (1 - ac, _math_semilocal(lda_c_vwn_rpa(_T))), (ac, _math_semilocal(lyp_c(_T))))), (AttenuatedExchange{:erf, _T}(a0, 0, 0),), nothing)
end
