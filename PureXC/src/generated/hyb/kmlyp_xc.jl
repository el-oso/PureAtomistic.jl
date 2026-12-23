# Written by gen/convert.jl from math/hyb/kmlyp_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:kmlyp_xc}) = Val(:kmlyp_xc)
_math_external(::Val{:kmlyp_xc}) = (:a0, :ac)
_math_defaults(::Val{:kmlyp_xc}, ::Type{Float64}) = (; a0 = 0.557, ac = 0.448)
_math_defaults(::Val{:kmlyp_xc}, ::Type{Float32}) = (; a0 = 0.557f0, ac = 0.448f0)
_math_defaults(::Val{:kmlyp_xc}, ::Type{BigFloat}) = (; a0 = big"0.557", ac = big"0.448")

@inline function _math_construct(::Val{:kmlyp_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; a0, ac) = _q
    return MathMix(XC(((1 - a0, _math_semilocal(lda_x(_T))), (1 - ac, _math_semilocal(lda_c_vwn_rpa(_T))), (ac, _math_semilocal(lyp_c(_T))))), (AttenuatedExchange{:erf, _T}(a0, 0, 0),), nothing)
end
