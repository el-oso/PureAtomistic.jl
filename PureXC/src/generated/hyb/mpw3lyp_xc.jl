# Written by gen/convert.jl from math/hyb/mpw3lyp_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:mpw3lyp_xc}) = Val(:mpw3lyp_xc)
_math_external(::Val{:mpw3lyp_xc}) = (:a0, :ax, :ac)
_math_defaults(::Val{:mpw3lyp_xc}, ::Type{Float64}) = (; a0 = 0.218, ac = 0.871, ax = 0.709)
_math_defaults(::Val{:mpw3lyp_xc}, ::Type{Float32}) = (; a0 = 0.218f0, ac = 0.871f0, ax = 0.709f0)
_math_defaults(::Val{:mpw3lyp_xc}, ::Type{BigFloat}) = (; a0 = big"0.218", ac = big"0.871", ax = big"0.709")

@inline function _math_construct(::Val{:mpw3lyp_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; a0, ac, ax) = _q
    return MathMix(XC(((1 - a0 - ax, _math_semilocal(lda_x(_T))), (ax, _math_semilocal(mpw91_x(_T))), (1 - ac, _math_semilocal(lda_c_vwn_rpa(_T))), (ac, _math_semilocal(lyp_c(_T))))), (AttenuatedExchange{:erf, _T}(a0, 0, 0),), nothing)
end
