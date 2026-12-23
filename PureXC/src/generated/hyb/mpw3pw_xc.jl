# Written by gen/convert.jl from math/hyb/mpw3pw_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:mpw3pw_xc}) = Val(:mpw3pw_xc)
_math_external(::Val{:mpw3pw_xc}) = (:a0, :ax, :ac)
_math_defaults(::Val{:mpw3pw_xc}, ::Type{Float64}) = (; a0 = 0.2, ac = 0.81, ax = 0.72)
_math_defaults(::Val{:mpw3pw_xc}, ::Type{Float32}) = (; a0 = 0.2f0, ac = 0.81f0, ax = 0.72f0)
_math_defaults(::Val{:mpw3pw_xc}, ::Type{BigFloat}) = (; a0 = big"0.20", ac = big"0.81", ax = big"0.72")

@inline function _math_construct(::Val{:mpw3pw_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; a0, ac, ax) = _q
    return MathMix(XC(((1 - a0 - ax, _math_semilocal(lda_x(_T))), (ax, _math_semilocal(mpw91_x(_T))), (1 - ac, _math_semilocal(lda_c_vwn_rpa(_T))), (ac, _math_semilocal(_math_build(Val(:pw91_c), _T, _P))))), (AttenuatedExchange{:erf, _T}(a0, 0, 0),), nothing)
end
