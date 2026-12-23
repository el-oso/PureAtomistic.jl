# Written by gen/convert.jl from math/hyb/lda0_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lda0_xc}) = Val(:lda0_xc)
_math_external(::Val{:lda0_xc}) = ()
_math_defaults(::Val{:lda0_xc}, ::Type{Float64}) = (; a0 = 0.25)
_math_defaults(::Val{:lda0_xc}, ::Type{Float32}) = (; a0 = 0.25f0)
_math_defaults(::Val{:lda0_xc}, ::Type{BigFloat}) = (; a0 = big"0.25")

@inline function _math_construct(::Val{:lda0_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; a0) = _q
    return MathMix(XC(((1 - a0, _math_semilocal(lda_x(_T))), (1 - a0, _math_semilocal(lda_c_pw_mod(_T))))), (AttenuatedExchange{:erf, _T}(a0, 0, 0),), nothing)
end
