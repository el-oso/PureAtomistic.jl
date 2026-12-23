# Written by gen/convert.jl from math/gga/kt2_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:kt2_xc}) = Val(:kt2_xc)
_math_external(::Val{:kt2_xc}) = ()
_math_defaults(::Val{:kt2_xc}, ::Type{Float64}) = (; alpha = 1.07173, beta = 0.576727)
_math_defaults(::Val{:kt2_xc}, ::Type{Float32}) = (; alpha = 1.07173f0, beta = 0.576727f0)
_math_defaults(::Val{:kt2_xc}, ::Type{BigFloat}) = (; alpha = big"1.07173", beta = big"0.576727")

@inline function _math_construct(::Val{:kt2_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; alpha, beta) = _q
    return MathMix(XC(((alpha - 1, _math_semilocal(lda_x(_T))), (convert(_R, 1), _math_semilocal(_math_build(Val(:kt1_x), _T, _P))), (beta, _math_semilocal(lda_c_vwn(_T))))), (), nothing)
end
