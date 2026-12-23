# Written by gen/convert.jl from math/hyb/x3lyp_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:x3lyp_xc}) = Val(:x3lyp_xc)
_math_external(::Val{:x3lyp_xc}) = (:a0, :ax, :ac, :c1, :c2)
_math_defaults(::Val{:x3lyp_xc}, ::Type{Float64}) = (; a0 = 0.218, ac = 0.871, ax = 0.709, c1 = 0.765, c2 = 0.235)
_math_defaults(::Val{:x3lyp_xc}, ::Type{Float32}) = (; a0 = 0.218f0, ac = 0.871f0, ax = 0.709f0, c1 = 0.765f0, c2 = 0.235f0)
_math_defaults(::Val{:x3lyp_xc}, ::Type{BigFloat}) = (; a0 = big"0.218", ac = big"0.871", ax = big"0.709", c1 = big"0.765", c2 = big"0.235")

@inline function _math_construct(::Val{:x3lyp_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; a0, ac, ax, c1, c2) = _q
    return MathMix(XC(((1 - a0 - ax * (c1 + c2), _math_semilocal(lda_x(_T))), (ax * c1, _math_semilocal(b88_x(_T))), (ax * c2, _math_semilocal(_math_build(Val(:pw91_x), _T, _P))), (1 - ac, _math_semilocal(lda_c_vwn_rpa(_T))), (ac, _math_semilocal(lyp_c(_T))))), (AttenuatedExchange{:erf, _T}(a0, 0, 0),), nothing)
end
