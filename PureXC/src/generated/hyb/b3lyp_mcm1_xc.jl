# Written by gen/convert.jl from math/hyb/b3lyp_mcm1_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:b3lyp_mcm1_xc}) = Val(:b3lyp_mcm1_xc)
_math_external(::Val{:b3lyp_mcm1_xc}) = (:p1, :p2, :p3, :p4, :p5, :p6)
_math_defaults(::Val{:b3lyp_mcm1_xc}, ::Type{Float64}) = (; p1 = 1.0, p2 = 0.1986, p3 = 0.6709, p4 = 0.8029, p5 = 1.1383, p6 = 0.9604)
_math_defaults(::Val{:b3lyp_mcm1_xc}, ::Type{Float32}) = (; p1 = 1.0f0, p2 = 0.1986f0, p3 = 0.6709f0, p4 = 0.8029f0, p5 = 1.1383f0, p6 = 0.9604f0)
_math_defaults(::Val{:b3lyp_mcm1_xc}, ::Type{BigFloat}) = (; p1 = big"1.0000", p2 = big"0.1986", p3 = big"0.6709", p4 = big"0.8029", p5 = big"1.1383", p6 = big"0.9604")

@inline function _math_construct(::Val{:b3lyp_mcm1_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; p1, p2, p3, p4, p5, p6) = _q
    return MathMix(XC(((p1 * (p4 - p3), _math_semilocal(lda_x(_T))), (p1 * p3, _math_semilocal(b88_x(_T))), (p6 - p5, _math_semilocal(lda_c_vwn_rpa(_T))), (p5, _math_semilocal(lyp_c(_T))))), (AttenuatedExchange{:erf, _T}(p2, 0, 0),), nothing)
end
