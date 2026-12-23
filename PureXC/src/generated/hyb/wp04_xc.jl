# Written by gen/convert.jl from math/hyb/wp04_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:wp04_xc}) = Val(:wp04_xc)
_math_external(::Val{:wp04_xc}) = ()
_math_defaults(::Val{:wp04_xc}, ::Type{Float64}) = (; p1 = 0.1189, p2 = 0.9614, p3 = 0.9999, p4 = 0.0001, p5 = 0.9999)
_math_defaults(::Val{:wp04_xc}, ::Type{Float32}) = (; p1 = 0.1189f0, p2 = 0.9614f0, p3 = 0.9999f0, p4 = 0.0001f0, p5 = 0.9999f0)
_math_defaults(::Val{:wp04_xc}, ::Type{BigFloat}) = (; p1 = big"0.1189", p2 = big"0.9614", p3 = big"0.9999", p4 = big"0.0001", p5 = big"0.9999")

@inline function _math_construct(::Val{:wp04_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; p1, p2, p3, p4, p5) = _q
    return MathMix(XC(((p3 - p2, _math_semilocal(lda_x(_T))), (p2, _math_semilocal(b88_x(_T))), (p5 - p4, _math_semilocal(lda_c_vwn_rpa(_T))), (p4, _math_semilocal(lyp_c(_T))))), (AttenuatedExchange{:erf, _T}(p1, 0, 0),), nothing)
end
