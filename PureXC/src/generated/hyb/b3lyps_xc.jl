# Written by gen/convert.jl from math/hyb/b3lyps_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:b3lyps_xc}) = Val(:b3lyps_xc)
_math_external(::Val{:b3lyps_xc}) = (:a0, :ax, :ac)
_math_defaults(::Val{:b3lyps_xc}, ::Type{Float64}) = (; a0 = 0.15, ac = 0.81, ax = 0.72)
_math_defaults(::Val{:b3lyps_xc}, ::Type{Float32}) = (; a0 = 0.15f0, ac = 0.81f0, ax = 0.72f0)
_math_defaults(::Val{:b3lyps_xc}, ::Type{BigFloat}) = (; a0 = big"0.15", ac = big"0.81", ax = big"0.72")

@inline function _math_construct(::Val{:b3lyps_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; a0, ac, ax) = _q
    return MathMix(XC(((1 - a0 - ax, _math_semilocal(lda_x(_T))), (ax, _math_semilocal(b88_x(_T))), (1 - ac, _math_semilocal(lda_c_vwn_rpa(_T))), (ac, _math_semilocal(lyp_c(_T))))), (AttenuatedExchange{:erf, _T}(a0, 0, 0),), nothing)
end
