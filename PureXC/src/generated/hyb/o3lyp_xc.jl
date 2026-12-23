# Written by gen/convert.jl from math/hyb/o3lyp_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:o3lyp_xc}) = Val(:o3lyp_xc)
_math_external(::Val{:o3lyp_xc}) = (:a0, :b, :c, :ac)
_math_defaults(::Val{:o3lyp_xc}, ::Type{Float64}) = (; a0 = 0.1161, a1 = 1.05151, ac = 0.81, b = 0.9262, c = 0.8133)
_math_defaults(::Val{:o3lyp_xc}, ::Type{Float32}) = (; a0 = 0.1161f0, a1 = 1.05151f0, ac = 0.81f0, b = 0.9262f0, c = 0.8133f0)
_math_defaults(::Val{:o3lyp_xc}, ::Type{BigFloat}) = (; a0 = big"0.1161", a1 = big"1.05151", ac = big"0.81", b = big"0.9262", c = big"0.8133")

@inline function _math_construct(::Val{:o3lyp_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; a0, a1, ac, b, c) = _q
    return MathMix(XC(((b - a1 * c, _math_semilocal(lda_x(_T))), (c, _math_semilocal(_math_build(Val(:optx_x), _T, _P))), (1 - ac, _math_semilocal(lda_c_vwn(_T))), (ac, _math_semilocal(lyp_c(_T))))), (AttenuatedExchange{:erf, _T}(a0, 0, 0),), nothing)
end
