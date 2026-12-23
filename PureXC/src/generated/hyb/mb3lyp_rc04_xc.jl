# Written by gen/convert.jl from math/hyb/mb3lyp_rc04_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:mb3lyp_rc04_xc}) = Val(:mb3lyp_rc04_xc)
_math_external(::Val{:mb3lyp_rc04_xc}) = (:a0, :ax, :ac, :d)
_math_defaults(::Val{:mb3lyp_rc04_xc}, ::Type{Float64}) = (; a0 = 0.2, ac = 0.81, ax = 0.72, d = 0.57)
_math_defaults(::Val{:mb3lyp_rc04_xc}, ::Type{Float32}) = (; a0 = 0.2f0, ac = 0.81f0, ax = 0.72f0, d = 0.57f0)
_math_defaults(::Val{:mb3lyp_rc04_xc}, ::Type{BigFloat}) = (; a0 = big"0.20", ac = big"0.81", ax = big"0.72", d = big"0.57")

@inline function _math_construct(::Val{:mb3lyp_rc04_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; a0, ac, ax, d) = _q
    return MathMix(XC(((1 - a0 - ax, _math_semilocal(lda_x(_T))), (ax, _math_semilocal(b88_x(_T))), (1 - d * ac, _math_semilocal(_math_build(Val(:rc04_c), _T, _P))), (ac, _math_semilocal(lyp_c(_T))))), (AttenuatedExchange{:erf, _T}(a0, 0, 0),), nothing)
end
