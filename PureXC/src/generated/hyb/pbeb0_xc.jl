# Written by gen/convert.jl from math/hyb/pbeb0_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pbeb0_xc}) = Val(:pbeb0_xc)
_math_external(::Val{:pbeb0_xc}) = (:a0,)
_math_defaults(::Val{:pbeb0_xc}, ::Type{Float64}) = (; a0 = 0.25, beta = 0.050044)
_math_defaults(::Val{:pbeb0_xc}, ::Type{Float32}) = (; a0 = 0.25f0, beta = 0.050044f0)
_math_defaults(::Val{:pbeb0_xc}, ::Type{BigFloat}) = (; a0 = big"0.25", beta = big"0.050044")

@inline function _math_construct(::Val{:pbeb0_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; a0, beta) = _q
    return MathMix(XC(((1 - a0, _math_semilocal(pbe_x(_T))), (convert(_R, 1), _math_semilocal(_math_build(Val(:pbe_c), _T, _P, (; beta = beta)))))), (AttenuatedExchange{:erf, _T}(a0, 0, 0),), nothing)
end
