# Written by gen/convert.jl from math/hyb/cap0_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:cap0_xc}) = Val(:cap0_xc)
_math_external(::Val{:cap0_xc}) = ()
_math_defaults(::Val{:cap0_xc}, ::Type{Float64}) = (; a0 = 0.25, beta = 0.06672455060314922)
_math_defaults(::Val{:cap0_xc}, ::Type{Float32}) = (; a0 = 0.25f0, beta = 0.06672455f0)
_math_defaults(::Val{:cap0_xc}, ::Type{BigFloat}) = (; a0 = big"0.25", beta = big"0.06672455060314922")
_math_constants(::Val{:cap0_xc}, ::Type{Float64}) = (; _r3_4 = 0.75)
_math_constants(::Val{:cap0_xc}, ::Type{Float32}) = (; _r3_4 = 0.75f0)
_math_constants(::Val{:cap0_xc}, ::Type{BigFloat}) = (; _r3_4 = big"7.5e-01")

@inline function _math_construct(::Val{:cap0_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _r3_4) = _math_constants(Val(:cap0_xc), _R)
    (; a0, beta) = _q
    return MathMix(XC(((1 - a0, _math_semilocal(_math_build(Val(:cap_x), _T, _P))), (convert(_R, 1), _math_semilocal(_math_build(Val(:pbe_c), _T, _P, (; beta = _r3_4 * beta)))))), (AttenuatedExchange{:erf, _T}(a0, 0, 0),), nothing)
end
