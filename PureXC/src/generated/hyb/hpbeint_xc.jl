# Written by gen/convert.jl from math/hyb/hpbeint_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:hpbeint_xc}) = Val(:hpbeint_xc)
_math_density(::Val{:hpbeint_xc}) = 1.0e-12
_math_external(::Val{:hpbeint_xc}) = (:a0,)
_math_defaults(::Val{:hpbeint_xc}, ::Type{Float64}) = (; a0 = 0.16666666666666666)
_math_defaults(::Val{:hpbeint_xc}, ::Type{Float32}) = (; a0 = 0.16666667f0)
_math_defaults(::Val{:hpbeint_xc}, ::Type{BigFloat}) = (; a0 = big"1.666666666666666666666666666666666666666666666666666666666666666666666666666674e-01")

@inline function _math_construct(::Val{:hpbeint_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; a0) = _q
    return MathMix(XC(((1 - a0, _math_semilocal(_math_build(Val(:pbeint_x), _T, _P))), (convert(_R, 1), _math_semilocal(_math_build(Val(:pbeint_c), _T, _P))))), (AttenuatedExchange{:erf, _T}(a0, 0, 0),), nothing)
end
