# Written by gen/convert.jl from math/hyb/pbe38_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pbe38_xc}) = Val(:pbe38_xc)
_math_external(::Val{:pbe38_xc}) = (:a0,)
_math_defaults(::Val{:pbe38_xc}, ::Type{Float64}) = (; a0 = 0.375)
_math_defaults(::Val{:pbe38_xc}, ::Type{Float32}) = (; a0 = 0.375f0)
_math_defaults(::Val{:pbe38_xc}, ::Type{BigFloat}) = (; a0 = big"3.75e-01")

@inline function _math_construct(::Val{:pbe38_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; a0) = _q
    return MathMix(XC(((1 - a0, _math_semilocal(pbe_x(_T))), (convert(_R, 1), _math_semilocal(pbe_c(_T))))), (AttenuatedExchange{:erf, _T}(a0, 0, 0),), nothing)
end
