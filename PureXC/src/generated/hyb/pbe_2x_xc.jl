# Written by gen/convert.jl from math/hyb/pbe_2x_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pbe_2x_xc}) = Val(:pbe_2x_xc)
_math_external(::Val{:pbe_2x_xc}) = (:a0,)
_math_defaults(::Val{:pbe_2x_xc}, ::Type{Float64}) = (; a0 = 0.56)
_math_defaults(::Val{:pbe_2x_xc}, ::Type{Float32}) = (; a0 = 0.56f0)
_math_defaults(::Val{:pbe_2x_xc}, ::Type{BigFloat}) = (; a0 = big"0.56")

@inline function _math_construct(::Val{:pbe_2x_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; a0) = _q
    return MathMix(XC(((1 - a0, _math_semilocal(pbe_x(_T))), (convert(_R, 1), _math_semilocal(pbe_c(_T))))), (AttenuatedExchange{:erf, _T}(a0, 0, 0),), nothing)
end
