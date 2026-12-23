# Written by gen/convert.jl from math/hyb/hapbe_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:hapbe_xc}) = Val(:hapbe_xc)
_math_external(::Val{:hapbe_xc}) = ()
_math_defaults(::Val{:hapbe_xc}, ::Type{Float64}) = (; a0 = 0.2)
_math_defaults(::Val{:hapbe_xc}, ::Type{Float32}) = (; a0 = 0.2f0)
_math_defaults(::Val{:hapbe_xc}, ::Type{BigFloat}) = (; a0 = big"0.20")

@inline function _math_construct(::Val{:hapbe_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; a0) = _q
    return MathMix(XC(((1 - a0, _math_semilocal(_math_build(Val(:apbe_x), _T, _P))), (1 - a0, _math_semilocal(_math_build(Val(:apbe_c), _T, _P))), (a0, _math_semilocal(_math_build(Val(:zvpbeloc_c), _T, _P))))), (AttenuatedExchange{:erf, _T}(a0, 0, 0),), nothing)
end
