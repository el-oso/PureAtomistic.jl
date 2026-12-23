# Written by gen/convert.jl from math/hyb/pbe_sol0_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pbe_sol0_xc}) = Val(:pbe_sol0_xc)
_math_external(::Val{:pbe_sol0_xc}) = (:a0,)
_math_defaults(::Val{:pbe_sol0_xc}, ::Type{Float64}) = (; a0 = 0.25)
_math_defaults(::Val{:pbe_sol0_xc}, ::Type{Float32}) = (; a0 = 0.25f0)
_math_defaults(::Val{:pbe_sol0_xc}, ::Type{BigFloat}) = (; a0 = big"0.25")

@inline function _math_construct(::Val{:pbe_sol0_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; a0) = _q
    return MathMix(XC(((1 - a0, _math_semilocal(_math_build(Val(:pbe_sol_x), _T, _P))), (convert(_R, 1), _math_semilocal(_math_build(Val(:pbe_sol_c), _T, _P))))), (AttenuatedExchange{:erf, _T}(a0, 0, 0),), nothing)
end
