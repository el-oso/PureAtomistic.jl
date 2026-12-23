# Written by gen/convert.jl from math/hyb/lcy_pbe_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lcy_pbe_xc}) = Val(:lcy_pbe_xc)
_math_external(::Val{:lcy_pbe_xc}) = ()
_math_defaults(::Val{:lcy_pbe_xc}, ::Type{Float64}) = (; omega = 0.75)
_math_defaults(::Val{:lcy_pbe_xc}, ::Type{Float32}) = (; omega = 0.75f0)
_math_defaults(::Val{:lcy_pbe_xc}, ::Type{BigFloat}) = (; omega = big"0.75")

@inline function _math_construct(::Val{:lcy_pbe_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; omega) = _q
    return MathMix(XC(((convert(_R, 1), _math_semilocal(pbe_c(_T))), (convert(_R, 1), _math_semilocal(_math_build(Val(:sfat_pbe_x), _T, _P, (; omega = omega)))))), (AttenuatedExchange{:yukawa, _T}(1, -1, omega),), nothing)
end
