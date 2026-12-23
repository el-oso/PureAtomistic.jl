# Written by gen/convert.jl from math/gga/opbe_d_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:opbe_d_xc}) = Val(:opbe_d_xc)
_math_external(::Val{:opbe_d_xc}) = ()
_math_defaults(::Val{:opbe_d_xc}, ::Type{Float64}) = (;)
_math_defaults(::Val{:opbe_d_xc}, ::Type{Float32}) = (;)
_math_defaults(::Val{:opbe_d_xc}, ::Type{BigFloat}) = (;)
_math_constants(::Val{:opbe_d_xc}, ::Type{Float64}) = (; _c1 = 0.04636, _c2 = 1.201, _c3 = 0.21198)
_math_constants(::Val{:opbe_d_xc}, ::Type{Float32}) = (; _c1 = 0.04636f0, _c2 = 1.201f0, _c3 = 0.21198f0)
_math_constants(::Val{:opbe_d_xc}, ::Type{BigFloat}) = (; _c1 = big"0.04636", _c2 = big"1.2010", _c3 = big"0.21198")

@inline function _math_construct(::Val{:opbe_d_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1, _c2, _c3) = _math_constants(Val(:opbe_d_xc), _R)
    return MathMix(XC(((convert(_R, 1), _math_semilocal(_math_build(Val(:pbe_c), _T, _P, (; beta = _c1)))), (convert(_R, 1), _math_semilocal(_math_build(Val(:pbe_x), _T, _P, (; kappa = _c2, mu = _c3)))))), (), nothing)
end
