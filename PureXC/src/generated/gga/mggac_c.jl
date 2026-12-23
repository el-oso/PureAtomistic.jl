# Written by gen/convert.jl from math/gga/mggac_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:mggac_c}) = Val(:mggac_c)
_math_density(::Val{:mggac_c}) = 1.0e-12
_math_external(::Val{:mggac_c}) = ()
_math_defaults(::Val{:mggac_c}, ::Type{Float64}) = (;)
_math_defaults(::Val{:mggac_c}, ::Type{Float32}) = (;)
_math_defaults(::Val{:mggac_c}, ::Type{BigFloat}) = (;)
_math_constants(::Val{:mggac_c}, ::Type{Float64}) = (; _c1 = 0.03)
_math_constants(::Val{:mggac_c}, ::Type{Float32}) = (; _c1 = 0.03f0)
_math_constants(::Val{:mggac_c}, ::Type{BigFloat}) = (; _c1 = big"0.030")

@inline function _math_construct(::Val{:mggac_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1) = _math_constants(Val(:mggac_c), _R)
    return MathMix(XC(((convert(_R, 1), _math_semilocal(_math_build(Val(:pbe_c), _T, _P, (; beta = _c1)))),)), (), nothing)
end
