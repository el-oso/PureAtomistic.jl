# Written by gen/convert.jl from math/gga/sogga_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:sogga_x}) = Val(:sogga_x)
_math_external(::Val{:sogga_x}) = ()
_math_defaults(::Val{:sogga_x}, ::Type{Float64}) = (; kappa = 0.552, mu = 0.12345679012345678)
_math_defaults(::Val{:sogga_x}, ::Type{Float32}) = (; kappa = 0.552f0, mu = 0.12345679f0)
_math_defaults(::Val{:sogga_x}, ::Type{BigFloat}) = (; kappa = big"0.552", mu = big"1.234567901234567901234567901234567901234567901234567901234567901234567901234566e-01")
_math_constants(::Val{:sogga_x}, ::Type{Float64}) = (; _r1_2 = 0.5)
_math_constants(::Val{:sogga_x}, ::Type{Float32}) = (; _r1_2 = 0.5f0)
_math_constants(::Val{:sogga_x}, ::Type{BigFloat}) = (; _r1_2 = big"5e-01")

@inline function _math_construct(::Val{:sogga_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _r1_2) = _math_constants(Val(:sogga_x), _R)
    (; kappa, mu) = _q
    return MathMix(XC(((_r1_2, _math_semilocal(_math_build(Val(:pbe_x), _T, _P, (; kappa = kappa, mu = mu)))), (_r1_2, _math_semilocal(_math_build(Val(:rpbe_x), _T, _P, (; kappa = kappa, mu = mu)))))), (), nothing)
end
