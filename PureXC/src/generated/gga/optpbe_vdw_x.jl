# Written by gen/convert.jl from math/gga/optpbe_vdw_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:optpbe_vdw_x}) = Val(:optpbe_vdw_x)
_math_external(::Val{:optpbe_vdw_x}) = ()
_math_defaults(::Val{:optpbe_vdw_x}, ::Type{Float64}) = (; kappa = 1.04804, mu = 0.175519, w = 0.054732)
_math_defaults(::Val{:optpbe_vdw_x}, ::Type{Float32}) = (; kappa = 1.04804f0, mu = 0.175519f0, w = 0.054732f0)
_math_defaults(::Val{:optpbe_vdw_x}, ::Type{BigFloat}) = (; kappa = big"1.04804", mu = big"0.175519", w = big"0.054732")

@inline function _math_construct(::Val{:optpbe_vdw_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; kappa, mu, w) = _q
    return MathMix(XC(((w, _math_semilocal(_math_build(Val(:rpbe_x), _T, _P, (; kappa = kappa, mu = mu)))), (1 - w, _math_semilocal(_math_build(Val(:pbe_x), _T, _P, (; kappa = kappa, mu = mu)))))), (), nothing)
end
