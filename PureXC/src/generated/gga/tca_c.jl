# Written by gen/convert.jl from math/gga/tca_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:tca_c}) = Val(:tca_c)
_math_density(::Val{:tca_c}) = 1.0e-14
_math_external(::Val{:tca_c}) = ()
_math_defaults(::Val{:tca_c}, ::Type{Float64}) = (; al = 2.3, sig = 1.43)
_math_defaults(::Val{:tca_c}, ::Type{Float32}) = (; al = 2.3f0, sig = 1.43f0)
_math_defaults(::Val{:tca_c}, ::Type{BigFloat}) = (; al = big"2.30", sig = big"1.43")
_math_constants(::Val{:tca_c}, ::Type{Float64}) = (; _c1 = 0.1616204596739955)
_math_constants(::Val{:tca_c}, ::Type{Float32}) = (; _c1 = 0.16162045f0)
_math_constants(::Val{:tca_c}, ::Type{BigFloat}) = (; _c1 = big"1.61620459673995481331661411019665660640147525173244087323300644679783123895464e-01")

@inline function _math_construct(::Val{:tca_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathGGA{:tca_c, _T, _P}(_q, (; rc04_c = _math_build(Val(:rc04_c), _P, _P)), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathGGA{:tca_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:tca_c), _R)
    (; al, sig) = _f.params
    n = _p.n
    sigma = _p.sigma
    _v2 = _math_through(@inline((_u1) -> _math_pow(_c1 * fast_sqrt(_u1), al)), sigma * _math_rpow(n, Val(-8), Val(3)))
    return n * fast_div(_component_per_particle(_c.rc04_c, _p), 1 + sig * _v2)
end

@inline function _math_total(_f::MathGGA{:tca_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:tca_c), _R)
    (; al, sig) = _f.params
    n = _p.n
    sigma = _p.sigma
    _v2 = _math_through(@inline((_u1) -> _math_pow(_c1 * fast_sqrt(_u1), al)), sigma * _math_rpow(n, Val(-8), Val(3)))
    return n * fast_div(_component_per_particle(_c.rc04_c, _p), 1 + sig * _v2)
end

_math_shape(::MathGGA{:tca_c}) = _ReducedTotal()
kind(::MathGGA{:tca_c}) = :correlation
