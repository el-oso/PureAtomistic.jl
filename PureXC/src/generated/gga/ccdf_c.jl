# Written by gen/convert.jl from math/gga/ccdf_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:ccdf_c}) = Val(:ccdf_c)
_math_density(::Val{:ccdf_c}) = 1.0e-12
_math_external(::Val{:ccdf_c}) = ()
_math_defaults(::Val{:ccdf_c}, ::Type{Float64}) = (; c1 = -0.0468, c2 = 0.023, c3 = 0.544, c4 = 23.401, c5 = 0.479)
_math_defaults(::Val{:ccdf_c}, ::Type{Float32}) = (; c1 = -0.0468f0, c2 = 0.023f0, c3 = 0.544f0, c4 = 23.401f0, c5 = 0.479f0)
_math_defaults(::Val{:ccdf_c}, ::Type{BigFloat}) = (; c1 = big"-0.0468", c2 = big"0.023", c3 = big"0.544", c4 = big"23.401", c5 = big"0.479")
_math_constants(::Val{:ccdf_c}, ::Type{Float64}) = (; _c1 = 0.1616204596739955)
_math_constants(::Val{:ccdf_c}, ::Type{Float32}) = (; _c1 = 0.16162045f0)
_math_constants(::Val{:ccdf_c}, ::Type{BigFloat}) = (; _c1 = big"1.61620459673995481331661411019665660640147525173244087323300644679783123895464e-01")

@inline function _math_construct(::Val{:ccdf_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; c4) = _q
    _q1 = -c4
    return MathGGA{:ccdf_c, _T, _P}((; _q..., _q1), (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathGGA{:ccdf_c}, _p::MathPoint, _a, _b)
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:ccdf_c), _R)
    (; _q1, c1, c2, c3, c5) = _f.params
    n = _p.n
    sigma = _p.sigma
    _v2 = _math_through(@inline((_u1) -> (fast_inv(1 + c2 * fast_invcbrt(_u1)), _math_rpow(_u1, Val(-8), Val(3)))), n)
    _v3 = _v2[1]
    _v4 = _v2[2]
    _v6 = _math_through(@inline((_u5) -> fast_inv(1 + _math_exp(_q1 * (-c5 + _c1 * fast_sqrt(_u5))))), sigma * _v4)
    return c1 * (n * (_v3 * (1 - c3 * _v6)))
end

@inline function _math_total(_f::MathGGA{:ccdf_c}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:ccdf_c), _R)
    (; _q1, c1, c2, c3, c5) = _f.params
    n = _p.n
    sigma = _p.sigma
    _v2 = _math_through(@inline((_u1) -> (fast_inv(1 + c2 * fast_invcbrt(_u1)), _math_rpow(_u1, Val(-8), Val(3)))), n)
    _v3 = _v2[1]
    _v4 = _v2[2]
    _v6 = _math_through(@inline((_u5) -> fast_inv(1 + _math_exp(_q1 * (-c5 + _c1 * fast_sqrt(_u5))))), sigma * _v4)
    return c1 * (n * (_v3 * (1 - c3 * _v6)))
end

_math_shape(::MathGGA{:ccdf_c}) = _ReducedTotal()
kind(::MathGGA{:ccdf_c}) = :correlation
