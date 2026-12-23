# Written by gen/convert.jl from math/gga/wi_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:wi_c}) = Val(:wi_c)
_math_density(::Val{:wi_c}) = 1.0e-10
_math_external(::Val{:wi_c}) = ()
_math_defaults(::Val{:wi_c}, ::Type{Float64}) = (; a = -0.00652, b = 0.0007, c = 0.21, d = 0.002, k = 0.001)
_math_defaults(::Val{:wi_c}, ::Type{Float32}) = (; a = -0.00652f0, b = 0.0007f0, c = 0.21f0, d = 0.002f0, k = 0.001f0)
_math_defaults(::Val{:wi_c}, ::Type{BigFloat}) = (; a = big"-0.00652", b = big"0.0007", c = big"0.21", d = big"0.002", k = big"0.001")
_math_file(::Val{:wi0_c}) = Val(:wi_c)
_math_density(::Val{:wi0_c}) = 1.0e-14
_math_external(::Val{:wi0_c}) = ()
_math_defaults(::Val{:wi0_c}, ::Type{Float64}) = (; a = -0.44, b = 0.0032407, c = 7.8, d = 0.0073, k = 0.000311)
_math_defaults(::Val{:wi0_c}, ::Type{Float32}) = (; a = -0.44f0, b = 0.0032407f0, c = 7.8f0, d = 0.0073f0, k = 0.000311f0)
_math_defaults(::Val{:wi0_c}, ::Type{BigFloat}) = (; a = big"-0.44", b = big"0.0032407", c = big"7.8", d = big"0.0073", k = big"0.000311")
_math_constants(::Val{:wi_c}, ::Type{Float64}) = (; _c1 = 0.6203504908994)
_math_constants(::Val{:wi_c}, ::Type{Float32}) = (; _c1 = 0.6203505f0)
_math_constants(::Val{:wi_c}, ::Type{BigFloat}) = (; _c1 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01")

@inline function _math_construct(::Val{:wi_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; k) = _q
    _q1 = -k
    return MathGGA{:wi_c, _T, _P}((; _q..., _q1), (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathGGA{:wi_c}, _p::MathPoint, _a, _b)
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:wi_c), _R)
    (; _q1, a, b, c, d) = _f.params
    n = _p.n
    sigma = _p.sigma
    _v2 = _math_through(@inline((_u1) -> (_u1 * _math_exp(_q1 * _u1), _math_rpow(_u1, Val(7), Val(4)))), sigma * _math_rpow(n, Val(-8), Val(3)))
    _v3 = _v2[1]
    _v4 = _v2[2]
    _v5 = fast_invcbrt(n)
    return n * fast_div(a + b * _v3, c + _c1 * _v5 + d * (_v4 * _v5))
end

@inline function _math_total(_f::MathGGA{:wi_c}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:wi_c), _R)
    (; _q1, a, b, c, d) = _f.params
    n = _p.n
    sigma = _p.sigma
    _v2 = _math_through(@inline((_u1) -> (_u1 * _math_exp(_q1 * _u1), _math_rpow(_u1, Val(7), Val(4)))), sigma * _math_rpow(n, Val(-8), Val(3)))
    _v3 = _v2[1]
    _v4 = _v2[2]
    _v5 = fast_invcbrt(n)
    return n * fast_div(a + b * _v3, c + _c1 * _v5 + d * (_v4 * _v5))
end

_math_shape(::MathGGA{:wi_c}) = _ReducedTotal()
kind(::MathGGA{:wi_c}) = :correlation
