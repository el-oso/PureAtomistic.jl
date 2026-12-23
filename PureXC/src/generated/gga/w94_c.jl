# Written by gen/convert.jl from math/gga/w94_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:w94_c}) = Val(:w94_c)
_math_density(::Val{:w94_c}) = 1.0e-14
_math_external(::Val{:w94_c}) = ()
_math_defaults(::Val{:w94_c}, ::Type{Float64}) = (; a = -1.0, b = 11.8, c = 0.15067, d = 0.01102)
_math_defaults(::Val{:w94_c}, ::Type{Float32}) = (; a = -1.0f0, b = 11.8f0, c = 0.15067f0, d = 0.01102f0)
_math_defaults(::Val{:w94_c}, ::Type{BigFloat}) = (; a = big"-1.0", b = big"11.8", c = big"0.150670", d = big"0.01102")
_math_constants(::Val{:w94_c}, ::Type{Float64}) = (; _r1_2 = 0.5, _r5_3 = 1.6666666666666667, _c1 = 0.6203504908994)
_math_constants(::Val{:w94_c}, ::Type{Float32}) = (; _r1_2 = 0.5f0, _r5_3 = 1.6666666f0, _c1 = 0.6203505f0)
_math_constants(::Val{:w94_c}, ::Type{BigFloat}) = (; _r1_2 = big"5e-01", _r5_3 = big"1.666666666666666666666666666666666666666666666666666666666666666666666666666661e+00", _c1 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01")

@inline function _math_construct(::Val{:w94_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathGGA{:w94_c, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathGGA{:w94_c}, _p::MathPoint, _a, _b)
    _R = _math_type(_p.n)
    (; _c1, _r1_2, _r5_3) = _math_constants(Val(:w94_c), _R)
    (; a, b, c, d) = _f.params
    n = _p.n
    n_a = _p.a.n
    n_b = _p.b.n
    sigma = _p.sigma
    zeta = _p.z.zeta
    _v1 = _math_abs(zeta)
    _v3 = _math_through(
        @inline(
            function (_u2)
                local m = _math_min(2 * _u2, _r1_2)
                return _math_expm1(_r5_3 * _math_log1p(-m))
            end
        ), fast_div(_math_min(n_a, n_b), n)
    )
    pol = _math_select(_math_lt(_v1, _r1_2), 1 - _math_rpow0(_v1, Val(5), Val(3)), -_v3)
    _v4 = sigma * _math_rpow(n, Val(-8), Val(3))
    _v5 = fast_invcbrt(n)
    _v6 = a * (n * fast_div(fast_sqrt(pol), b + c * _math_rpow(_v4, Val(51), Val(32)) + d * (_v4 * _v5) + _c1 * _v5))
    return _v6
end

@inline function _math_total(_f::MathGGA{:w94_c}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:w94_c), _R)
    (; a, b, c, d) = _f.params
    n = _p.n
    sigma = _p.sigma
    _v1 = sigma * _math_rpow(n, Val(-8), Val(3))
    _v2 = fast_invcbrt(n)
    return a * (n * fast_inv(b + c * _math_rpow(_v1, Val(51), Val(32)) + d * (_v1 * _v2) + _c1 * _v2))
end

_math_shape(::MathGGA{:w94_c}) = _ReducedTotal()
kind(::MathGGA{:w94_c}) = :correlation
