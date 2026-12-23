# Written by gen/convert.jl from math/gga/wl_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:wl_c}) = Val(:wl_c)
_math_density(::Val{:wl_c}) = 1.0e-12
_math_external(::Val{:wl_c}) = ()
_math_defaults(::Val{:wl_c}, ::Type{Float64}) = (; a = -0.7486, b = 0.06001, c = 3.60073, d = 0.9)
_math_defaults(::Val{:wl_c}, ::Type{Float32}) = (; a = -0.7486f0, b = 0.06001f0, c = 3.60073f0, d = 0.9f0)
_math_defaults(::Val{:wl_c}, ::Type{BigFloat}) = (; a = big"-0.74860", b = big"0.06001", c = big"3.60073", d = big"0.90000")
_math_constants(::Val{:wl_c}, ::Type{Float64}) = (; _c1 = 0.6203504908994, _c2 = 1.2599210498948732)
_math_constants(::Val{:wl_c}, ::Type{Float32}) = (; _c1 = 0.6203505f0, _c2 = 1.2599211f0)
_math_constants(::Val{:wl_c}, ::Type{BigFloat}) = (; _c1 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01", _c2 = big"1.259921049894873164767210607278228350570251464701507980081975112155299676513956e+00")

@inline function _math_construct(::Val{:wl_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathGGA{:wl_c, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathGGA{:wl_c}, _p::MathPoint, _a, _b)
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:wl_c), _R)
    (; a, b, c, d) = _f.params
    _z = _p.z
    n = _p.n
    n_a = _p.a.n
    n_b = _p.b.n
    sigma = _p.sigma
    sigma_a = _p.a.sigma
    sigma_b = _p.b.sigma
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _u1_up = _u1.up
                local _u1_um = _u1.um
                return fast_sqrt(_u1_up * _u1_um)
            end
        ), _z
    )
    _v3 = c + d * (fast_sqrt(sigma_a * _math_rpow(n_a, Val(-8), Val(3))) + fast_sqrt(sigma_b * _math_rpow(n_b, Val(-8), Val(3)))) + _c1 * fast_invcbrt(n)
    return n * fast_div(_v2 * (a + b * fast_sqrt(sigma * _math_rpow(n, Val(-8), Val(3)))), _v3)
end

@inline function _math_total(_f::MathGGA{:wl_c}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _c1, _c2) = _math_constants(Val(:wl_c), _R)
    (; a, b, c, d) = _f.params
    n = _p.n
    sigma = _p.sigma
    _v1 = fast_sqrt(sigma * _math_rpow(n, Val(-8), Val(3)))
    _v2 = _c2 * _v1
    return n * fast_div(a + b * _v1, c + d * (_v2 + _v2) + _c1 * fast_invcbrt(n))
end

_math_shape(::MathGGA{:wl_c}) = _JointTotal()
kind(::MathGGA{:wl_c}) = :correlation
