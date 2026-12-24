# Written by gen/convert.jl from math/lda/rel_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:rel_x}) = Val(:rel_x)
_math_external(::Val{:rel_x}) = ()
_math_defaults(::Val{:rel_x}, ::Type{Float64}) = (; c = 137.0359996287515)
_math_defaults(::Val{:rel_x}, ::Type{Float32}) = (; c = 137.036f0)
_math_defaults(::Val{:rel_x}, ::Type{BigFloat}) = (; c = big"137.0359996287515")
_math_constants(::Val{:rel_x}, ::Type{Float64}) = (; _r1_20 = 0.05, _r3_2 = 1.5, _c1 = 0.9305257363491001, _c2 = -0.7385587663820224, _c3 = 1.919158292677513, _c4 = 0.6203504908994)
_math_constants(::Val{:rel_x}, ::Type{Float32}) = (; _r1_20 = 0.05f0, _r3_2 = 1.5f0, _c1 = 0.9305257f0, _c2 = -0.73855877f0, _c3 = 1.9191583f0, _c4 = 0.6203505f0)
_math_constants(::Val{:rel_x}, ::Type{BigFloat}) = (; _r1_20 = big"5.000000000000000000000000000000000000000000000000000000000000000000000000000011e-02", _r3_2 = big"1.5e+00", _c1 = big"9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c2 = big"-7.385587663820224058842300326808362677823201206890110370619757606833499566113948e-01", _c3 = big"1.919158292677513006624820326246695499742476867684155683930330870731932779954132e+00", _c4 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01")

@inline function _math_construct(::Val{:rel_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c3, _c4) = _math_constants(Val(:rel_x), _R)
    (; c) = _q
    _q1 = _c3 / (_c4 * c)
    _q2 = 2 * _q1 / 3
    _q3 = _q1^3 / 5
    _q4 = 3 * _q1^5 / 28
    _q5 = 5 * _q1^7 / 72
    _q6 = 35 * _q1^9 / 704
    _q7 = 63 * _q1^11 / 1664
    _q8 = 77 * _q1^13 / 2560
    _q9 = 429 * _q1^15 / 17408
    return MathLDA{:rel_x, _T, _P}((; _q..., _q1, _q2, _q3, _q4, _q5, _q6, _q7, _q8, _q9), (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:rel_x}, _p::MathPoint, _a, _b)
    _R = _math_type(_p.n)
    (; _c1, _r1_20, _r3_2) = _math_constants(Val(:rel_x), _R)
    (; _q1, _q2, _q3, _q4, _q5, _q6, _q7, _q8, _q9) = _f.params
    n = _p.n
    n_a = _p.a.n
    n_b = _p.b.n
    _v5 = _math_through(
        @inline(
            function (_u1)
                local _bF_ = fast_cbrt(_u1)
                local bF = _q1 * _bF_
                local _v2 = _q2 * _bF_ - _q3 * _u1 + _q4 * _math_rpow(_u1, Val(5), Val(3)) - _q5 * _math_rpow(_u1, Val(7), Val(3)) + _q6 * _u1^3
                local _v3 = _math_max(bF, _r1_20)
                local _v4 = _v3^2
                local B = _math_select(_math_lt(bF, _r1_20), _v2 - _q7 * _math_rpow(_u1, Val(11), Val(3)) + _q8 * _math_rpow(_u1, Val(13), Val(3)) - _q9 * _math_ipow(_u1, Val(5)), fast_div(fast_sqrt(1 + _v4), _v3) - fast_div(fast_asinh(_v3), _v4))
                return B^2
            end
        ), n
    )
    R = 1 - _r3_2 * _v5
    return (-_c1 * _math_rpow(n_a, Val(4), Val(3)) - _c1 * _math_rpow(n_b, Val(4), Val(3))) * R
end

@inline function _math_total(_f::MathLDA{:rel_x}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _c2, _r1_20, _r3_2) = _math_constants(Val(:rel_x), _R)
    (; _q1, _q2, _q3, _q4, _q5, _q6, _q7, _q8, _q9) = _f.params
    n = _p.n
    _v5 = _math_through(
        @inline(
            function (_u1)
                local _bF_ = fast_cbrt(_u1)
                local bF = _q1 * _bF_
                local _v2 = _q2 * _bF_ - _q3 * _u1 + _q4 * _math_rpow(_u1, Val(5), Val(3)) - _q5 * _math_rpow(_u1, Val(7), Val(3)) + _q6 * _u1^3
                local _v3 = _math_max(bF, _r1_20)
                local _v4 = _v3^2
                local B = _math_select(_math_lt(bF, _r1_20), _v2 - _q7 * _math_rpow(_u1, Val(11), Val(3)) + _q8 * _math_rpow(_u1, Val(13), Val(3)) - _q9 * _math_ipow(_u1, Val(5)), fast_div(fast_sqrt(1 + _v4), _v3) - fast_div(fast_asinh(_v3), _v4))
                local R = 1 - _r3_2 * B^2
                return _math_rpow(_u1, Val(4), Val(3)) * R
            end
        ), n
    )
    return _c2 * _v5
end

_math_shape(::MathLDA{:rel_x}) = _JointTotal()
kind(::MathLDA{:rel_x}) = :exchange
