# Written by gen/convert.jl from math/lda/gk72_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:gk72_c}) = Val(:gk72_c)
_math_external(::Val{:gk72_c}) = ()
_math_defaults(::Val{:gk72_c}, ::Type{Float64}) = (; a1 = 0.0311, a2 = -0.048, a3 = 0.009, a4 = -0.01, b1 = -0.06156, b2 = 0.01898, c1 = -0.438, c2 = 1.325, c3 = -1.47, c4 = -0.4, r1 = 0.7, r2 = 10.0)
_math_defaults(::Val{:gk72_c}, ::Type{Float32}) = (; a1 = 0.0311f0, a2 = -0.048f0, a3 = 0.009f0, a4 = -0.01f0, b1 = -0.06156f0, b2 = 0.01898f0, c1 = -0.438f0, c2 = 1.325f0, c3 = -1.47f0, c4 = -0.4f0, r1 = 0.7f0, r2 = 10.0f0)
_math_defaults(::Val{:gk72_c}, ::Type{BigFloat}) = (; a1 = big"0.0311", a2 = big"-0.048", a3 = big"0.009", a4 = big"-0.01", b1 = big"-0.06156", b2 = big"0.01898", c1 = big"-0.438", c2 = big"1.325", c3 = big"-1.47", c4 = big"-0.4", r1 = big"0.7", r2 = big"10.0")
_math_constants(::Val{:gk72_c}, ::Type{Float64}) = (; _c1 = 0.6203504908994, _c2 = 0.4886025119029199, _c3 = 0.38483473155912656, _c4 = 0.3031048081136563)
_math_constants(::Val{:gk72_c}, ::Type{Float32}) = (; _c1 = 0.6203505f0, _c2 = 0.48860252f0, _c3 = 0.38483474f0, _c4 = 0.30310482f0)
_math_constants(::Val{:gk72_c}, ::Type{BigFloat}) = (; _c1 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01", _c2 = big"4.886025119029199215863846228383470045758856081942277021382431574458410003616367e-01", _c3 = big"3.848347315591265829009327763367651103887188962429795909707867343141382089439326e-01", _c4 = big"3.031048081136563131363914523625529531335691294173494297257294379774390612249672e-01")

@inline function _math_construct(::Val{:gk72_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1, _c2, _c3, _c4) = _math_constants(Val(:gk72_c), _R)
    (; a3, a4, c1, c2, c3, c4) = _q
    _q1 = _c1 * a3
    _q2 = _c1 * a4
    _q3 = c1 / _c1
    _q4 = c2 / _c2
    _q5 = c3 / _c3
    _q6 = c4 / _c4
    return MathLDA{:gk72_c, _T, _P}((; _q..., _q1, _q2, _q3, _q4, _q5, _q6), (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:gk72_c}, _p::MathPoint, _a, _b)
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:gk72_c), _R)
    (; _q1, _q2, _q3, _q4, _q5, _q6, a1, a2, b1, b2, r1, r2) = _f.params
    _n = _p.n
    _v5 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_invcbrt(_u1)
                local _v3 = _c1 * _v2
                local _v4 = fast_log(_v3)
                local high = a2 + a1 * _v4 + _q1 * (_v2 * _v4) + _q2 * _v2
                local middle = b1 + b2 * _v4
                local low = _q3 * fast_cbrt(_u1) + _q4 * fast_sqrt(_u1) + _q5 * _math_rpow(_u1, Val(2), Val(3)) + _q6 * _math_rpow(_u1, Val(5), Val(6))
                return _u1 * _math_select(_math_lt(_v3, r1), high, _math_select(_math_lt(_v3, r2), middle, low))
            end
        ), _n
    )
    return _v5
end

@inline function _math_total(_f::MathLDA{:gk72_c}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:gk72_c), _R)
    (; _q1, _q2, _q3, _q4, _q5, _q6, a1, a2, b1, b2, r1, r2) = _f.params
    _n = _p.n
    _v5 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_invcbrt(_u1)
                local _v3 = _c1 * _v2
                local _v4 = fast_log(_v3)
                local high = a2 + a1 * _v4 + _q1 * (_v2 * _v4) + _q2 * _v2
                local middle = b1 + b2 * _v4
                local low = _q3 * fast_cbrt(_u1) + _q4 * fast_sqrt(_u1) + _q5 * _math_rpow(_u1, Val(2), Val(3)) + _q6 * _math_rpow(_u1, Val(5), Val(6))
                return _u1 * _math_select(_math_lt(_v3, r1), high, _math_select(_math_lt(_v3, r2), middle, low))
            end
        ), _n
    )
    return _v5
end

_math_shape(::MathLDA{:gk72_c}) = _DensityTotal()
kind(::MathLDA{:gk72_c}) = :correlation
