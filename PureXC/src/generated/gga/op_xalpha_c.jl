# Written by gen/convert.jl from math/gga/op_xalpha_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:op_xalpha_c}) = Val(:op_xalpha_c)
_math_density(::Val{:op_xalpha_c}) = 1.0e-14
_math_external(::Val{:op_xalpha_c}) = ()
_math_defaults(::Val{:op_xalpha_c}, ::Type{Float64}) = (; a1 = 1.5214, a2 = 0.5764, b1 = 1.1284, b2 = 0.3183, qab = 2.5654)
_math_defaults(::Val{:op_xalpha_c}, ::Type{Float32}) = (; a1 = 1.5214f0, a2 = 0.5764f0, b1 = 1.1284f0, b2 = 0.3183f0, qab = 2.5654f0)
_math_defaults(::Val{:op_xalpha_c}, ::Type{BigFloat}) = (; a1 = big"1.5214", a2 = big"0.5764", b1 = big"1.1284", b2 = big"0.3183", qab = big"2.5654")
_math_constants(::Val{:op_xalpha_c}, ::Type{Float64}) = (; _c1 = 0.5373306513388232, _rm1_4 = -0.25)
_math_constants(::Val{:op_xalpha_c}, ::Type{Float32}) = (; _c1 = 0.5373306f0, _rm1_4 = -0.25f0)
_math_constants(::Val{:op_xalpha_c}, ::Type{BigFloat}) = (; _c1 = big"5.373306513388232135723222822130949796482046907746205185640973584596503216857129e-01", _rm1_4 = big"-2.5e-01")

@inline function _math_construct(::Val{:op_xalpha_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; a1, b1, b2, qab) = _q
    _q4 = a1 * qab
    _q1 = qab^4
    _q2 = b1 * qab^3
    _q3 = b2 * qab^2
    _q8 = a1 * (qab / 2)
    _q5 = (qab / 2)^4
    _q6 = b1 * (qab / 2)^3
    _q7 = b2 * (qab / 2)^2
    return MathLDA{:op_xalpha_c, _T, _P}((; _q..., _q4, _q1, _q2, _q3, _q8, _q5, _q6, _q7), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathLDA{:op_xalpha_c}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:op_xalpha_c), _R)
    n_s = _s.n
    _inv_s_ = fast_invcbrt(n_s)
    inv_s = _c1 * _inv_s_
    return (; energy = nothing, inv = inv_s)
end

@inline function _math_total(_f::MathLDA{:op_xalpha_c}, _p::MathPoint, _a, _b)
    (; _q1, _q2, _q3, _q4, a2) = _f.params
    inv_a = _a.inv
    inv_b = _b.inv
    n_a = _p.a.n
    n_b = _p.b.n
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _bab_ = fast_inv(_u1)
                return (_bab_, _q1 * _math_rpow(_u1, Val(-4), Val(1)) + _q2 * _math_rpow(_u1, Val(-3), Val(1)) + _q3 * _math_rpow(_u1, Val(-2), Val(1)))
            end
        ), inv_a + inv_b
    )
    _bab_ = _v2[1]
    _v3 = _v2[2]
    return -fast_div((n_a * n_b) * (a2 + _q4 * _bab_), _v3)
end

@inline function _math_total(_f::MathLDA{:op_xalpha_c}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _rm1_4) = _math_constants(Val(:op_xalpha_c), _R)
    (; _q5, _q6, _q7, _q8, a2) = _f.params
    inv_a = _a.inv
    n = _p.n
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _bab_ = fast_inv(_u1)
                return (_bab_, _q5 * _math_rpow(_u1, Val(-4), Val(1)) + _q6 * _math_rpow(_u1, Val(-3), Val(1)) + _q7 * _math_rpow(_u1, Val(-2), Val(1)))
            end
        ), inv_a
    )
    _bab_ = _v2[1]
    _v3 = _v2[2]
    return _rm1_4 * fast_div(n^2 * (a2 + _q8 * _bab_), _v3)
end

_math_shape(::MathLDA{:op_xalpha_c}) = _ChannelsAndTotal()
kind(::MathLDA{:op_xalpha_c}) = :correlation
