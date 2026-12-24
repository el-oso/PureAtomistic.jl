# Written by gen/convert.jl from math/gga/op_pw91_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:op_pw91_c}) = Val(:op_pw91_c)
_math_density(::Val{:op_pw91_c}) = 1.0e-10
_math_external(::Val{:op_pw91_c}) = ()
_math_defaults(::Val{:op_pw91_c}, ::Type{Float64}) = (; a1 = 1.5214, a2 = 0.5764, b1 = 1.1284, b2 = 0.3183, qab = 2.3706)
_math_defaults(::Val{:op_pw91_c}, ::Type{Float32}) = (; a1 = 1.5214f0, a2 = 0.5764f0, b1 = 1.1284f0, b2 = 0.3183f0, qab = 2.3706f0)
_math_defaults(::Val{:op_pw91_c}, ::Type{BigFloat}) = (; a1 = big"1.5214", a2 = big"0.5764", b1 = big"1.1284", b2 = big"0.3183", qab = big"2.3706")
_math_constants(::Val{:op_pw91_c}, ::Type{Float64}) = (; _c1 = 0.016455307846020558, _c2 = 0.5373306513388232, _rm1_4 = -0.25)
_math_constants(::Val{:op_pw91_c}, ::Type{Float32}) = (; _c1 = 0.016455308f0, _c2 = 0.5373306f0, _rm1_4 = -0.25f0)
_math_constants(::Val{:op_pw91_c}, ::Type{BigFloat}) = (; _c1 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c2 = big"5.373306513388232135723222822130949796482046907746205185640973584596503216857129e-01", _rm1_4 = big"-2.5e-01")

@inline function _math_construct(::Val{:op_pw91_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; a1, b1, b2, qab) = _q
    _q4 = a1 * qab
    _q1 = qab^4
    _q2 = b1 * qab^3
    _q3 = b2 * qab^2
    _q8 = a1 * (qab / 2)
    _q5 = (qab / 2)^4
    _q6 = b1 * (qab / 2)^3
    _q7 = b2 * (qab / 2)^2
    return MathGGA{:op_pw91_c, _T, _P}((; _q..., _q4, _q1, _q2, _q3, _q8, _q5, _q6, _q7), (; pw91_x = _math_build(Val(:pw91_x), _P, _P)), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:op_pw91_c}, _s::MathChannel)
    _c = _f.components
    _R = _math_type(_s.n)
    (; _c1, _c2) = _math_constants(Val(:op_pw91_c), _R)
    n_s = _s.n
    sigma_s = _s.sigma
    _v2 = _math_through(@inline((_u1) -> _component_value(_c.pw91_x, _c1 * _u1)), sigma_s * _math_rpow(n_s, Val(-8), Val(3)))
    _inv_s_ = fast_div(n_s, _math_rpow(n_s, Val(4), Val(3)) * _v2)
    inv_s = _c2 * _inv_s_
    return (; energy = nothing, inv = inv_s)
end

@inline function _math_total(_f::MathGGA{:op_pw91_c}, _p::MathPoint, _a, _b)
    (; _q1, _q2, _q3, _q4, a2) = _f.params
    inv_a = _a.inv
    inv_b = _b.inv
    n_a = _p.a.n
    n_b = _p.b.n
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _bab_ = fast_inv(_u1)
                return (_bab_, _q1 * fast_inv(_math_ipow(_u1, Val(4))) + _q2 * fast_inv(_u1^3) + _q3 * fast_inv(_u1^2))
            end
        ), inv_a + inv_b
    )
    _bab_ = _v2[1]
    _v3 = _v2[2]
    return -fast_div((n_a * n_b) * (a2 + _q4 * _bab_), _v3)
end

@inline function _math_total(_f::MathGGA{:op_pw91_c}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _rm1_4) = _math_constants(Val(:op_pw91_c), _R)
    (; _q5, _q6, _q7, _q8, a2) = _f.params
    inv_a = _a.inv
    n = _p.n
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _bab_ = fast_inv(_u1)
                return (_bab_, _q5 * fast_inv(_math_ipow(_u1, Val(4))) + _q6 * fast_inv(_u1^3) + _q7 * fast_inv(_u1^2))
            end
        ), inv_a
    )
    _bab_ = _v2[1]
    _v3 = _v2[2]
    return _rm1_4 * fast_div(n^2 * (a2 + _q8 * _bab_), _v3)
end

_math_shape(::MathGGA{:op_pw91_c}) = _ChannelsAndTotal()
kind(::MathGGA{:op_pw91_c}) = :correlation
