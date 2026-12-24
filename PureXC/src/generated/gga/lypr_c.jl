# Written by gen/convert.jl from math/gga/lypr_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lypr_c}) = Val(:lypr_c)
_math_density(::Val{:lypr_c}) = 1.0e-14
_math_external(::Val{:lypr_c}) = (:omega,)
_math_defaults(::Val{:lypr_c}, ::Type{Float64}) = (; a = 0.04918, b = 0.132, c = 0.2533, d = 0.349, m1 = 0.15283842794759825, m2 = 0.8733624454148472, omega = 0.33)
_math_defaults(::Val{:lypr_c}, ::Type{Float32}) = (; a = 0.04918f0, b = 0.132f0, c = 0.2533f0, d = 0.349f0, m1 = 0.15283842f0, m2 = 0.8733624f0, omega = 0.33f0)
_math_defaults(::Val{:lypr_c}, ::Type{BigFloat}) = (; a = big"0.04918", b = big"0.132", c = big"0.2533", d = big"0.349", m1 = big"1.528384279475982532751091703056768558951965065502183406113537117903930131004358e-01", m2 = big"8.733624454148471615720524017467248908296943231441048034934497816593886462882071e-01", omega = big"0.33")
_math_constants(::Val{:lypr_c}, ::Type{Float64}) = (; _c1 = 36.462398978764774, _r1_18 = 0.05555555555555555, _r5_2 = 2.5, _r1_9 = 0.1111111111111111, _r4_3 = 1.3333333333333333, _r7_3 = 2.3333333333333335, _r1_3 = 0.3333333333333333, _c2 = 0.15749013123685915, _r1_4 = 0.25, _r1_8 = 0.125, _rm1_16 = -0.0625, _r7_24 = 0.2916666666666667, _r7_12 = 0.5833333333333334, _c3 = -0.37612638903183754)
_math_constants(::Val{:lypr_c}, ::Type{Float32}) = (; _c1 = 36.4624f0, _r1_18 = 0.055555556f0, _r5_2 = 2.5f0, _r1_9 = 0.11111111f0, _r4_3 = 1.3333334f0, _r7_3 = 2.3333333f0, _r1_3 = 0.33333334f0, _c2 = 0.15749013f0, _r1_4 = 0.25f0, _r1_8 = 0.125f0, _rm1_16 = -0.0625f0, _r7_24 = 0.29166666f0, _r7_12 = 0.5833333f0, _c3 = -0.37612638f0)
_math_constants(::Val{:lypr_c}, ::Type{BigFloat}) = (; _c1 = big"3.646239897876477709830531007679444286812385105520059275780826298995346002384477e+01", _r1_18 = big"5.555555555555555555555555555555555555555555555555555555555555555555555555555544e-02", _r5_2 = big"2.5e+00", _r1_9 = big"1.111111111111111111111111111111111111111111111111111111111111111111111111111109e-01", _r4_3 = big"1.333333333333333333333333333333333333333333333333333333333333333333333333333339e+00", _r7_3 = big"2.333333333333333333333333333333333333333333333333333333333333333333333333333322e+00", _r1_3 = big"3.333333333333333333333333333333333333333333333333333333333333333333333333333348e-01", _c2 = big"1.574901312368591455959013259097785438212814330876884975102468890194124595642445e-01", _r1_4 = big"2.5e-01", _r1_8 = big"1.25e-01", _rm1_16 = big"-6.25e-02", _r7_24 = big"2.916666666666666666666666666666666666666666666666666666666666666666666666666652e-01", _r7_12 = big"5.833333333333333333333333333333333333333333333333333333333333333333333333333305e-01", _c3 = big"-3.761263890318375246320529677071817238960337528859992378960571478070949789609956e-01")

@inline function _math_construct(::Val{:lypr_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c3, _r1_4) = _math_constants(Val(:lypr_c), _R)
    (; a, b, c, m1, m2, omega) = _q
    _q5 = -a
    _q3 = m1 * omega
    _q4 = m2 * omega
    _q1 = -c
    _q2 = -_q4^2
    _q6 = ((_c3 * m2) * omega) * b
    _q7 = _r1_4 * _q6
    return MathGGA{:lypr_c, _T, _P}((; _q..., _q5, _q3, _q4, _q1, _q2, _q6, _q7), (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathGGA{:lypr_c}, _p::MathPoint, _a, _b)
    _R = _math_type(_p.n)
    (; _c1, _r1_18, _r1_3, _r1_9, _r4_3, _r5_2, _r7_3) = _math_constants(Val(:lypr_c), _R)
    (; _q1, _q2, _q3, _q4, _q5, _q6, b, c, d) = _f.params
    n = _p.n
    n_a = _p.a.n
    n_b = _p.b.n
    sigma = _p.sigma
    sigma_a = _p.a.sigma
    sigma_ab = _p.sigma_ab
    sigma_b = _p.b.sigma
    _v3 = _math_through(
        @inline(
            function (_u1)
                local r = fast_invcbrt(_u1)
                local _v2 = 1 + d * r
                local _W_ = fast_div(_math_exp(_q1 * r), _v2 * _math_rpow(_u1, Val(11), Val(3)))
                local delta = c * r + d * fast_div(r, _v2)
                local _eta_ = _math_exp(_q2 * _math_rpow(_u1, Val(-2), Val(3)))
                return (_math_erfc(_q3 * r), _u1 * _v2, _math_erfc(_q4 * r) * _W_, delta, _u1^2, (_eta_ * r) * _W_)
            end
        ), n
    )
    _v4 = _v3[1]
    _v5 = _v3[2]
    _v6 = _v3[3]
    delta = _v3[4]
    _v7 = _v3[5]
    _v8 = _v3[6]
    _v9 = n_a * n_b
    _E0_ = fast_div(_v9, _v5)
    _v10 = _c1 * (_math_rpow(n_a, Val(8), Val(3)) + _math_rpow(n_b, Val(8), Val(3))) + _r1_18 * ((47 - 7 * delta) * sigma) - (_r5_2 - _r1_18 * delta) * (sigma_a + sigma_b)
    P = _v10 - _r1_9 * fast_div((-11 + delta) * (n_a * sigma_a + n_b * sigma_b), n)
    G1 = _v9 * P - _r4_3 * (_v7 * sigma_ab) - n_a^2 * sigma_b - n_b^2 * sigma_a
    _v11 = _r7_3 * sigma_ab + (1 + _r1_3 * fast_div(n_a, n)) * sigma_a + (1 + _r1_3 * fast_div(n_b, n)) * sigma_b
    G2 = _v9 * _v11
    return _q5 * (4 * (_v4 * _E0_) + b * (_v6 * G1) + _q6 * (_v8 * G2))
end

@inline function _math_total(_f::MathGGA{:lypr_c}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _c1, _c2, _r1_18, _r1_3, _r1_4, _r1_8, _r1_9, _r5_2, _r7_12, _r7_24, _rm1_16) = _math_constants(Val(:lypr_c), _R)
    (; _q1, _q2, _q3, _q4, _q5, _q7, b, c, d) = _f.params
    n = _p.n
    sigma = _p.sigma
    _v5 = _math_through(
        @inline(
            function (_u1)
                local r = fast_invcbrt(_u1)
                local _v2 = _u1^2
                local _v3 = 1 + d * r
                local E0 = fast_div(_v2, _u1 * _v3)
                local _W_ = fast_div(_math_exp(_q1 * r), _v3 * _math_rpow(_u1, Val(11), Val(3)))
                local _v4 = _c2 * _math_rpow(_u1, Val(8), Val(3))
                local delta = c * r + d * fast_div(r, _v3)
                local _eta_ = _math_exp(_q2 * _math_rpow(_u1, Val(-2), Val(3)))
                return (_math_erfc(_q3 * r) * E0, _math_erfc(_q4 * r) * _W_, _v2, _v4 + _v4, delta, (_eta_ * r) * _W_)
            end
        ), n
    )
    _v6 = _v5[1]
    _v7 = _v5[2]
    _v8 = _v5[3]
    _v9 = _v5[4]
    delta = _v5[5]
    _v10 = _v5[6]
    _v11 = _r1_4 * sigma
    _v12 = _c1 * _v9 + _r1_18 * ((47 - 7 * delta) * sigma) - (_r5_2 - _r1_18 * delta) * (_v11 + _v11)
    _v13 = _r1_8 * (n * sigma)
    P = _v12 - _r1_9 * fast_div((-11 + delta) * (_v13 + _v13), n)
    _v14 = _v8 * sigma
    _v15 = _rm1_16 * _v14
    G1 = _r1_4 * (_v8 * P) - _r1_3 * _v14 + _v15 + _v15
    _v16 = _r7_24 * sigma
    _G2_ = _v8 * (_r7_12 * sigma + _v16 + _v16)
    return _q5 * (_v6 + b * (_v7 * G1) + _q7 * (_v10 * _G2_))
end

_math_shape(::MathGGA{:lypr_c}) = _JointTotal()
kind(::MathGGA{:lypr_c}) = :correlation
