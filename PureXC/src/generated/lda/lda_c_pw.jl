# Written by gen/convert.jl from math/lda/lda_c_pw.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lda_c_pw}) = Val(:lda_c_pw)
_math_external(::Val{:lda_c_pw}) = ()
_math_defaults(::Val{:lda_c_pw}, ::Type{Float64}) = (; A0 = 0.031091, A1 = 0.015545, Ac = 0.016887, a0 = 0.2137, a1 = 0.20548, ac = 0.11125, b10 = 7.5957, b11 = 14.1189, b1c = 10.357, b20 = 3.5876, b21 = 6.1977, b2c = 3.6231, b30 = 1.6382, b31 = 3.3662, b3c = 0.88026, b40 = 0.49294, b41 = 0.62517, b4c = 0.49671, fpp0 = 1.709921, p0 = 1.0, p1 = 1.0, pc = 1.0)
_math_defaults(::Val{:lda_c_pw}, ::Type{Float32}) = (; A0 = 0.031091f0, A1 = 0.015545f0, Ac = 0.016887f0, a0 = 0.2137f0, a1 = 0.20548f0, ac = 0.11125f0, b10 = 7.5957f0, b11 = 14.1189f0, b1c = 10.357f0, b20 = 3.5876f0, b21 = 6.1977f0, b2c = 3.6231f0, b30 = 1.6382f0, b31 = 3.3662f0, b3c = 0.88026f0, b40 = 0.49294f0, b41 = 0.62517f0, b4c = 0.49671f0, fpp0 = 1.709921f0, p0 = 1.0f0, p1 = 1.0f0, pc = 1.0f0)
_math_defaults(::Val{:lda_c_pw}, ::Type{BigFloat}) = (; A0 = big"0.031091", A1 = big"0.015545", Ac = big"0.016887", a0 = big"0.21370", a1 = big"0.20548", ac = big"0.11125", b10 = big"7.5957", b11 = big"14.1189", b1c = big"10.357", b20 = big"3.5876", b21 = big"6.1977", b2c = big"3.6231", b30 = big"1.6382", b31 = big"3.3662", b3c = big"0.88026", b40 = big"0.49294", b41 = big"0.62517", b4c = big"0.49671", fpp0 = big"1.709921", p0 = big"1.0", p1 = big"1.0", pc = big"1.0")
_math_file(::Val{:ob_pw_c}) = Val(:lda_c_pw)
_math_external(::Val{:ob_pw_c}) = ()
_math_defaults(::Val{:ob_pw_c}, ::Type{Float64}) = (; A0 = 0.031091, A1 = 0.015545, Ac = 0.016887, a0 = 0.026481, a1 = 0.022465, ac = 0.11125, b10 = 7.5957, b11 = 14.1189, b1c = 10.357, b20 = 3.5876, b21 = 6.1977, b2c = 3.6231, b30 = -0.46647, b31 = -0.56043, b3c = 0.88026, b40 = 0.13354, b41 = 0.11313, b4c = 0.49671, fpp0 = 1.709921, p0 = 1.0, p1 = 1.0, pc = 1.0)
_math_defaults(::Val{:ob_pw_c}, ::Type{Float32}) = (; A0 = 0.031091f0, A1 = 0.015545f0, Ac = 0.016887f0, a0 = 0.026481f0, a1 = 0.022465f0, ac = 0.11125f0, b10 = 7.5957f0, b11 = 14.1189f0, b1c = 10.357f0, b20 = 3.5876f0, b21 = 6.1977f0, b2c = 3.6231f0, b30 = -0.46647f0, b31 = -0.56043f0, b3c = 0.88026f0, b40 = 0.13354f0, b41 = 0.11313f0, b4c = 0.49671f0, fpp0 = 1.709921f0, p0 = 1.0f0, p1 = 1.0f0, pc = 1.0f0)
_math_defaults(::Val{:ob_pw_c}, ::Type{BigFloat}) = (; A0 = big"0.031091", A1 = big"0.015545", Ac = big"0.016887", a0 = big"0.026481", a1 = big"0.022465", ac = big"0.11125", b10 = big"7.5957", b11 = big"14.1189", b1c = big"10.357", b20 = big"3.5876", b21 = big"6.1977", b2c = big"3.6231", b30 = big"-0.46647", b31 = big"-0.56043", b3c = big"0.88026", b40 = big"0.13354", b41 = big"0.11313", b4c = big"0.49671", fpp0 = big"1.709921", p0 = big"1.0", p1 = big"1.0", pc = big"1.0")
_math_file(::Val{:pw_rpa_c}) = Val(:lda_c_pw)
_math_external(::Val{:pw_rpa_c}) = ()
_math_defaults(::Val{:pw_rpa_c}, ::Type{Float64}) = (; A0 = 0.031091, A1 = 0.015545, Ac = 0.016887, a0 = 0.082477, a1 = 0.035374, ac = 0.028829, b10 = 5.1486, b11 = 6.4869, b1c = 10.357, b20 = 1.6483, b21 = 1.3083, b2c = 3.6231, b30 = 0.23647, b31 = 0.1518, b3c = 0.4799, b40 = 0.20614, b41 = 0.082349, b4c = 0.12279, fpp0 = 1.709921, p0 = 0.75, p1 = 0.75, pc = 1.0)
_math_defaults(::Val{:pw_rpa_c}, ::Type{Float32}) = (; A0 = 0.031091f0, A1 = 0.015545f0, Ac = 0.016887f0, a0 = 0.082477f0, a1 = 0.035374f0, ac = 0.028829f0, b10 = 5.1486f0, b11 = 6.4869f0, b1c = 10.357f0, b20 = 1.6483f0, b21 = 1.3083f0, b2c = 3.6231f0, b30 = 0.23647f0, b31 = 0.1518f0, b3c = 0.4799f0, b40 = 0.20614f0, b41 = 0.082349f0, b4c = 0.12279f0, fpp0 = 1.709921f0, p0 = 0.75f0, p1 = 0.75f0, pc = 1.0f0)
_math_defaults(::Val{:pw_rpa_c}, ::Type{BigFloat}) = (; A0 = big"0.031091", A1 = big"0.015545", Ac = big"0.016887", a0 = big"0.082477", a1 = big"0.035374", ac = big"0.028829", b10 = big"5.1486", b11 = big"6.4869", b1c = big"10.357", b20 = big"1.6483", b21 = big"1.3083", b2c = big"3.6231", b30 = big"0.23647", b31 = big"0.15180", b3c = big"0.47990", b40 = big"0.20614", b41 = big"0.082349", b4c = big"0.12279", fpp0 = big"1.709921", p0 = big"0.75", p1 = big"0.75", pc = big"1.0")
_math_file(::Val{:rpw92_c}) = Val(:lda_c_pw)
_math_external(::Val{:rpw92_c}) = ()
_math_defaults(::Val{:rpw92_c}, ::Type{Float64}) = (; A0 = 0.0310907, A1 = 0.01554535, Ac = 0.0168869, a0 = 0.2137, a1 = 0.266529, ac = 0.11125, b10 = 7.5957, b11 = 14.1189, b1c = 10.357, b20 = 3.5876, b21 = 6.1977, b2c = 3.6231, b30 = 1.6382, b31 = 4.86059, b3c = 0.88026, b40 = 0.49294, b41 = 0.750188, b4c = 0.49671, fpp0 = 1.7099209341613657, p0 = 1.0, p1 = 1.0, pc = 1.0)
_math_defaults(::Val{:rpw92_c}, ::Type{Float32}) = (; A0 = 0.0310907f0, A1 = 0.01554535f0, Ac = 0.0168869f0, a0 = 0.2137f0, a1 = 0.266529f0, ac = 0.11125f0, b10 = 7.5957f0, b11 = 14.1189f0, b1c = 10.357f0, b20 = 3.5876f0, b21 = 6.1977f0, b2c = 3.6231f0, b30 = 1.6382f0, b31 = 4.86059f0, b3c = 0.88026f0, b40 = 0.49294f0, b41 = 0.750188f0, b4c = 0.49671f0, fpp0 = 1.7099209f0, p0 = 1.0f0, p1 = 1.0f0, pc = 1.0f0)
_math_defaults(::Val{:rpw92_c}, ::Type{BigFloat}) = (; A0 = big"0.0310907", A1 = big"0.01554535", Ac = big"0.0168869", a0 = big"0.21370", a1 = big"0.266529", ac = big"0.11125", b10 = big"7.5957", b11 = big"14.1189", b1c = big"10.357", b20 = big"3.5876", b21 = big"6.1977", b2c = big"3.6231", b30 = big"1.6382", b31 = big"4.86059", b3c = big"0.88026", b40 = big"0.49294", b41 = big"0.750188", b4c = big"0.49671", fpp0 = big"1.709920934161365617563962776245", p0 = big"1.0", p1 = big"1.0", pc = big"1.0")
_math_file(::Val{:upw92_c}) = Val(:lda_c_pw)
_math_external(::Val{:upw92_c}) = ()
_math_defaults(::Val{:upw92_c}, ::Type{Float64}) = (; A0 = 0.0310907, A1 = 0.01554535, Ac = 0.0168869, a0 = 0.227012, a1 = 0.264193, ac = 0.11125, b10 = 7.5957, b11 = 14.1189, b1c = 10.357, b20 = 3.5876, b21 = 6.1977, b2c = 3.6231, b30 = 1.76522, b31 = 4.78287, b3c = 0.88026, b40 = 0.523918, b41 = 0.750424, b4c = 0.49671, fpp0 = 1.7099209341613657, p0 = 1.0, p1 = 1.0, pc = 1.0)
_math_defaults(::Val{:upw92_c}, ::Type{Float32}) = (; A0 = 0.0310907f0, A1 = 0.01554535f0, Ac = 0.0168869f0, a0 = 0.227012f0, a1 = 0.264193f0, ac = 0.11125f0, b10 = 7.5957f0, b11 = 14.1189f0, b1c = 10.357f0, b20 = 3.5876f0, b21 = 6.1977f0, b2c = 3.6231f0, b30 = 1.76522f0, b31 = 4.78287f0, b3c = 0.88026f0, b40 = 0.523918f0, b41 = 0.750424f0, b4c = 0.49671f0, fpp0 = 1.7099209f0, p0 = 1.0f0, p1 = 1.0f0, pc = 1.0f0)
_math_defaults(::Val{:upw92_c}, ::Type{BigFloat}) = (; A0 = big"0.0310907", A1 = big"0.01554535", Ac = big"0.0168869", a0 = big"0.227012", a1 = big"0.264193", ac = big"0.11125", b10 = big"7.5957", b11 = big"14.1189", b1c = big"10.357", b20 = big"3.5876", b21 = big"6.1977", b2c = big"3.6231", b30 = big"1.76522", b31 = big"4.78287", b3c = big"0.88026", b40 = big"0.523918", b41 = big"0.750424", b4c = big"0.49671", fpp0 = big"1.709920934161365617563962776245", p0 = big"1.0", p1 = big"1.0", pc = big"1.0")
_math_constants(::Val{:lda_c_pw}, ::Type{Float64}) = (; _c1 = 0.6203504908994, _c2 = 1.9236610509315364, _c3 = 0.7876233178997433, _c4 = 0.4886025119029199, _c5 = 3.8473221018630728)
_math_constants(::Val{:lda_c_pw}, ::Type{Float32}) = (; _c1 = 0.6203505f0, _c2 = 1.923661f0, _c3 = 0.78762335f0, _c4 = 0.48860252f0, _c5 = 3.847322f0)
_math_constants(::Val{:lda_c_pw}, ::Type{BigFloat}) = (; _c1 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01", _c2 = big"1.92366105093153631975945812327526830548087239630068049494513043699025809106909e+00", _c3 = big"7.876233178997432505280115362411661790364128683798459141582596470206836937300677e-01", _c4 = big"4.886025119029199215863846228383470045758856081942277021382431574458410003616367e-01", _c5 = big"3.847322101863072639518916246550536610961744792601360989890260873980516182138179e+00")

@inline function _math_construct(::Val{:lda_c_pw}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1, _c3, _c4, _c5) = _math_constants(Val(:lda_c_pw), _R)
    (; A0, A1, Ac, a0, a1, ac, b10, b11, b1c, b20, b21, b2c, b30, b31, b3c, fpp0, p0, p1, pc) = _q
    _q1 = _c1 * a0
    _q3 = _c3 * b10
    _q4 = _c1 * b20
    _q5 = _c4 * b30
    _q6 = p0 + 1
    _q20 = 2 * A0
    _q2 = 1 / _q20
    _q21 = (-2) * A0
    _q7 = _c1 * ac
    _q9 = _c3 * b1c
    _q10 = _c1 * b2c
    _q11 = _c4 * b3c
    _q12 = pc + 1
    _q8 = 1 / (2 * Ac)
    _q22 = _c5 * Ac / fpp0
    _q13 = _c1 * a1
    _q15 = _c3 * b11
    _q16 = _c1 * b21
    _q17 = _c4 * b31
    _q18 = p1 + 1
    _q14 = 1 / (2 * A1)
    _q19 = (-2) * A1
    return MathLDA{:lda_c_pw, _T, _P}((; _q..., _q1, _q3, _q4, _q5, _q6, _q20, _q2, _q21, _q7, _q9, _q10, _q11, _q12, _q8, _q22, _q13, _q15, _q16, _q17, _q18, _q14, _q19), (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:lda_c_pw}, _p::MathPoint, _a, _b)
    _R = _math_type(_p.n)
    (; _c1, _c2) = _math_constants(Val(:lda_c_pw), _R)
    (; _q1, _q10, _q11, _q12, _q13, _q14, _q15, _q16, _q17, _q18, _q19, _q2, _q20, _q21, _q22, _q3, _q4, _q5, _q6, _q7, _q8, _q9, b40, b41, b4c) = _f.params
    _n = _p.n
    _z = _p.z
    _v6 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_invcbrt(_u1)
                local _v3 = _math_rpow(_u1, Val(-1), Val(6))
                local _v4 = _math_rpow(_u1, Val(-1), Val(2))
                local _v5 = _c1 * _v2
                local _e0_ = (1 + _q1 * _v2) * _math_log1p(fast_div(_q2, _q3 * _v3 + _q4 * _v2 + _q5 * _v4 + b40 * _math_pow(_v5, _q6)))
                local _stiffness_ = (1 + _q7 * _v2) * fast_log1p(fast_div(_q8, _q9 * _v3 + _q10 * _v2 + _q11 * _v4 + b4c * _math_pow(_v5, _q12)))
                local _e1_ = (1 + _q13 * _v2) * _math_log1p(fast_div(_q14, _q15 * _v3 + _q16 * _v2 + _q17 * _v4 + b41 * _math_pow(_v5, _q18)))
                local e1 = _q19 * _e1_
                return (_e0_, _stiffness_, e1 + _q20 * _e0_)
            end
        ), _n
    )
    _e0_ = _v6[1]
    _stiffness_ = _v6[2]
    _v7 = _v6[3]
    e0 = _q21 * _e0_
    _v9 = _math_through(
        @inline(
            function (_u8)
                local _u8_upf = _u8.upf
                local _u8_umf = _u8.umf
                local _u8_up = _u8.up
                local _u8_um = _u8.um
                local _u8_zeta = _u8.zeta
                return (_math_rpow(_u8_upf, Val(4), Val(3)) + _math_rpow(_u8_umf, Val(4), Val(3)), (_u8_up * _u8_um) * (1 + _u8_zeta^2), _math_ipow(_u8_zeta, Val(4)))
            end
        ), _z
    )
    _v10 = _v9[1]
    _v11 = _v9[2]
    _v12 = _v9[3]
    _f_ = -2 + _v10
    eps = e0 + _q22 * ((_stiffness_ * _f_) * _v11) + _c2 * ((_v7 * _f_) * _v12)
    return _n * eps
end

@inline function _math_total(_f::MathLDA{:lda_c_pw}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:lda_c_pw), _R)
    (; _q1, _q2, _q21, _q3, _q4, _q5, _q6, b40) = _f.params
    _n = _p.n
    _v4 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_invcbrt(_u1)
                local _v3 = fast_inv(_q3 * _math_rpow(_u1, Val(-1), Val(6)) + _q4 * _v2 + _q5 * _math_rpow(_u1, Val(-1), Val(2)) + b40 * _math_pow(_c1 * _v2, _q6))
                local _e0_ = (1 + _q1 * _v2) * _math_log1p(_q2 * _v3)
                return _u1 * _e0_
            end
        ), _n
    )
    return _q21 * _v4
end

_math_shape(::MathLDA{:lda_c_pw}) = _JointTotal()
kind(::MathLDA{:lda_c_pw}) = :correlation
