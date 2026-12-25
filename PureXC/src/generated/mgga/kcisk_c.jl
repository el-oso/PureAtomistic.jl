# Written by gen/convert.jl from math/mgga/kcisk_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:kcisk_c}) = Val(:kcisk_c)
_math_density(::Val{:kcisk_c}) = 1.0e-14
_math_external(::Val{:kcisk_c}) = ()
_math_defaults(::Val{:kcisk_c}, ::Type{Float64}) = (; beta = 0.066725, g1 = 0.04953, g2 = 1.07924, g3 = 0.07928, p = 0.193, r1 = 0.7, r2 = 1.5, r3 = 2.59, gseries = (-0.02504, 0.007026, -0.001268, 0.0001136, -3.841e-6))
_math_defaults(::Val{:kcisk_c}, ::Type{Float32}) = (; beta = 0.066725f0, g1 = 0.04953f0, g2 = 1.07924f0, g3 = 0.07928f0, p = 0.193f0, r1 = 0.7f0, r2 = 1.5f0, r3 = 2.59f0, gseries = (-0.02504f0, 0.007026f0, -0.001268f0, 0.0001136f0, -3.841f-6))
_math_defaults(::Val{:kcisk_c}, ::Type{BigFloat}) = (; beta = big"0.066725", g1 = big"0.04953", g2 = big"1.07924", g3 = big"0.07928", p = big"0.193", r1 = big"0.7", r2 = big"1.5", r3 = big"2.59", gseries = (big"-0.02504", big"0.007026", big"-0.001268", big"0.0001136", big"-0.000003841"))
_math_constants(::Val{:kcisk_c}, ::Type{Float64}) = (; _c1 = 0.6203504908994, slope = 0.5444297760095788, _c3 = 0.7876233178997433, _c4 = 0.238732414637843, _c5 = 0.14812729021695872, _r1_2 = 0.5, _c6 = 0.6859385349840191, _c7 = 0.781592641796772, _r1_64 = 0.015625, _r1_8 = 0.125, _r1_128 = 0.0078125, _c8 = 0.038779633895146735, _r1_16 = 0.0625, _c9 = 1.9236610509315364, _rm1_16 = -0.0625, _c10 = 0.4886025119029199, _c11 = 0.30316522450950895, _c12 = 0.9772050238058398, _c13 = 0.06107531398786499, _c14 = 0.0634682060977037, _c15 = 1.2599210498948732)
_math_constants(::Val{:kcisk_c}, ::Type{Float32}) = (; _c1 = 0.6203505f0, slope = 0.5444298f0, _c3 = 0.78762335f0, _c4 = 0.23873241f0, _c5 = 0.14812729f0, _r1_2 = 0.5f0, _c6 = 0.68593854f0, _c7 = 0.78159267f0, _r1_64 = 0.015625f0, _r1_8 = 0.125f0, _r1_128 = 0.0078125f0, _c8 = 0.038779635f0, _r1_16 = 0.0625f0, _c9 = 1.923661f0, _rm1_16 = -0.0625f0, _c10 = 0.48860252f0, _c11 = 0.30316523f0, _c12 = 0.97720504f0, _c13 = 0.061075315f0, _c14 = 0.0634682f0, _c15 = 1.2599211f0)
_math_constants(::Val{:kcisk_c}, ::Type{BigFloat}) = (; _c1 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01", slope = big"5.444297760095787493647725954260325138835874534634594407895733782509365767212535e-01", _c3 = big"7.876233178997432505280115362411661790364128683798459141582596470206836937300677e-01", _c4 = big"2.387324146378430036533256450587715430516894686106846731215010160883451964513407e-01", _c5 = big"1.481272902169587359799866665807684708000207288804134668472289261734612182290146e-01", _r1_2 = big"5e-01", _c6 = big"6.859385349840190885989677008994952781046268160979725822025794016825501338078281e-01", _c7 = big"7.815926417967720295270114028400102567807061505428958910783746865762197003760792e-01", _r1_64 = big"1.5625e-02", _r1_8 = big"1.25e-01", _r1_128 = big"7.8125e-03", _c8 = big"3.877963389514673459672073273967707472233532933335207410426183220703401493063408e-02", _r1_16 = big"6.25e-02", _c9 = big"1.92366105093153631975945812327526830548087239630068049494513043699025809106909e+00", _rm1_16 = big"-6.25e-02", _c10 = big"4.886025119029199215863846228383470045758856081942277021382431574458410003616367e-01", _c11 = big"3.031652245095089477306066442121595906946746402881359522457411396854255831680228e-01", _c12 = big"9.772050238058398431727692456766940091517712163884554042764863148916820007232733e-01", _c13 = big"6.107531398786499019829807785479337557198570102427846276728039468073012504520458e-02", _c14 = big"6.346820609770370420246162509321621809282043244840840805430262659272008406501258e-02", _c15 = big"1.259921049894873164767210607278228350570251464701507980081975112155299676513956e+00")

@inline function _math_construct(::Val{:kcisk_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1, _c10, _c11, _c12, _c13, _c14, _c15, _c3, _c8, _r1_128, _r1_16) = _math_constants(Val(:kcisk_c), _R)
    (; g1, g3, p, r1, r2, r3) = _q
    _q1 = _c3 * g3
    _q2 = _c1 * g1
    _q4 = 2 * (_c10 * g1)^2
    _q3 = _c11 * g1
    _q5 = _c12 * g1
    _q11 = _c13 * g1
    _q10 = _c14 / p
    _q6 = _c14 / (_c15 * p)
    _q8 = _r1_16 * r2
    _q9 = _r1_128 * r3
    _q7 = _c8 * r1
    return MathMGGA{:kcisk_c, _T, _P}((; _q..., _q1, _q2, _q4, _q3, _q5, _q11, _q10, _q6, _q8, _q9, _q7), (; lda_c_pw = lda_c_pw(_P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:kcisk_c}, _s::MathChannel)
    _c = _f.components
    _R = _math_type(_s.n)
    (; _c1, _c3, _c4, _c5, slope) = _math_constants(Val(:kcisk_c), _R)
    (; _q1, _q2, _q3, _q4, _q5, _q6, _q7, _q8, _q9, beta, g2, gseries, p) = _f.params
    _eps = _math_epsilon(_f.thresholds, _s.n)
    n_s = _s.n
    sigma_s = _s.sigma
    _v6 = _math_through(
        @inline(
            function (_u1)
                local _R = _math_type(_u1)
                local _r_s_ = fast_invcbrt(_u1)
                local r_s = _c1 * _r_s_
                local e1_s = _component_value(_c.lda_c_pw, r_s, _math_zeta(convert(_R, 1), _eps))
                local e0_s = _component_value(_c.lda_c_pw, r_s, _math_zeta(convert(_R, 0), _eps))
                local b1_s = _math_max(0, beta + slope * (e0_s * _r_s_))
                local _gp_s_ = _math_rpow(_u1, Val(2), Val(3))
                local _v2 = fast_inv(_u1)
                local _v3 = _math_poly(r_s, gseries)
                local _d2_s_ = _v2 * _v3
                local _v4 = _math_rpow(_u1, Val(-1), Val(6))
                local _v5 = 1 + _c3 * (_v4 * (g2 + _q1 * _v4 + _q2 * _r_s_))
                local _d1_s_ = fast_div(_math_rpow(_u1, Val(-1), Val(2)), _v5)
                local _den_s_ = _q3 * (_gp_s_ * _d1_s_) - e0_s^2
                local _c3_s_ = fast_div(_c4 * (e0_s * _d2_s_) - _q4 * fast_div(_v2, _v5^2), _den_s_)
                local _c1_s_ = _gp_s_ * _c3_s_
                local _c2_s_ = fast_div(_q5 * (e0_s * _d1_s_) - _c5 * (_r_s_ * _v3), _den_s_)
                return (e1_s, b1_s, _math_rpow(_u1, Val(-8), Val(3)), fast_cbrt(_u1), _math_abs(e1_s), _c1_s_, _c2_s_, _c3_s_)
            end
        ), n_s
    )
    e1_s = _v6[1]
    b1_s = _v6[2]
    _v7 = _v6[3]
    _v8 = _v6[4]
    _v9 = _v6[5]
    _c1_s_ = _v6[6]
    _c2_s_ = _v6[7]
    _c3_s_ = _v6[8]
    _tsq_s_ = (sigma_s * _v7) * _v8
    h1_s = fast_div(e1_s, 1 + p * fast_log1p(_q6 * fast_div(b1_s * _tsq_s_, _v9)))
    _g_s_ = fast_div(fast_div(sigma_s, n_s), n_s)
    pol_s = fast_div(h1_s - _q7 * (_c1_s_ * _g_s_), 1 + _q8 * (_c2_s_ * _g_s_) + _q9 * (_c3_s_ * _g_s_^2))
    return (; energy = nothing, pol = pol_s)
end

@inline function _kcisk_c_polarized_part1(n, _c1, _eps, _c, gseries, _c3, g2, _q1, _q2, _q3, _c4, _q4, _r1_2, _q5, _c5, beta, _c6, _c7, slope, sigma, _r1_64, _r1_8, _q10, p)
    _v9 = _math_through(
        @inline(
            function (_u1)
                local _R = _math_type(_u1)
                local _v2 = fast_invcbrt(_u1)
                local _v3 = _c1 * _v2
                local _v4 = _math_zeta(convert(_R, 0), _eps)
                local e0 = _component_value(_c.lda_c_pw, _v3, _v4)
                local _v5 = fast_inv(_u1)
                local _v6 = _math_poly(_v3, gseries)
                local _d2_ = _v5 * _v6
                local _v7 = _math_rpow(_u1, Val(-1), Val(6))
                local _v8 = 1 + _c3 * (_v7 * (g2 + _q1 * _v7 + _q2 * _v2))
                local _gp_ = _math_rpow(_u1, Val(2), Val(3))
                local _d1_ = fast_div(_math_rpow(_u1, Val(-1), Val(2)), _v8)
                local _den_ = _q3 * (_gp_ * _d1_) - e0^2
                local _c3_ = fast_div(_c4 * (e0 * _d2_) - _q4 * fast_div(_v5, _v8^2), _den_)
                local c3 = _r1_2 * _c3_
                local _c2_ = fast_div(_q5 * (e0 * _d1_) - _c5 * (_v2 * _v6), _den_)
                local c2 = _r1_2 * _c2_
                local b0 = _math_max(0, beta + _c6 * (_component_value(_c.lda_c_pw, _c7 * _v2, _v4) * _v2))
                local _c1_ = _gp_ * _c3_
                local e1 = _component_value(_c.lda_c_pw, _v3, _math_zeta(convert(_R, 1), _eps))
                local b1 = _math_max(0, beta + slope * (e0 * _v2))
                return (_math_abs(c3), _math_abs(c2), e0, _d1_, b0, _math_rpow(_u1, Val(-8), Val(3)), fast_cbrt(_u1), _math_abs(e0), _c3_, _c1_, _c2_, e1, b1, _math_abs(e1))
            end
        ), n
    )
    _v10 = _v9[1]
    _v11 = _v9[2]
    e0 = _v9[3]
    _d1_ = _v9[4]
    b0 = _v9[5]
    _v12 = _v9[6]
    _v13 = _v9[7]
    _v14 = _v9[8]
    _c3_ = _v9[9]
    _c1_ = _v9[10]
    _c2_ = _v9[11]
    e1 = _v9[12]
    b1 = _v9[13]
    _v15 = _v9[14]
    _g_ = fast_div(fast_div(sigma, n), n)
    _v16 = _g_^2
    _v17 = _r1_64 * (_v10 * _v16)
    _v18 = 1 + _r1_8 * (_v11 * _g_)
    _tsq_ = (sigma * _v12) * _v13
    _v20 = _math_through(
        @inline(
            function (_u19)
                local _L0_ = fast_log1p(_q10 * _u19)
                local L0 = p * _L0_
                local V0 = fast_inv(1 + L0)
                return (_L0_ * V0, V0)
            end
        ), fast_div(b0 * _tsq_, _v14)
    )
    _v21 = _v20[1]
    V0 = _v20[2]
    _v22 = _c3_ * _v16
    return (e0, _d1_, _c1_, _c2_, e1, b1, _v15, _g_, _v17, _v18, _tsq_, _v21, V0, _v22)
end
@inline function _kcisk_c_polarized_part2(_r1_128, _v22, _c1_, _g_, _v17, _v18, _q11, _d1_, e0, p, _v21, V0, _c8, _c2_, _r1_16, _z, e1, _q6, b1, _tsq_, _v15, _q7, _q8, _q9, n, _c9, _r1_8, sigma_a, n_a, tau_a, pol_a)
    _v23 = _r1_128 * _v22
    _v24 = _c1_ * _g_
    _v25 = _math_select(_math_lt(_v17, _v18), _q11 * (_d1_ * _g_) - e0 * (p * _v21 + _v23), e0 * V0 - _c8 * _v24)
    _v26 = _c2_ * _g_
    unp = _math_select(_math_lt(_v17, _v18), e0, 0) + fast_div(_v25, 1 + _r1_16 * _v26 + _v23)
    _v28 = _math_through(
        @inline(
            function (_u27)
                local _u27_upf = _u27.upf
                local _u27_umf = _u27.umf
                return _math_rpow(_u27_upf, Val(4), Val(3)) + _math_rpow(_u27_umf, Val(4), Val(3))
            end
        ), _z
    )
    _fz_ = -2 + _v28
    h1 = fast_div(e1, 1 + p * fast_log1p(_q6 * fast_div(b1 * _tsq_, _v15)))
    pol = fast_div(h1 - _q7 * _v24, 1 + _q8 * _v26 + _q9 * _v22)
    _v29 = n * (unp + _c9 * (_fz_ * (pol - unp))) - _r1_8 * ((fast_div(fast_div(sigma_a, n_a), tau_a) * n_a) * pol_a)
    return _v29
end
@inline function _math_total(_f::MathMGGA{:kcisk_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1, _c3, _c4, _c5, _c6, _c7, _c8, _c9, _r1_128, _r1_16, _r1_2, _r1_64, _r1_8, slope) = _math_constants(Val(:kcisk_c), _R)
    (; _q1, _q10, _q11, _q2, _q3, _q4, _q5, _q6, _q7, _q8, _q9, beta, g2, gseries, p) = _f.params
    _eps = _p.z.threshold
    _z = _p.z
    n = _p.n
    n_a = _p.a.n
    n_b = _p.b.n
    pol_a = _a.pol
    pol_b = _b.pol
    sigma = _p.sigma
    sigma_a = _p.a.sigma
    sigma_b = _p.b.sigma
    tau_a = _p.a.tau
    tau_b = _p.b.tau
    (e0, _d1_, _c1_, _c2_, e1, b1, _v15, _g_, _v17, _v18, _tsq_, _v21, V0, _v22) = _kcisk_c_polarized_part1(n, _c1, _eps, _c, gseries, _c3, g2, _q1, _q2, _q3, _c4, _q4, _r1_2, _q5, _c5, beta, _c6, _c7, slope, sigma, _r1_64, _r1_8, _q10, p)
    _v29 = _kcisk_c_polarized_part2(_r1_128, _v22, _c1_, _g_, _v17, _v18, _q11, _d1_, e0, p, _v21, V0, _c8, _c2_, _r1_16, _z, e1, _q6, b1, _tsq_, _v15, _q7, _q8, _q9, n, _c9, _r1_8, sigma_a, n_a, tau_a, pol_a)
    return _v29 - _r1_8 * ((fast_div(fast_div(sigma_b, n_b), tau_b) * n_b) * pol_b)
end

@inline function _kcisk_c_restricted_part1(n, _c1, _c, _z, gseries, _c3, g2, _q1, _q2, _q3, _c4, _q4, _r1_2, _q5, _c5, beta, _c6, _c7, sigma, _r1_64, _r1_8, _q10, p, _r1_128, _q11, _c8, _r1_16)
    _v8 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_invcbrt(_u1)
                local _v3 = _c1 * _v2
                local e0 = _component_value(_c.lda_c_pw, _v3, _z)
                local _v4 = fast_inv(_u1)
                local _v5 = _math_poly(_v3, gseries)
                local _d2_ = _v4 * _v5
                local _v6 = _math_rpow(_u1, Val(-1), Val(6))
                local _v7 = 1 + _c3 * (_v6 * (g2 + _q1 * _v6 + _q2 * _v2))
                local _gp_ = _math_rpow(_u1, Val(2), Val(3))
                local _d1_ = fast_div(_math_rpow(_u1, Val(-1), Val(2)), _v7)
                local _den_ = _q3 * (_gp_ * _d1_) - e0^2
                local _c3_ = fast_div(_c4 * (e0 * _d2_) - _q4 * fast_div(_v4, _v7^2), _den_)
                local c3 = _r1_2 * _c3_
                local _c2_ = fast_div(_q5 * (e0 * _d1_) - _c5 * (_v2 * _v5), _den_)
                local c2 = _r1_2 * _c2_
                local b0 = _math_max(0, beta + _c6 * (_component_value(_c.lda_c_pw, _c7 * _v2, _z) * _v2))
                local _c1_ = _gp_ * _c3_
                return (_math_abs(c3), _math_abs(c2), e0, _d1_, b0, _math_rpow(_u1, Val(-8), Val(3)), fast_cbrt(_u1), _math_abs(e0), _c3_, _c1_, _c2_)
            end
        ), n
    )
    _v9 = _v8[1]
    _v10 = _v8[2]
    e0 = _v8[3]
    _d1_ = _v8[4]
    b0 = _v8[5]
    _v11 = _v8[6]
    _v12 = _v8[7]
    _v13 = _v8[8]
    _c3_ = _v8[9]
    _c1_ = _v8[10]
    _c2_ = _v8[11]
    _v14 = fast_div(sigma, n)
    _g_ = fast_div(_v14, n)
    _v15 = _g_^2
    _v16 = _r1_64 * (_v9 * _v15)
    _v17 = 1 + _r1_8 * (_v10 * _g_)
    _tsq_ = (sigma * _v11) * _v12
    _v19 = _math_through(
        @inline(
            function (_u18)
                local _L0_ = fast_log1p(_q10 * _u18)
                local L0 = p * _L0_
                local V0 = fast_inv(1 + L0)
                return (_L0_ * V0, V0)
            end
        ), fast_div(b0 * _tsq_, _v13)
    )
    _v20 = _v19[1]
    V0 = _v19[2]
    _v21 = _r1_128 * (_c3_ * _v15)
    _v22 = _math_select(_math_lt(_v16, _v17), _q11 * (_d1_ * _g_) - e0 * (p * _v20 + _v21), e0 * V0 - _c8 * (_c1_ * _g_))
    unp = _math_select(_math_lt(_v16, _v17), e0, 0) + fast_div(_v22, 1 + _r1_16 * (_c2_ * _g_) + _v21)
    return (_v14, unp)
end
@inline function _kcisk_c_restricted_part2(_rm1_16, _v14, tau, n, pol_a)
    _v23 = _rm1_16 * ((fast_div(_v14, tau) * n) * pol_a)
    return _v23
end
@inline function _math_total(_f::MathMGGA{:kcisk_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1, _c3, _c4, _c5, _c6, _c7, _c8, _r1_128, _r1_16, _r1_2, _r1_64, _r1_8, _rm1_16) = _math_constants(Val(:kcisk_c), _R)
    (; _q1, _q10, _q11, _q2, _q3, _q4, _q5, beta, g2, gseries, p) = _f.params
    _z = _p.z
    n = _p.n
    pol_a = _a.pol
    sigma = _p.sigma
    tau = _p.tau
    (_v14, unp) = _kcisk_c_restricted_part1(n, _c1, _c, _z, gseries, _c3, g2, _q1, _q2, _q3, _c4, _q4, _r1_2, _q5, _c5, beta, _c6, _c7, sigma, _r1_64, _r1_8, _q10, p, _r1_128, _q11, _c8, _r1_16)
    _v23 = _kcisk_c_restricted_part2(_rm1_16, _v14, tau, n, pol_a)
    return n * unp + _v23 + _v23
end

_math_shape(::MathMGGA{:kcisk_c}) = _ChannelsAndTotal()
kind(::MathMGGA{:kcisk_c}) = :correlation
