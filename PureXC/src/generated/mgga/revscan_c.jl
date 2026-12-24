# Written by gen/convert.jl from math/mgga/revscan_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:revscan_c}) = Val(:revscan_c)
_math_external(::Val{:revscan_c}) = ()
_math_defaults(::Val{:revscan_c}, ::Type{Float64}) = (; c1c = 1.131, c2c = 1.7, dc = 1.37)
_math_defaults(::Val{:revscan_c}, ::Type{Float32}) = (; c1c = 1.131f0, c2c = 1.7f0, dc = 1.37f0)
_math_defaults(::Val{:revscan_c}, ::Type{BigFloat}) = (; c1c = big"1.131", c2c = big"1.7", dc = big"1.37")
_math_constants(::Val{:revscan_c}, ::Type{Float64}) = (; _c1 = 0.06203504908994, _c2 = 0.11029831728191332, _c3 = 0.05216429234449999, _c4 = 0.10342483384274798, Gz = 2.363, _r1_2 = 0.5, _c6 = -257.3117475433186, _rm1_4 = -0.25, _c7 = 4.358745243416295, _rm1_8 = -0.125, _c8 = 23.748325121255224, _rm1_2 = -0.5, _c9 = 0.0038863363587068617, _c10 = 257.3117475433186, _r1_8 = 0.125, _c11 = 4.557799872345597, _r999_1000 = 0.999, _r1001_1000 = 1.001, _c12 = 0.0267534835442601, _c13 = 0.000894686102191245, _c14 = -0.030197, b1c = 0.030197, _c16 = 1.435617000094096, _c17 = -32.16396844291482, _c18 = 1.0896863108540737, _c19 = 1.4842703200784515, gamma = 0.031090690869654894, _c21 = 32.16396844291482)
_math_constants(::Val{:revscan_c}, ::Type{Float32}) = (; _c1 = 0.06203505f0, _c2 = 0.11029832f0, _c3 = 0.052164294f0, _c4 = 0.10342483f0, Gz = 2.363f0, _r1_2 = 0.5f0, _c6 = -257.31174f0, _rm1_4 = -0.25f0, _c7 = 4.358745f0, _rm1_8 = -0.125f0, _c8 = 23.748325f0, _rm1_2 = -0.5f0, _c9 = 0.0038863365f0, _c10 = 257.31174f0, _r1_8 = 0.125f0, _c11 = 4.5578f0, _r999_1000 = 0.999f0, _r1001_1000 = 1.001f0, _c12 = 0.026753483f0, _c13 = 0.0008946861f0, _c14 = -0.030197f0, b1c = 0.030197f0, _c16 = 1.435617f0, _c17 = -32.163967f0, _c18 = 1.0896863f0, _c19 = 1.4842703f0, gamma = 0.031090692f0, _c21 = 32.163967f0)
_math_constants(::Val{:revscan_c}, ::Type{BigFloat}) = (; _c1 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600353e-02", _c2 = big"1.102983172819133229635716111820949581549697863930710880535945350265575198974737e-01", _c3 = big"5.216429234449999548247020404525243603758162427279719489470153642217988103574225e-02", _c4 = big"1.034248338427479707788900957046055760607230752950101901028980926863198521783282e-01", Gz = big"2.363", _r1_2 = big"5e-01", _c6 = big"-2.573117475433185689657607229667612859069454464118649826563460048281985820412273e+02", _rm1_4 = big"-2.5e-01", _c7 = big"4.358745243416295142264294716343105354600316881073561792478092173830355232504122e+00", _rm1_8 = big"-1.25e-01", _c8 = big"2.374832512125522248903788416586742377179196996132431181398245912253769813823943e+01", _rm1_2 = big"-5e-01", _c9 = big"3.886336358706861879367607964091328658935280278623000933521831708240434953158367e-03", _c10 = big"2.573117475433185689657607229667612859069454464118649826563460048281985820412273e+02", _r1_8 = big"1.25e-01", _c11 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _r999_1000 = big"9.989999999999999999999999999999999999999999999999999999999999999999999999999994e-01", _r1001_1000 = big"1.001000000000000000000000000000000000000000000000000000000000000000000000000001e+00", _c12 = big"2.675348354426009978602161653141899124057129144019163121214081719236648115970289e-02", _c13 = big"8.946861021912449382829026626273514661922514155980465684489797886323058880700582e-04", _c14 = big"-3.019700000000000000000000000000000000000000000000000000000000000000000000000008e-02", b1c = big"0.030197", _c16 = big"1.435617000094095907971248329726859836115811192502957853904228765750460616602151e+00", _c17 = big"-3.216396844291482112072009037084516073836818080148312283204325060352482275515341e+01", _c18 = big"1.08968631085407378556607367908577633865007922026839044811952304345758880812603e+00", _c19 = big"1.484270320078451405564867760366713985736998122582769488373903695158606133639964e+00", gamma = big"3.109069086965489503494086371273062927148224222898400746817465366592347962526694e-02", _c21 = big"3.216396844291482112072009037084516073836818080148312283204325060352482275515341e+01")

@inline function _math_construct(::Val{:revscan_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; c1c, dc) = _q
    _q1 = -c1c
    _q2 = -dc
    return MathMGGA{:revscan_c, _T, _P}((; _q..., _q1, _q2), (; lda_c_pw_mod = lda_c_pw_mod(_P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _revscan_c_polarized_part1(n, _c1, _c2, _c3, _c4, _z, Gz, _r1_2, _c, _p, _c6, sigma, _rm1_4, _c7, _rm1_8, _c8, _rm1_2, _c9, _c10, tau, _r1_8, _c11, n_a, n_b, _r999_1000, _r1001_1000, _q1, c2c, _q2)
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_invcbrt(_u1)
                local _beta_ = fast_div(1 + _c1 * _v2, 1 + _c2 * _v2)
                local _e0lda_ = fast_inv(1 + _c3 * _math_rpow(_u1, Val(-1), Val(6)) + _c4 * _v2)
                local w0 = _math_expm1(_e0lda_)
                return (_beta_, _math_rpow(_u1, Val(-7), Val(3)), _math_rpow(_u1, Val(-8), Val(3)), _math_expm1(-_e0lda_), _e0lda_, w0)
            end
        ), n
    )
    _beta_ = _v3[1]
    _v4 = _v3[2]
    _v5 = _v3[3]
    _v6 = _v3[4]
    _e0lda_ = _v3[5]
    w0 = _v3[6]
    _v9 = _math_through(
        @inline(
            function (_u7)
                local _u7_upf = _u7.upf
                local _u7_umf = _u7.umf
                local _u7_up = _u7.up
                local _u7_um = _u7.um
                local _u7_zeta = _u7.zeta
                local _v8 = _math_rpow(_u7_upf, Val(2), Val(3)) + _math_rpow(_u7_umf, Val(2), Val(3))
                local Gc = (1 - Gz * (-1 + _r1_2 * (_math_rpow(_u7_upf, Val(4), Val(3)) + _math_rpow(_u7_umf, Val(4), Val(3))))) * (((_u7_up * _u7_um) * (1 + _u7_zeta^2 + _math_ipow(_u7_zeta, Val(4)))) * (1 + _math_ipow(_u7_zeta, Val(6))))
                return (_v8^2, _v8^3, Gc)
            end
        ), _z
    )
    _v10 = _v9[1]
    _v11 = _v9[2]
    Gc = _v9[3]
    _v12 = _component_per_particle(_c.lda_c_pw_mod, _p)
    _v13 = fast_div(_v12, _v11)
    w1 = _math_expm1(_c6 * _v13)
    _y1_ = fast_div(_beta_ * fast_div(sigma * _v4, _v10), w1)
    _v17 = _math_through(
        @inline(
            function (_u14)
                local _v15 = _rm1_4 * _math_log1p(_c7 * _u14)
                local _v16 = _rm1_8 * fast_log1p(_c8 * _u14^2)
                local _g1_ = _math_exp(_v15) + _math_exp(_v16)
                local _om1_ = _math_expm1(_v15) + _math_expm1(_v16)
                return (_g1_, _om1_)
            end
        ), _y1_
    )
    _g1_ = _v17[1]
    _om1_ = _v17[2]
    g1 = _r1_2 * _g1_
    _H1_ = _v11 * _math_log1p(_rm1_2 * (w1 * _om1_))
    H1 = _c9 * _H1_
    e1 = _math_select(_math_lt(g1, _r1_2), _c9 * (_v11 * _math_log1p(_r1_2 * (_g1_ * _math_expm1(_c10 * _v13)))), _v12 + H1)
    al = fast_div(tau - _r1_8 * fast_div(sigma, n), _c11 * _math_rpow(n_a, Val(5), Val(3)) + _c11 * _math_rpow(n_b, Val(5), Val(3)))
    f = _math_through(
        @inline(
            function (_u18)
                local lo = _math_min(_u18, _r999_1000)
                local hi = _math_max(_u18, _r1001_1000)
                local _v19 = _math_exp(_math_select(_math_lt(_u18, 1), _q1 * fast_div(lo, 1 - lo), fast_div(c2c, 1 - hi)))
                local f = _math_select(_math_lt(_u18, 1), 1, _q2) * _v19
                return f
            end
        ), al
    )
    return (_v5, _v6, _e0lda_, w0, Gc, e1, f)
end
@inline function _revscan_c_polarized_part2(sigma, _v5, _rm1_4, _c12, _rm1_8, _c13, _r1_2, _c14, _e0lda_, _rm1_2, w0, b1c, _v6, Gc)
    _y0_ = sigma * _v5
    _v23 = _math_through(
        @inline(
            function (_u20)
                local _v21 = _rm1_4 * fast_log1p(_c12 * _u20)
                local _v22 = _rm1_8 * fast_log1p(_c13 * _u20^2)
                local _ginf_ = _math_exp(_v21) + _math_exp(_v22)
                local _om0_ = _math_expm1(_v21) + _math_expm1(_v22)
                return (_ginf_, _om0_)
            end
        ), _y0_
    )
    _ginf_ = _v23[1]
    _om0_ = _v23[2]
    ginf = _r1_2 * _ginf_
    e0lda = _c14 * _e0lda_
    _H0_ = fast_log1p(_rm1_2 * (w0 * _om0_))
    H0 = b1c * _H0_
    e0 = _math_select(_math_lt(ginf, _r1_2), b1c * _math_log1p(_r1_2 * (_ginf_ * _v6)), e0lda + H0) * Gc
    return e0
end
@inline function _math_total(_f::MathMGGA{:revscan_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; Gz, _c1, _c10, _c11, _c12, _c13, _c14, _c2, _c3, _c4, _c6, _c7, _c8, _c9, _r1001_1000, _r1_2, _r1_8, _r999_1000, _rm1_2, _rm1_4, _rm1_8, b1c) = _math_constants(Val(:revscan_c), _R)
    (; _q1, _q2, c2c) = _f.params
    _z = _p.z
    n = _p.n
    n_a = _p.a.n
    n_b = _p.b.n
    sigma = _p.sigma
    tau = _p.tau
    (_v5, _v6, _e0lda_, w0, Gc, e1, f) = _revscan_c_polarized_part1(n, _c1, _c2, _c3, _c4, _z, Gz, _r1_2, _c, _p, _c6, sigma, _rm1_4, _c7, _rm1_8, _c8, _rm1_2, _c9, _c10, tau, _r1_8, _c11, n_a, n_b, _r999_1000, _r1001_1000, _q1, c2c, _q2)
    e0 = _revscan_c_polarized_part2(sigma, _v5, _rm1_4, _c12, _rm1_8, _c13, _r1_2, _c14, _e0lda_, _rm1_2, w0, b1c, _v6, Gc)
    return n * (e1 + f * (e0 - e1))
end

@inline function _revscan_c_restricted_part1(n, _c1, _c2, _c16, _c3, _c4, _c, _p, _c17, sigma, _rm1_4, _c18, _rm1_8, _c19, _r1_2, _rm1_2, gamma, _c21, tau, _r1_8, _r999_1000, _r1001_1000, _q1, c2c, _q2, _c12, _c13)
    _v4 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_invcbrt(_u1)
                local _beta_ = fast_div(1 + _c1 * _v2, 1 + _c2 * _v2)
                local _v3 = _c16 * _math_rpow(_u1, Val(5), Val(3))
                local _e0lda_ = fast_inv(1 + _c3 * _math_rpow(_u1, Val(-1), Val(6)) + _c4 * _v2)
                local w0 = _math_expm1(_e0lda_)
                return (_beta_, _math_rpow(_u1, Val(-7), Val(3)), _v3 + _v3, _math_rpow(_u1, Val(-8), Val(3)), _math_expm1(-_e0lda_), _e0lda_, w0)
            end
        ), n
    )
    _beta_ = _v4[1]
    _v5 = _v4[2]
    _v6 = _v4[3]
    _v7 = _v4[4]
    _v8 = _v4[5]
    _e0lda_ = _v4[6]
    w0 = _v4[7]
    _v9 = _component_per_particle(_c.lda_c_pw_mod, _p)
    w1 = _math_expm1(_c17 * _v9)
    _y1_ = fast_div(_beta_ * (sigma * _v5), w1)
    _v13 = _math_through(
        @inline(
            function (_u10)
                local _v11 = _rm1_4 * _math_log1p(_c18 * _u10)
                local _v12 = _rm1_8 * fast_log1p(_c19 * _u10^2)
                local _g1_ = _math_exp(_v11) + _math_exp(_v12)
                local _om1_ = _math_expm1(_v11) + _math_expm1(_v12)
                return (_g1_, _om1_)
            end
        ), _y1_
    )
    _g1_ = _v13[1]
    _om1_ = _v13[2]
    g1 = _r1_2 * _g1_
    _H1_ = _math_log1p(_rm1_2 * (w1 * _om1_))
    H1 = gamma * _H1_
    e1 = _math_select(_math_lt(g1, _r1_2), gamma * _math_log1p(_r1_2 * (_g1_ * _math_expm1(_c21 * _v9))), _v9 + H1)
    al = fast_div(tau - _r1_8 * fast_div(sigma, n), _v6)
    f = _math_through(
        @inline(
            function (_u14)
                local lo = _math_min(_u14, _r999_1000)
                local hi = _math_max(_u14, _r1001_1000)
                local _v15 = _math_exp(_math_select(_math_lt(_u14, 1), _q1 * fast_div(lo, 1 - lo), fast_div(c2c, 1 - hi)))
                local f = _math_select(_math_lt(_u14, 1), 1, _q2) * _v15
                return f
            end
        ), al
    )
    _y0_ = sigma * _v7
    _v19 = _math_through(
        @inline(
            function (_u16)
                local _v17 = _rm1_4 * fast_log1p(_c12 * _u16)
                local _v18 = _rm1_8 * fast_log1p(_c13 * _u16^2)
                local _ginf_ = _math_exp(_v17) + _math_exp(_v18)
                local _om0_ = _math_expm1(_v17) + _math_expm1(_v18)
                return (_ginf_, _om0_)
            end
        ), _y0_
    )
    _ginf_ = _v19[1]
    _om0_ = _v19[2]
    return (_v8, _e0lda_, w0, e1, f, _ginf_, _om0_)
end
@inline function _revscan_c_restricted_part2(_r1_2, _ginf_, _c14, _e0lda_, _rm1_2, w0, _om0_, b1c, _v8)
    ginf = _r1_2 * _ginf_
    e0lda = _c14 * _e0lda_
    _H0_ = fast_log1p(_rm1_2 * (w0 * _om0_))
    H0 = b1c * _H0_
    e0 = _math_select(_math_lt(ginf, _r1_2), b1c * _math_log1p(_r1_2 * (_ginf_ * _v8)), e0lda + H0)
    return e0
end
@inline function _math_total(_f::MathMGGA{:revscan_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1, _c12, _c13, _c14, _c16, _c17, _c18, _c19, _c2, _c21, _c3, _c4, _r1001_1000, _r1_2, _r1_8, _r999_1000, _rm1_2, _rm1_4, _rm1_8, b1c, gamma) = _math_constants(Val(:revscan_c), _R)
    (; _q1, _q2, c2c) = _f.params
    n = _p.n
    sigma = _p.sigma
    tau = _p.tau
    (_v8, _e0lda_, w0, e1, f, _ginf_, _om0_) = _revscan_c_restricted_part1(n, _c1, _c2, _c16, _c3, _c4, _c, _p, _c17, sigma, _rm1_4, _c18, _rm1_8, _c19, _r1_2, _rm1_2, gamma, _c21, tau, _r1_8, _r999_1000, _r1001_1000, _q1, c2c, _q2, _c12, _c13)
    e0 = _revscan_c_restricted_part2(_r1_2, _ginf_, _c14, _e0lda_, _rm1_2, w0, _om0_, b1c, _v8)
    return n * (e1 + f * (e0 - e1))
end

_math_shape(::MathMGGA{:revscan_c}) = _ReducedTotal()
kind(::MathMGGA{:revscan_c}) = :correlation
