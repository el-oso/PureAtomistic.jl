# Written by gen/convert.jl from math/mgga/rmggac_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:rmggac_c}) = Val(:rmggac_c)
_math_external(::Val{:rmggac_c}) = ()
_math_defaults(::Val{:rmggac_c}, ::Type{Float64}) = (;)
_math_defaults(::Val{:rmggac_c}, ::Type{Float32}) = (;)
_math_defaults(::Val{:rmggac_c}, ::Type{BigFloat}) = (;)
_math_constants(::Val{:rmggac_c}, ::Type{Float64}) = (; _c1 = 0.07001971296128717, _c2 = 0.07787942097800157, _c3 = 0.01337674177213005, _c4 = -0.0285764, _r1_2 = 0.5, b1c = 0.0285764, Gz = 2.363, _r1_8 = 0.125, _c7 = 0.3482823064697813, gamma1 = 0.08, _c9 = 0.00783635189557008, _c10 = 0.05321885200828359, _c11 = 0.0028322462090795905, _c12 = -257.3117475433186, _c13 = -257.30918915441765, _c14 = 2.179387300011471, _c15 = 0.003886375, _c16 = 0.1596565560248508, _c17 = -32.16396844291482, _c18 = -32.16364864430221, _c19 = 0.5448468250028677, gamma0 = 0.031091)
_math_constants(::Val{:rmggac_c}, ::Type{Float32}) = (; _c1 = 0.070019715f0, _c2 = 0.07787942f0, _c3 = 0.013376742f0, _c4 = -0.0285764f0, _r1_2 = 0.5f0, b1c = 0.0285764f0, Gz = 2.363f0, _r1_8 = 0.125f0, _c7 = 0.3482823f0, gamma1 = 0.08f0, _c9 = 0.007836352f0, _c10 = 0.053218853f0, _c11 = 0.0028322462f0, _c12 = -257.31174f0, _c13 = -257.3092f0, _c14 = 2.1793873f0, _c15 = 0.003886375f0, _c16 = 0.15965655f0, _c17 = -32.163967f0, _c18 = -32.16365f0, _c19 = 0.54484683f0, gamma0 = 0.031091f0)
_math_constants(::Val{:rmggac_c}, ::Type{BigFloat}) = (; _c1 = big"7.001971296128717497194022557183967331633710399896830176866928262013878037260264e-02", _c2 = big"7.787942097800157749251824319129011890738505035755082938884314691658637573368226e-02", _c3 = big"1.337674177213004989301080826570949562028564572009581560607040859618324057985144e-02", _c4 = big"-2.857639999999999999999999999999999999999999999999999999999999999999999999999991e-02", _r1_2 = big"5e-01", b1c = big"0.0285764", Gz = big"2.363", _r1_8 = big"1.25e-01", _c7 = big"3.482823064697813275702400775822665307609808007554817148981346428090494468492078e-01", gamma1 = big"0.08", _c9 = big"7.836351895570079870330401745600996942122068016998338585208029463203612554107149e-03", _c10 = big"5.321885200828359362056802845674331043123532480926075393098309588671146731006094e-02", _c11 = big"2.832246209079590685910926048013136617860775177251343543229774487196884683429478e-03", _c12 = big"-2.573117475433185689657607229667612859069454464118649826563460048281985820412273e+02", _c13 = big"-2.573091891544176771412949084944196069602135666269981666720272747740503682737784e+02", _c14 = big"2.179387300011470989372994110579197095108421050481520418976833639634359746587936e+00", _c15 = big"3.886375e-03", _c16 = big"1.596565560248507808617040853702299312937059744277822617929492876601344019301839e-01", _c17 = big"-3.216396844291482112072009037084516073836818080148312283204325060352482275515341e+01", _c18 = big"-3.21636486443022096426618635618024508700266958283747708340034093467562960342223e+01", _c19 = big"5.448468250028677473432485276447992737771052626203801047442084099085899366469841e-01", gamma0 = big"0.031091")

@inline function _math_construct(::Val{:rmggac_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathMGGA{:rmggac_c, _T, _P}(_q, (; lda_c_pw_mod = lda_c_pw_mod(_P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _rmggac_c_polarized_part1(n, _c1, _c2, sigma, _c3, _c4, _r1_2, b1c, _z, Gz, tau, _r1_8, _c7, gamma1, _c9, _c10, _c11, _c, _p, _c12, _c13)
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _e0lda_ = fast_inv(1 + _c1 * _math_rpow(_u1, Val(-1), Val(6)) + _c2 * fast_invcbrt(_u1))
                local w0 = _math_expm1(_e0lda_)
                return (_math_rpow(_u1, Val(-8), Val(3)), _e0lda_, w0, _math_rpow(_u1, Val(-5), Val(3)), _math_rpow(_u1, Val(-7), Val(3)))
            end
        ), n
    )
    _v3 = _v2[1]
    _e0lda_ = _v2[2]
    w0 = _v2[3]
    _v4 = _v2[4]
    _v5 = _v2[5]
    _q0_ = sigma * _v3
    _v8 = _math_through(
        @inline(
            function (_u6)
                local q0 = _c3 * _u6
                local _v7 = 1 + q0
                local ginf = _math_rpow(_v7, Val(-1), Val(4))
                local _om0_ = fast_div(_u6, (_v7 * (1 + ginf)) * (1 + _math_rpow(_v7, Val(-1), Val(2))))
                return (ginf, _om0_)
            end
        ), _q0_
    )
    ginf = _v8[1]
    _om0_ = _v8[2]
    e0lda = _c4 * _e0lda_
    _v9 = _math_select(_math_lt(ginf, _r1_2), 0, e0lda) + b1c * _math_log1p(_math_select(_math_lt(ginf, _r1_2), -fast_div(ginf * w0, 1 + w0), _c3 * (w0 * _om0_)))
    _v12 = _math_through(
        @inline(
            function (_u10)
                local _u10_upf = _u10.upf
                local _u10_umf = _u10.umf
                local _u10_up = _u10.up
                local _u10_um = _u10.um
                local _u10_zeta = _u10.zeta
                local Gc = (1 - Gz * (-1 + _r1_2 * (_math_rpow(_u10_upf, Val(4), Val(3)) + _math_rpow(_u10_umf, Val(4), Val(3))))) * (((_u10_up * _u10_um) * (1 + _u10_zeta^2 + _math_ipow(_u10_zeta, Val(4)))) * (1 + _math_ipow(_u10_zeta, Val(6))))
                local _v11 = _math_rpow(_u10_upf, Val(2), Val(3)) + _math_rpow(_u10_umf, Val(2), Val(3))
                return (Gc, _v11^3, _v11^2)
            end
        ), _z
    )
    Gc = _v12[1]
    _v13 = _v12[2]
    _v14 = _v12[3]
    e0 = _v9 * Gc
    _al_ = (tau - _r1_8 * fast_div(sigma, n)) * _v4
    al = _c7 * _al_
    _g_ = fast_div(_al_, gamma1 + al + _c9 * _q0_)
    _f2_ = _math_through(
        @inline(
            function (_u15)
                local _v16 = _u15^3
                local _f2_ = fast_div(_v16, 1 + _c10 * _v16 + _c11 * _math_ipow(_u15, Val(6)))
                return _f2_
            end
        ), _g_
    )
    _v17 = _component_per_particle(_c.lda_c_pw_mod, _p)
    _v19 = _math_through(
        @inline(
            function (_u18)
                local _A_ = fast_inv(_math_expm1(_c12 * _u18))
                local w1 = _math_expm1(_c13 * _u18)
                return (_A_, w1)
            end
        ), fast_div(_v17, _v13)
    )
    _A_ = _v19[1]
    return (_v5, _v13, _v14, e0, _f2_, _v17, _v19, _A_)
end
@inline function _rmggac_c_polarized_part2(_v19, _A_, sigma, _v5, _v14, _c14, _c15, _v13, _r1_2, _v17)
    w1 = _v19[2]
    _q1_ = _A_ * fast_div(sigma * _v5, _v14)
    _v22 = _math_through(
        @inline(
            function (_u20)
                local q1 = _c14 * _u20
                local _v21 = 1 + q1
                local gt = _math_rpow(_v21, Val(-1), Val(4))
                local _omt_ = fast_div(_u20, (_v21 * (1 + gt)) * (1 + _math_rpow(_v21, Val(-1), Val(2))))
                return (gt, _omt_)
            end
        ), _q1_
    )
    gt = _v22[1]
    _omt_ = _v22[2]
    _v23 = _c15 * (_v13 * _math_log1p(_math_select(_math_lt(gt, _r1_2), -fast_div(gt * w1, 1 + w1), _c14 * (w1 * _omt_))))
    e1 = _math_select(_math_lt(gt, _r1_2), 0, _v17) + _v23
    return e1
end
@inline function _math_total(_f::MathMGGA{:rmggac_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; Gz, _c1, _c10, _c11, _c12, _c13, _c14, _c15, _c16, _c2, _c3, _c4, _c7, _c9, _r1_2, _r1_8, b1c, gamma1) = _math_constants(Val(:rmggac_c), _R)
    _z = _p.z
    n = _p.n
    sigma = _p.sigma
    tau = _p.tau
    (_v5, _v13, _v14, e0, _f2_, _v17, _v19, _A_) = _rmggac_c_polarized_part1(n, _c1, _c2, sigma, _c3, _c4, _r1_2, b1c, _z, Gz, tau, _r1_8, _c7, gamma1, _c9, _c10, _c11, _c, _p, _c12, _c13)
    e1 = _rmggac_c_polarized_part2(_v19, _A_, sigma, _v5, _v14, _c14, _c15, _v13, _r1_2, _v17)
    return n * (e0 * (1 - _c16 * _f2_) + _c16 * (e1 * _f2_))
end

@inline function _rmggac_c_restricted_part1(n, _c1, _c2, sigma, _c3, _c4, _r1_2, b1c, tau, _r1_8, _c7, gamma1, _c9, _c10, _c11, _c, _p, _c17, _c18, _c19)
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _e0lda_ = fast_inv(1 + _c1 * _math_rpow(_u1, Val(-1), Val(6)) + _c2 * fast_invcbrt(_u1))
                local w0 = _math_expm1(_e0lda_)
                return (_math_rpow(_u1, Val(-8), Val(3)), _e0lda_, w0, _math_rpow(_u1, Val(-5), Val(3)), _math_rpow(_u1, Val(-7), Val(3)))
            end
        ), n
    )
    _v3 = _v2[1]
    _e0lda_ = _v2[2]
    w0 = _v2[3]
    _v4 = _v2[4]
    _v5 = _v2[5]
    _q0_ = sigma * _v3
    _v8 = _math_through(
        @inline(
            function (_u6)
                local q0 = _c3 * _u6
                local _v7 = 1 + q0
                local ginf = _math_rpow(_v7, Val(-1), Val(4))
                local _om0_ = fast_div(_u6, (_v7 * (1 + ginf)) * (1 + _math_rpow(_v7, Val(-1), Val(2))))
                return (ginf, _om0_)
            end
        ), _q0_
    )
    ginf = _v8[1]
    _om0_ = _v8[2]
    e0lda = _c4 * _e0lda_
    e0 = _math_select(_math_lt(ginf, _r1_2), 0, e0lda) + b1c * _math_log1p(_math_select(_math_lt(ginf, _r1_2), -fast_div(ginf * w0, 1 + w0), _c3 * (w0 * _om0_)))
    _al_ = (tau - _r1_8 * fast_div(sigma, n)) * _v4
    al = _c7 * _al_
    _g_ = fast_div(_al_, gamma1 + al + _c9 * _q0_)
    _f2_ = _math_through(
        @inline(
            function (_u9)
                local _v10 = _u9^3
                local _f2_ = fast_div(_v10, 1 + _c10 * _v10 + _c11 * _math_ipow(_u9, Val(6)))
                return _f2_
            end
        ), _g_
    )
    _v11 = _component_per_particle(_c.lda_c_pw_mod, _p)
    _v13 = _math_through(
        @inline(
            function (_u12)
                local _A_ = fast_inv(_math_expm1(_c17 * _u12))
                local w1 = _math_expm1(_c18 * _u12)
                return (_A_, w1)
            end
        ), _v11
    )
    _A_ = _v13[1]
    w1 = _v13[2]
    _q1_ = _A_ * (sigma * _v5)
    _v16 = _math_through(
        @inline(
            function (_u14)
                local q1 = _c19 * _u14
                local _v15 = 1 + q1
                local gt = _math_rpow(_v15, Val(-1), Val(4))
                local _omt_ = fast_div(_u14, (_v15 * (1 + gt)) * (1 + _math_rpow(_v15, Val(-1), Val(2))))
                return (gt, _omt_)
            end
        ), _q1_
    )
    gt = _v16[1]
    _omt_ = _v16[2]
    return (e0, _f2_, _v11, w1, gt, _omt_)
end
@inline function _rmggac_c_restricted_part2(gt, _r1_2, _v11, gamma0, w1, _c19, _omt_)
    e1 = _math_select(_math_lt(gt, _r1_2), 0, _v11) + gamma0 * _math_log1p(_math_select(_math_lt(gt, _r1_2), -fast_div(gt * w1, 1 + w1), _c19 * (w1 * _omt_)))
    return e1
end
@inline function _math_total(_f::MathMGGA{:rmggac_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1, _c10, _c11, _c16, _c17, _c18, _c19, _c2, _c3, _c4, _c7, _c9, _r1_2, _r1_8, b1c, gamma0, gamma1) = _math_constants(Val(:rmggac_c), _R)
    n = _p.n
    sigma = _p.sigma
    tau = _p.tau
    (e0, _f2_, _v11, w1, gt, _omt_) = _rmggac_c_restricted_part1(n, _c1, _c2, sigma, _c3, _c4, _r1_2, b1c, tau, _r1_8, _c7, gamma1, _c9, _c10, _c11, _c, _p, _c17, _c18, _c19)
    e1 = _rmggac_c_restricted_part2(gt, _r1_2, _v11, gamma0, w1, _c19, _omt_)
    return n * (e0 * (1 - _c16 * _f2_) + _c16 * (e1 * _f2_))
end

_math_shape(::MathMGGA{:rmggac_c}) = _ReducedTotal()
kind(::MathMGGA{:rmggac_c}) = :correlation
