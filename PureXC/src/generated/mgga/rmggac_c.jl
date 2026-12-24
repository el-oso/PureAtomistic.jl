# Written by gen/convert.jl from math/mgga/rmggac_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:rmggac_c}) = Val(:rmggac_c)
_math_external(::Val{:rmggac_c}) = ()
_math_defaults(::Val{:rmggac_c}, ::Type{Float64}) = (;)
_math_defaults(::Val{:rmggac_c}, ::Type{Float32}) = (;)
_math_defaults(::Val{:rmggac_c}, ::Type{BigFloat}) = (;)
_math_constants(::Val{:rmggac_c}, ::Type{Float64}) = (; _c1 = 0.07001971296128717, _c2 = 0.07787942097800157, _rm1_4 = -0.25, _c3 = 0.01337674177213005, _c4 = -0.0285764, b1c = 0.0285764, Gz = 2.363, _r1_2 = 0.5, _r1_8 = 0.125, _c7 = 0.3482823064697813, gamma1 = 0.08, _c9 = 0.00783635189557008, _c10 = 0.05321885200828359, _c11 = 0.0028322462090795905, _c12 = -257.3117475433186, _c13 = -257.30918915441765, _c14 = 257.30918915441765, _c15 = 2.179387300011471, _c16 = 0.003886375, _c17 = 0.1596565560248508, _c18 = -32.16396844291482, _c19 = -32.16364864430221, _c20 = 32.16364864430221, _c21 = 0.5448468250028677, gamma0 = 0.031091)
_math_constants(::Val{:rmggac_c}, ::Type{Float32}) = (; _c1 = 0.070019715f0, _c2 = 0.07787942f0, _rm1_4 = -0.25f0, _c3 = 0.013376742f0, _c4 = -0.0285764f0, b1c = 0.0285764f0, Gz = 2.363f0, _r1_2 = 0.5f0, _r1_8 = 0.125f0, _c7 = 0.3482823f0, gamma1 = 0.08f0, _c9 = 0.007836352f0, _c10 = 0.053218853f0, _c11 = 0.0028322462f0, _c12 = -257.31174f0, _c13 = -257.3092f0, _c14 = 257.3092f0, _c15 = 2.1793873f0, _c16 = 0.003886375f0, _c17 = 0.15965655f0, _c18 = -32.163967f0, _c19 = -32.16365f0, _c20 = 32.16365f0, _c21 = 0.54484683f0, gamma0 = 0.031091f0)
_math_constants(::Val{:rmggac_c}, ::Type{BigFloat}) = (; _c1 = big"7.001971296128717497194022557183967331633710399896830176866928262013878037260264e-02", _c2 = big"7.787942097800157749251824319129011890738505035755082938884314691658637573368226e-02", _rm1_4 = big"-2.5e-01", _c3 = big"1.337674177213004989301080826570949562028564572009581560607040859618324057985144e-02", _c4 = big"-2.857639999999999999999999999999999999999999999999999999999999999999999999999991e-02", b1c = big"0.0285764", Gz = big"2.363", _r1_2 = big"5e-01", _r1_8 = big"1.25e-01", _c7 = big"3.482823064697813275702400775822665307609808007554817148981346428090494468492078e-01", gamma1 = big"0.08", _c9 = big"7.836351895570079870330401745600996942122068016998338585208029463203612554107149e-03", _c10 = big"5.321885200828359362056802845674331043123532480926075393098309588671146731006094e-02", _c11 = big"2.832246209079590685910926048013136617860775177251343543229774487196884683429478e-03", _c12 = big"-2.573117475433185689657607229667612859069454464118649826563460048281985820412273e+02", _c13 = big"-2.573091891544176771412949084944196069602135666269981666720272747740503682737784e+02", _c14 = big"2.573091891544176771412949084944196069602135666269981666720272747740503682737784e+02", _c15 = big"2.179387300011470989372994110579197095108421050481520418976833639634359746587936e+00", _c16 = big"3.886375e-03", _c17 = big"1.596565560248507808617040853702299312937059744277822617929492876601344019301839e-01", _c18 = big"-3.216396844291482112072009037084516073836818080148312283204325060352482275515341e+01", _c19 = big"-3.21636486443022096426618635618024508700266958283747708340034093467562960342223e+01", _c20 = big"3.21636486443022096426618635618024508700266958283747708340034093467562960342223e+01", _c21 = big"5.448468250028677473432485276447992737771052626203801047442084099085899366469841e-01", gamma0 = big"0.031091")

@inline function _math_construct(::Val{:rmggac_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathMGGA{:rmggac_c, _T, _P}(_q, (; lda_c_pw_mod = lda_c_pw_mod(_P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _rmggac_c_polarized_part1(n, _c1, _c2, sigma, _rm1_4, _c3, _c4, b1c, _z, Gz, _r1_2, tau, _r1_8, _c7, gamma1, _c9, _c10, _c11, _c, _p)
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _e0lda_ = fast_inv(1 + _c1 * _math_rpow(_u1, Val(-1), Val(6)) + _c2 * fast_invcbrt(_u1))
                local w0 = _math_expm1(_e0lda_)
                return (_math_rpow(_u1, Val(-8), Val(3)), _math_expm1(-_e0lda_), _e0lda_, w0, _math_rpow(_u1, Val(-5), Val(3)), _math_rpow(_u1, Val(-7), Val(3)))
            end
        ), n
    )
    _v3 = _v2[1]
    _v4 = _v2[2]
    _e0lda_ = _v2[3]
    w0 = _v2[4]
    _v5 = _v2[5]
    _v6 = _v2[6]
    _v7 = sigma * _v3
    _v10 = _math_through(
        @inline(
            function (_u8)
                local _v9 = _rm1_4 * fast_log1p(_c3 * _u8)
                local ginf = _math_exp(_v9)
                local _om0_ = _math_expm1(_v9)
                return (ginf, _om0_)
            end
        ), _v7
    )
    ginf = _v10[1]
    _om0_ = _v10[2]
    e0lda = _c4 * _e0lda_
    _H0_ = fast_log1p(-w0 * _om0_)
    H0 = b1c * _H0_
    _v13 = _math_through(
        @inline(
            function (_u11)
                local _u11_upf = _u11.upf
                local _u11_umf = _u11.umf
                local _u11_up = _u11.up
                local _u11_um = _u11.um
                local _u11_zeta = _u11.zeta
                local Gc = (1 - Gz * (-1 + _r1_2 * (_math_rpow(_u11_upf, Val(4), Val(3)) + _math_rpow(_u11_umf, Val(4), Val(3))))) * (((_u11_up * _u11_um) * (1 + _u11_zeta^2 + _math_ipow(_u11_zeta, Val(4)))) * (1 + _math_ipow(_u11_zeta, Val(6))))
                local _v12 = _math_rpow(_u11_upf, Val(2), Val(3)) + _math_rpow(_u11_umf, Val(2), Val(3))
                return (Gc, _v12^3, _v12^2)
            end
        ), _z
    )
    Gc = _v13[1]
    _v14 = _v13[2]
    _v15 = _v13[3]
    e0 = _math_select(_math_lt(ginf, _r1_2), b1c * _math_log1p(ginf * _v4), e0lda + H0) * Gc
    _al_ = (tau - _r1_8 * fast_div(sigma, n)) * _v5
    al = _c7 * _al_
    _g_ = fast_div(_al_, gamma1 + al + _c9 * _v7)
    _f2_ = _math_through(
        @inline(
            function (_u16)
                local _v17 = _u16^3
                local _f2_ = fast_div(_v17, 1 + _c10 * _v17 + _c11 * _math_ipow(_u16, Val(6)))
                return _f2_
            end
        ), _g_
    )
    _v18 = _component_per_particle(_c.lda_c_pw_mod, _p)
    return (_v6, _v14, _v15, e0, _f2_, _v18)
end
@inline function _rmggac_c_polarized_part2(_v18, _v14, _c14, _c12, _c13, sigma, _v6, _v15, _rm1_4, _c15, _c16, _r1_2)
    _v20 = _math_through(
        @inline(
            function (_u19)
                local _A_ = fast_inv(_math_expm1(_c12 * _u19))
                local w1 = _math_expm1(_c13 * _u19)
                return (_A_, _math_expm1(_c14 * _u19), w1)
            end
        ), fast_div(_v18, _v14)
    )
    _A_ = _v20[1]
    _v21 = _v20[2]
    w1 = _v20[3]
    _v24 = _math_through(
        @inline(
            function (_u22)
                local _v23 = _rm1_4 * _math_log1p(_c15 * _u22)
                local gt = _math_exp(_v23)
                local _omt_ = _math_expm1(_v23)
                return (gt, _omt_)
            end
        ), _A_ * fast_div(sigma * _v6, _v15)
    )
    gt = _v24[1]
    _omt_ = _v24[2]
    _H1_ = _v14 * _math_log1p(-w1 * _omt_)
    H1 = _c16 * _H1_
    e1 = _math_select(_math_lt(gt, _r1_2), _c16 * (_v14 * _math_log1p(gt * _v21)), _v18 + H1)
    return e1
end
@inline function _math_total(_f::MathMGGA{:rmggac_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; Gz, _c1, _c10, _c11, _c12, _c13, _c14, _c15, _c16, _c17, _c2, _c3, _c4, _c7, _c9, _r1_2, _r1_8, _rm1_4, b1c, gamma1) = _math_constants(Val(:rmggac_c), _R)
    _z = _p.z
    n = _p.n
    sigma = _p.sigma
    tau = _p.tau
    (_v6, _v14, _v15, e0, _f2_, _v18) = _rmggac_c_polarized_part1(n, _c1, _c2, sigma, _rm1_4, _c3, _c4, b1c, _z, Gz, _r1_2, tau, _r1_8, _c7, gamma1, _c9, _c10, _c11, _c, _p)
    e1 = _rmggac_c_polarized_part2(_v18, _v14, _c14, _c12, _c13, sigma, _v6, _v15, _rm1_4, _c15, _c16, _r1_2)
    return n * (e0 * (1 - _c17 * _f2_) + _c17 * (e1 * _f2_))
end

@inline function _rmggac_c_restricted_part1(n, _c1, _c2, sigma, _rm1_4, _c3, _c4, b1c, _r1_2, tau, _r1_8, _c7, gamma1, _c9, _c10, _c11, _c, _p, _c20, _c18, _c19)
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _e0lda_ = fast_inv(1 + _c1 * _math_rpow(_u1, Val(-1), Val(6)) + _c2 * fast_invcbrt(_u1))
                local w0 = _math_expm1(_e0lda_)
                return (_math_rpow(_u1, Val(-8), Val(3)), _math_expm1(-_e0lda_), _e0lda_, w0, _math_rpow(_u1, Val(-5), Val(3)), _math_rpow(_u1, Val(-7), Val(3)))
            end
        ), n
    )
    _v3 = _v2[1]
    _v4 = _v2[2]
    _e0lda_ = _v2[3]
    w0 = _v2[4]
    _v5 = _v2[5]
    _v6 = _v2[6]
    _v7 = sigma * _v3
    _v10 = _math_through(
        @inline(
            function (_u8)
                local _v9 = _rm1_4 * fast_log1p(_c3 * _u8)
                local ginf = _math_exp(_v9)
                local _om0_ = _math_expm1(_v9)
                return (ginf, _om0_)
            end
        ), _v7
    )
    ginf = _v10[1]
    _om0_ = _v10[2]
    e0lda = _c4 * _e0lda_
    _H0_ = fast_log1p(-w0 * _om0_)
    H0 = b1c * _H0_
    e0 = _math_select(_math_lt(ginf, _r1_2), b1c * _math_log1p(ginf * _v4), e0lda + H0)
    _al_ = (tau - _r1_8 * fast_div(sigma, n)) * _v5
    al = _c7 * _al_
    _g_ = fast_div(_al_, gamma1 + al + _c9 * _v7)
    _f2_ = _math_through(
        @inline(
            function (_u11)
                local _v12 = _u11^3
                local _f2_ = fast_div(_v12, 1 + _c10 * _v12 + _c11 * _math_ipow(_u11, Val(6)))
                return _f2_
            end
        ), _g_
    )
    _v13 = _component_per_particle(_c.lda_c_pw_mod, _p)
    _v15 = _math_through(
        @inline(
            function (_u14)
                local _A_ = fast_inv(_math_expm1(_c18 * _u14))
                local w1 = _math_expm1(_c19 * _u14)
                return (_A_, _math_expm1(_c20 * _u14), w1)
            end
        ), _v13
    )
    _A_ = _v15[1]
    _v16 = _v15[2]
    w1 = _v15[3]
    return (_v6, e0, _f2_, _v13, _A_, _v16, w1)
end
@inline function _rmggac_c_restricted_part2(_A_, sigma, _v6, _rm1_4, _c21, w1, gamma0, _r1_2, _v16, _v13)
    _v19 = _math_through(
        @inline(
            function (_u17)
                local _v18 = _rm1_4 * _math_log1p(_c21 * _u17)
                local gt = _math_exp(_v18)
                local _omt_ = _math_expm1(_v18)
                return (gt, _omt_)
            end
        ), _A_ * (sigma * _v6)
    )
    gt = _v19[1]
    _omt_ = _v19[2]
    _H1_ = _math_log1p(-w1 * _omt_)
    H1 = gamma0 * _H1_
    e1 = _math_select(_math_lt(gt, _r1_2), gamma0 * _math_log1p(gt * _v16), _v13 + H1)
    return e1
end
@inline function _math_total(_f::MathMGGA{:rmggac_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1, _c10, _c11, _c17, _c18, _c19, _c2, _c20, _c21, _c3, _c4, _c7, _c9, _r1_2, _r1_8, _rm1_4, b1c, gamma0, gamma1) = _math_constants(Val(:rmggac_c), _R)
    n = _p.n
    sigma = _p.sigma
    tau = _p.tau
    (_v6, e0, _f2_, _v13, _A_, _v16, w1) = _rmggac_c_restricted_part1(n, _c1, _c2, sigma, _rm1_4, _c3, _c4, b1c, _r1_2, tau, _r1_8, _c7, gamma1, _c9, _c10, _c11, _c, _p, _c20, _c18, _c19)
    e1 = _rmggac_c_restricted_part2(_A_, sigma, _v6, _rm1_4, _c21, w1, gamma0, _r1_2, _v16, _v13)
    return n * (e0 * (1 - _c17 * _f2_) + _c17 * (e1 * _f2_))
end

_math_shape(::MathMGGA{:rmggac_c}) = _ReducedTotal()
kind(::MathMGGA{:rmggac_c}) = :correlation
