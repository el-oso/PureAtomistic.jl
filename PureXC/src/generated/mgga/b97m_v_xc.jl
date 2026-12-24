# Written by gen/convert.jl from math/mgga/b97m_v_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:b97m_v_xc}) = Val(:b97m_v_xc)
_math_external(::Val{:b97m_v_xc}) = ()
_math_defaults(::Val{:b97m_v_xc}, ::Type{Float64}) = (; gos = 0.006, gss = 0.2, gx = 0.004, cop = (1.0, 1.573, -6.298, 2.535, -6.427), css = (1.0, -1.855, -5.668, -20.497, -20.364), cx = (1.0, 1.308, 1.901, 0.416, 3.07), iop = (0, 0, 0, 1, 3), iss = (0, 0, 1, 3, 4), ix = (0, 0, 0, 1, 1), jop = (0, 1, 3, 0, 2), jss = (0, 2, 0, 2, 2), jx = (0, 1, 2, 0, 1))
_math_defaults(::Val{:b97m_v_xc}, ::Type{Float32}) = (; gos = 0.006f0, gss = 0.2f0, gx = 0.004f0, cop = (1.0f0, 1.573f0, -6.298f0, 2.535f0, -6.427f0), css = (1.0f0, -1.855f0, -5.668f0, -20.497f0, -20.364f0), cx = (1.0f0, 1.308f0, 1.901f0, 0.416f0, 3.07f0), iop = (0, 0, 0, 1, 3), iss = (0, 0, 1, 3, 4), ix = (0, 0, 0, 1, 1), jop = (0, 1, 3, 0, 2), jss = (0, 2, 0, 2, 2), jx = (0, 1, 2, 0, 1))
_math_defaults(::Val{:b97m_v_xc}, ::Type{BigFloat}) = (; gos = big"0.006", gss = big"0.2", gx = big"0.004", cop = (big"1.000", big"1.573", big"-6.298", big"2.535", big"-6.427"), css = (big"1.000", big"-1.855", big"-5.668", big"-20.497", big"-20.364"), cx = (big"1.000", big"1.308", big"1.901", big"0.416", big"3.070"), iop = (0, 0, 0, 1, 3), iss = (0, 0, 1, 3, 4), ix = (0, 0, 0, 1, 1), jop = (0, 1, 3, 0, 2), jss = (0, 2, 0, 2, 2), jx = (0, 1, 2, 0, 1))
_math_constants(::Val{:b97m_v_xc}, ::Type{Float64}) = (; ctf = 4.557799872345597, _c2 = -0.9305257363491001, _c3 = 14.470112624043852, _c4 = 5.039684199579493, _c5 = 0.01, _r1_2 = 0.5, _c6 = 1.5874010519681996)
_math_constants(::Val{:b97m_v_xc}, ::Type{Float32}) = (; ctf = 4.5578f0, _c2 = -0.9305257f0, _c3 = 14.470113f0, _c4 = 5.0396843f0, _c5 = 0.01f0, _r1_2 = 0.5f0, _c6 = 1.587401f0)
_math_constants(::Val{:b97m_v_xc}, ::Type{BigFloat}) = (; ctf = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c2 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c3 = big"1.447011262404385234676444120620629336564017325073488550104319472959859596896454e+01", _c4 = big"5.039684199579492659068842429112913402281005858806031920327900448621198706055825e+00", _c5 = big"0.01", _r1_2 = big"5e-01", _c6 = big"1.587401051968199474751705639272308260391493327899853009808285761825216505624223e+00")

@inline function _math_construct(::Val{:b97m_v_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c6, _r1_2) = _math_constants(Val(:b97m_v_xc), _R)
    (; gos) = _q
    _q1 = _r1_2 * gos
    _q2 = _c6 * gos
    return MathMGGA{:b97m_v_xc, _T, _P}((; _q..., _q1, _q2), (; lda_c_pw_mod = lda_c_pw_mod(_P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:b97m_v_xc}, _s::MathChannel)
    _c = _f.components
    _R = _math_type(_s.n)
    (; _c2, ctf) = _math_constants(Val(:b97m_v_xc), _R)
    (; css, cx, gss, gx) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    tau_s = _s.tau
    _v2 = _math_through(@inline((_u1) -> (_math_rpow(_u1, Val(4), Val(3)), _math_rpow(_u1, Val(-5), Val(3)), _math_rpow(_u1, Val(-8), Val(3)), _component_same(_c.lda_c_pw_mod, _u1))), n_s)
    _v3 = _v2[1]
    _v4 = _v2[2]
    _v5 = _v2[3]
    _v6 = _v2[4]
    _v7 = tau_s * _v4
    w_s = fast_div(ctf - _v7, ctf + _v7)
    _v8 = sigma_s * _v5
    _ux_s_ = fast_div(_v8, 1 + gx * _v8)
    ux_s = gx * _ux_s_
    _v9 = _math_sum(@inline((cx, ix, jx) -> (cx * _math_ipow(w_s, ix)) * _math_ipow(ux_s, jx)), cx, (Val(0), Val(0), Val(0), Val(1), Val(1)), (Val(0), Val(1), Val(2), Val(0), Val(1)))
    _uc_s_ = fast_div(_v8, 1 + gss * _v8)
    uc_s = gss * _uc_s_
    _v10 = _math_sum(@inline((css, iss, jss) -> (css * _math_ipow(w_s, iss)) * _math_ipow(uc_s, jss)), css, (Val(0), Val(0), Val(1), Val(3), Val(4)), (Val(0), Val(2), Val(0), Val(2), Val(2)))
    ess_s = _component_channel_of(_s, _v6) * _v10
    return (; energy = _c2 * (_v3 * _v9), ess = ess_s, _same_lda_c_pw_mod = _v6)
end

@inline function _math_total(_f::MathMGGA{:b97m_v_xc}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; ctf) = _math_constants(Val(:b97m_v_xc), _R)
    (; _q1, cop) = _f.params
    _same_lda_c_pw_mod_a = _a._same_lda_c_pw_mod
    _same_lda_c_pw_mod_b = _b._same_lda_c_pw_mod
    ess_a = _a.ess
    ess_b = _b.ess
    n_a = _p.a.n
    n_b = _p.b.n
    sigma_a = _p.a.sigma
    sigma_b = _p.b.sigma
    tau_a = _p.a.tau
    tau_b = _p.b.tau
    eos = _component_opposite(_c.lda_c_pw_mod, _p, _same_lda_c_pw_mod_a, _same_lda_c_pw_mod_b)
    _v1 = tau_a * _math_rpow(n_a, Val(-5), Val(3))
    _v2 = tau_b * _math_rpow(n_b, Val(-5), Val(3))
    _v3 = ctf * (_v1 + _v2)
    _v4 = _v1 * _v2
    wop = fast_div(_v3 - 2 * _v4, _v3 + 2 * _v4)
    _xav2_ = sigma_a * _math_rpow(n_a, Val(-8), Val(3)) + sigma_b * _math_rpow(n_b, Val(-8), Val(3))
    _uop_ = fast_div(_xav2_, 1 + _q1 * _xav2_)
    uop = _q1 * _uop_
    _v5 = _math_sum(@inline((cop, iop, jop) -> (cop * _math_ipow(wop, iop)) * _math_ipow(uop, jop)), cop, (Val(0), Val(0), Val(0), Val(1), Val(3)), (Val(0), Val(1), Val(3), Val(0), Val(2)))
    return ess_a + ess_b + eos * _v5
end

@inline function _math_total(_f::MathMGGA{:b97m_v_xc}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c3, _c4) = _math_constants(Val(:b97m_v_xc), _R)
    (; _q2, cop) = _f.params
    _same_lda_c_pw_mod_a = _a._same_lda_c_pw_mod
    ess_a = _a.ess
    n = _p.n
    sigma = _p.sigma
    tau = _p.tau
    eos = _component_opposite(_c.lda_c_pw_mod, _p, _same_lda_c_pw_mod_a, _same_lda_c_pw_mod_a)
    wop = _math_through(
        @inline(
            function (_u1)
                local _v2 = _c3 * _u1
                local _v3 = _u1^2
                local wop = fast_div(_v2 - _c4 * _v3, _v2 + _c4 * _v3)
                return wop
            end
        ), tau * _math_rpow(n, Val(-5), Val(3))
    )
    _xav2_ = sigma * _math_rpow(n, Val(-8), Val(3))
    _uop_ = fast_div(_xav2_, 1 + _q2 * _xav2_)
    uop = _q2 * _uop_
    _v4 = _math_sum(@inline((cop, iop, jop) -> (cop * _math_ipow(wop, iop)) * _math_ipow(uop, jop)), cop, (Val(0), Val(0), Val(0), Val(1), Val(3)), (Val(0), Val(1), Val(3), Val(0), Val(2)))
    return 2 * ess_a + eos * _v4
end

_math_shape(::MathMGGA{:b97m_v_xc}) = _ChannelsAndTotal()
kind(::MathMGGA{:b97m_v_xc}) = :exchange_correlation

@inline function nonlocal_term(_f::MathMGGA{:b97m_v_xc, _T, _P}) where {_T, _P}
    _R = _P
    (; _c5) = _math_constants(Val(:b97m_v_xc), _R)
    return VV10Correlation{_T}(6, _c5, 1.0e-15)
end
