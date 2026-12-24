# Written by gen/convert.jl from math/hyb/gas22_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:gas22_xc}) = Val(:gas22_xc)
_math_density(::Val{:gas22_xc}) = 1.0e-13
_math_external(::Val{:gas22_xc}) = ()
_math_defaults(::Val{:gas22_xc}, ::Type{Float64}) = (; asr = 0.15, co00 = 0.805124374375355, co20 = 7.98909430970845, co2x = -1.76098915061634, co60 = -7.54815900595292, co6x = 2.00093961824784, cs01 = 1.0, cs06 = -1.76643208454076, cs10 = -4.10753796482853, cs20 = -5.24218990333846, cs46 = 7.5380689617542, cx00 = 0.862139736374172, cx01 = 0.936993691972698, cx10 = 0.317533683085033, gs = 0.46914023462026644, gx = 0.003840616724010807, omega = 0.3)
_math_defaults(::Val{:gas22_xc}, ::Type{Float32}) = (; asr = 0.15f0, co00 = 0.8051244f0, co20 = 7.9890943f0, co2x = -1.7609892f0, co60 = -7.548159f0, co6x = 2.0009396f0, cs01 = 1.0f0, cs06 = -1.766432f0, cs10 = -4.1075377f0, cs20 = -5.24219f0, cs46 = 7.538069f0, cx00 = 0.86213976f0, cx01 = 0.9369937f0, cx10 = 0.31753367f0, gs = 0.46914023f0, gx = 0.0038406167f0, omega = 0.3f0)
_math_defaults(::Val{:gas22_xc}, ::Type{BigFloat}) = (; asr = big"0.15", co00 = big"0.805124374375355", co20 = big"7.98909430970845", co2x = big"-1.76098915061634", co60 = big"-7.54815900595292", co6x = big"2.00093961824784", cs01 = big"1.0", cs06 = big"-1.76643208454076", cs10 = big"-4.10753796482853", cs20 = big"-5.24218990333846", cs46 = big"7.5380689617542", cx00 = big"0.862139736374172", cx01 = big"0.936993691972698", cx10 = big"0.317533683085033", gs = big"0.46914023462026644", gx = big"0.003840616724010807", omega = big"0.3")
_math_constants(::Val{:gas22_xc}, ::Type{Float64}) = (; _c1 = 4.557799872345597, _c2 = -0.9305257363491001, _r1_2 = 0.5, _c3 = 0.7937005259840998, _c4 = 2.871234000188192, _c5 = 1.5874010519681996, _c6 = 0.01, _c7 = 7.795554179441508)
_math_constants(::Val{:gas22_xc}, ::Type{Float32}) = (; _c1 = 4.5578f0, _c2 = -0.9305257f0, _r1_2 = 0.5f0, _c3 = 0.7937005f0, _c4 = 2.871234f0, _c5 = 1.587401f0, _c6 = 0.01f0, _c7 = 7.795554f0)
_math_constants(::Val{:gas22_xc}, ::Type{BigFloat}) = (; _c1 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c2 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _r1_2 = big"5e-01", _c3 = big"7.937005259840997373758528196361541301957466639499265049041428809126082528121116e-01", _c4 = big"2.871234000188191815942496659453719672231622385005915707808457531500921233204302e+00", _c5 = big"1.587401051968199474751705639272308260391493327899853009808285761825216505624223e+00", _c6 = big"0.01", _c7 = big"7.795554179441507917926941835599713488031224591678111889624624951577321034719946e+00")

@inline function _math_construct(::Val{:gas22_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c7) = _math_constants(Val(:gas22_xc), _R)
    (; asr, cs01, cs06, cs46, cx01, gs, gx, omega) = _q
    _q1 = omega / _c7
    _q2 = cx01 * gx
    _q3 = cs01 * gs
    _q4 = cs06 * gs^6
    _q5 = cs46 * gs^6
    _q6 = -(1 - asr)
    return MathMGGA{:gas22_xc, _T, _P}((; _q..., _q1, _q2, _q3, _q4, _q5, _q6), (; lda_c_pw_mod = lda_c_pw_mod(_P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:gas22_xc}, _s::MathChannel)
    _c = _f.components
    _R = _math_type(_s.n)
    (; _c1, _c2) = _math_constants(Val(:gas22_xc), _R)
    (; _q1, _q2, _q3, _q4, _q5, cs10, cs20, cx00, cx10, gs, gx) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    tau_s = _s.tau
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _r_s_ = fast_invcbrt(_u1)
                local r_s = _q1 * _r_s_
                local att_s = attenuation_erf(r_s)
                return (_math_rpow(_u1, Val(4), Val(3)), att_s, _math_rpow(_u1, Val(-8), Val(3)), _math_rpow(_u1, Val(5), Val(3)), _component_same(_c.lda_c_pw_mod, _u1))
            end
        ), n_s
    )
    _v3 = _v2[1]
    att_s = _v2[2]
    _v4 = _v2[3]
    _v5 = _v2[4]
    _v6 = _v2[5]
    _v7 = sigma_s * _v4
    _ux_s_ = fast_div(_v7, 1 + gx * _v7)
    _v8 = _c1 * _v5
    w_s = fast_div(_v8 - tau_s, _v8 + tau_s)
    Fx_s = att_s * (cx00 + _q2 * _ux_s_ + cx10 * w_s)
    _uc_s_ = fast_div(_v7, 1 + gs * _v7)
    _v9 = _math_ipow(_uc_s_, Val(6))
    Fc_s = _q3 * _uc_s_ + cs10 * w_s + cs20 * w_s^2 + _q4 * _v9 + _q5 * (_math_ipow(w_s, Val(4)) * _v9)
    ess_s = _component_channel_of(_s, _v6) * Fc_s
    return (; energy = _c2 * (_v3 * Fx_s), ess = ess_s, _same_lda_c_pw_mod = _v6)
end

@inline function _math_total(_f::MathMGGA{:gas22_xc}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1, _c3, _r1_2) = _math_constants(Val(:gas22_xc), _R)
    (; co00, co20, co2x, co60, co6x) = _f.params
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
    _tr_ = _c1 * fast_div(_math_rpow(n_a, Val(5), Val(3)), tau_a) + _c1 * fast_div(_math_rpow(n_b, Val(5), Val(3)), tau_b)
    tr = _r1_2 * _tr_
    wo = fast_div(-1 + tr, 1 + tr)
    _v1 = wo^2
    _v2 = _math_ipow(wo, Val(6))
    _xo_ = fast_cbrt(sigma_a * _math_rpow(n_a, Val(-8), Val(3)) + sigma_b * _math_rpow(n_b, Val(-8), Val(3)))
    Fo = co00 + co20 * _v1 + co60 * _v2 + _c3 * ((co6x * _v2 + co2x * _v1) * _xo_)
    return ess_a + ess_b + eos * Fo
end

@inline function _math_total(_f::MathMGGA{:gas22_xc}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c3, _c4, _c5, _r1_2) = _math_constants(Val(:gas22_xc), _R)
    (; co00, co20, co2x, co60, co6x) = _f.params
    _same_lda_c_pw_mod_a = _a._same_lda_c_pw_mod
    ess_a = _a.ess
    n = _p.n
    sigma = _p.sigma
    tau = _p.tau
    eos = _component_opposite(_c.lda_c_pw_mod, _p, _same_lda_c_pw_mod_a, _same_lda_c_pw_mod_a)
    _v1 = _c4 * fast_div(_math_rpow(n, Val(5), Val(3)), tau)
    _tr_ = _v1 + _v1
    tr = _r1_2 * _tr_
    wo = fast_div(-1 + tr, 1 + tr)
    _v2 = wo^2
    _v3 = _math_ipow(wo, Val(6))
    _v4 = _c5 * (sigma * _math_rpow(n, Val(-8), Val(3)))
    _xo_ = fast_cbrt(_v4 + _v4)
    Fo = co00 + co20 * _v2 + co60 * _v3 + _c3 * ((co6x * _v3 + co2x * _v2) * _xo_)
    return ess_a + ess_a + eos * Fo
end

_math_shape(::MathMGGA{:gas22_xc}) = _ChannelsAndTotal()
kind(::MathMGGA{:gas22_xc}) = :exchange_correlation

@inline function _math_exchange_terms(_f::MathMGGA{:gas22_xc, _T, _P}) where {_T, _P}
    (; _q6, omega) = _f.params
    return (AttenuatedExchange{:erf, _T}(1, _q6, omega),)
end

@inline function nonlocal_term(_f::MathMGGA{:gas22_xc, _T, _P}) where {_T, _P}
    _R = _P
    (; _c6) = _math_constants(Val(:gas22_xc), _R)
    return VV10Correlation{_T}(6, _c6, 1.0e-15)
end
