# Written by gen/convert.jl from math/hyb/wb97_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:wb97_xc}) = Val(:wb97_xc)
_math_density(::Val{:wb97_xc}) = 1.0e-14
_math_external(::Val{:wb97_xc}) = ()
_math_defaults(::Val{:wb97_xc}, ::Type{Float64}) = (; gamma_os = 0.006, gamma_ss = 0.2, gamma_x = 0.004, hf_sr = 0.0, omega = 0.4, copp = (1.0, 3.99051, -17.0066, 1.07292, 8.88211), css = (1.0, -2.55352, 11.8926, -26.9452, 17.0927), cx = (1.0, 1.13116, -2.74915, 12.09, -5.71642))
_math_defaults(::Val{:wb97_xc}, ::Type{Float32}) = (; gamma_os = 0.006f0, gamma_ss = 0.2f0, gamma_x = 0.004f0, hf_sr = 0.0f0, omega = 0.4f0, copp = (1.0f0, 3.99051f0, -17.0066f0, 1.07292f0, 8.88211f0), css = (1.0f0, -2.55352f0, 11.8926f0, -26.9452f0, 17.0927f0), cx = (1.0f0, 1.13116f0, -2.74915f0, 12.09f0, -5.71642f0))
_math_defaults(::Val{:wb97_xc}, ::Type{BigFloat}) = (; gamma_os = big"0.006", gamma_ss = big"0.2", gamma_x = big"0.004", hf_sr = big"0.0", omega = big"0.4", copp = (big"1.00000", big"3.99051", big"-17.0066", big"1.07292", big"8.88211"), css = (big"1.00000", big"-2.55352", big"11.8926", big"-26.9452", big"17.0927"), cx = (big"1.00000", big"1.13116", big"-2.74915", big"12.0900", big"-5.71642"))
_math_file(::Val{:wb97x_d3_xc}) = Val(:wb97_xc)
_math_density(::Val{:wb97x_d3_xc}) = 1.0e-14
_math_external(::Val{:wb97x_d3_xc}) = ()
_math_defaults(::Val{:wb97x_d3_xc}, ::Type{Float64}) = (; gamma_os = 0.006, gamma_ss = 0.2, gamma_x = 0.004, hf_sr = 0.195728, omega = 0.25, copp = (1.0, 2.433266, -15.446008, 17.64439, -8.879494), css = (1.0, -4.868902, 21.295726, -36.020866, 19.177018), cx = (0.804272, 0.6989, 0.50894, -3.744903, 10.06079))
_math_defaults(::Val{:wb97x_d3_xc}, ::Type{Float32}) = (; gamma_os = 0.006f0, gamma_ss = 0.2f0, gamma_x = 0.004f0, hf_sr = 0.195728f0, omega = 0.25f0, copp = (1.0f0, 2.433266f0, -15.446008f0, 17.64439f0, -8.879494f0), css = (1.0f0, -4.868902f0, 21.295727f0, -36.020866f0, 19.177017f0), cx = (0.804272f0, 0.6989f0, 0.50894f0, -3.744903f0, 10.06079f0))
_math_defaults(::Val{:wb97x_d3_xc}, ::Type{BigFloat}) = (; gamma_os = big"0.006", gamma_ss = big"0.2", gamma_x = big"0.004", hf_sr = big"0.195728", omega = big"0.25", copp = (big"1.000000", big"2.433266", big"-15.446008", big"17.644390", big"-8.879494"), css = (big"1.000000", big"-4.868902", big"21.295726", big"-36.020866", big"19.177018"), cx = (big"0.804272", big"0.698900", big"0.508940", big"-3.744903", big"10.060790"))
_math_file(::Val{:wb97x_xc}) = Val(:wb97_xc)
_math_density(::Val{:wb97x_xc}) = 1.0e-14
_math_external(::Val{:wb97x_xc}) = ()
_math_defaults(::Val{:wb97x_xc}, ::Type{Float64}) = (; gamma_os = 0.006, gamma_ss = 0.2, gamma_x = 0.004, hf_sr = 0.157706, omega = 0.3, copp = (1.0, 2.37031, -11.3995, 6.58405, -3.78132), css = (1.0, -4.33879, 18.2308, -31.743, 17.2901), cx = (0.842294, 0.726479, 1.0476, -5.70635, 13.2794))
_math_defaults(::Val{:wb97x_xc}, ::Type{Float32}) = (; gamma_os = 0.006f0, gamma_ss = 0.2f0, gamma_x = 0.004f0, hf_sr = 0.157706f0, omega = 0.3f0, copp = (1.0f0, 2.37031f0, -11.3995f0, 6.58405f0, -3.78132f0), css = (1.0f0, -4.33879f0, 18.2308f0, -31.743f0, 17.2901f0), cx = (0.842294f0, 0.726479f0, 1.0476f0, -5.70635f0, 13.2794f0))
_math_defaults(::Val{:wb97x_xc}, ::Type{BigFloat}) = (; gamma_os = big"0.006", gamma_ss = big"0.2", gamma_x = big"0.004", hf_sr = big"0.157706", omega = big"0.3", copp = (big"1.00000", big"2.37031", big"-11.3995", big"6.58405", big"-3.78132"), css = (big"1.00000", big"-4.33879", big"18.2308", big"-31.7430", big"17.2901"), cx = (big"0.842294", big"0.726479", big"1.04760", big"-5.70635", big"13.2794"))
_math_constants(::Val{:wb97_xc}, ::Type{Float64}) = (; _c1 = -0.9305257363491001, _c2 = 1.5874010519681996, _c3 = 7.795554179441508, _r1_2 = 0.5)
_math_constants(::Val{:wb97_xc}, ::Type{Float32}) = (; _c1 = -0.9305257f0, _c2 = 1.587401f0, _c3 = 7.795554f0, _r1_2 = 0.5f0)
_math_constants(::Val{:wb97_xc}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c2 = big"1.587401051968199474751705639272308260391493327899853009808285761825216505624223e+00", _c3 = big"7.795554179441507917926941835599713488031224591678111889624624951577321034719946e+00", _r1_2 = big"5e-01")

@inline function _math_construct(::Val{:wb97_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c3, _r1_2) = _math_constants(Val(:wb97_xc), _R)
    (; gamma_os, hf_sr, omega) = _q
    _q1 = omega / _c3
    _q2 = _r1_2 * gamma_os
    _q3 = hf_sr - 1
    return MathGGA{:wb97_xc, _T, _P}((; _q..., _q1, _q2, _q3), (; lda_c_pw = lda_c_pw(_P)), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:wb97_xc}, _s::MathChannel)
    _c = _f.components
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:wb97_xc), _R)
    (; _q1, css, cx, gamma_ss, gamma_x) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _a_s_ = fast_invcbrt(_u1)
                local a_s = _q1 * _a_s_
                local Fsr_s = attenuation_erf(a_s)
                return (_math_rpow(_u1, Val(4), Val(3)), Fsr_s, _math_rpow(_u1, Val(-8), Val(3)), _component_same(_c.lda_c_pw, _u1))
            end
        ), n_s
    )
    _v3 = _v2[1]
    Fsr_s = _v2[2]
    _v4 = _v2[3]
    _v5 = _v2[4]
    _v7 = _math_through(
        @inline(
            function (_u6)
                local _wx_s_ = fast_div(_u6, 1 + gamma_x * _u6)
                local wx_s = gamma_x * _wx_s_
                local _wss_s_ = fast_div(_u6, 1 + gamma_ss * _u6)
                local wss_s = gamma_ss * _wss_s_
                return (_math_poly(wx_s, cx), _math_poly(wss_s, css))
            end
        ), sigma_s * _v4
    )
    _v8 = _v7[1]
    _v9 = _v7[2]
    Epar_s = _component_channel_of(_s, _v5) * _v9
    return (; energy = _c1 * (_v3 * (Fsr_s * _v8)), Epar = Epar_s, _same_lda_c_pw = _v5)
end

@inline function _math_total(_f::MathGGA{:wb97_xc}, _p::MathPoint, _a, _b)
    _c = _f.components
    (; _q2, copp) = _f.params
    Epar_a = _a.Epar
    Epar_b = _b.Epar
    _same_lda_c_pw_a = _a._same_lda_c_pw
    _same_lda_c_pw_b = _b._same_lda_c_pw
    n_a = _p.a.n
    n_b = _p.b.n
    sigma_a = _p.a.sigma
    sigma_b = _p.b.sigma
    _xav2_ = sigma_a * _math_rpow(n_a, Val(-8), Val(3)) + sigma_b * _math_rpow(n_b, Val(-8), Val(3))
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _wos_ = fast_div(_u1, 1 + _q2 * _u1)
                local wos = _q2 * _wos_
                return _math_poly(wos, copp)
            end
        ), _xav2_
    )
    Eopp = _component_opposite(_c.lda_c_pw, _p, _same_lda_c_pw_a, _same_lda_c_pw_b) * _v2
    return Epar_a + Epar_b + Eopp
end

@inline function _math_total(_f::MathGGA{:wb97_xc}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c2) = _math_constants(Val(:wb97_xc), _R)
    (; _q2, copp) = _f.params
    Epar_a = _a.Epar
    _same_lda_c_pw_a = _a._same_lda_c_pw
    n = _p.n
    sigma = _p.sigma
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _c2 * _u1
                local _xav2_ = _v2 + _v2
                local _wos_ = fast_div(_xav2_, 1 + _q2 * _xav2_)
                local wos = _q2 * _wos_
                return _math_poly(wos, copp)
            end
        ), sigma * _math_rpow(n, Val(-8), Val(3))
    )
    Eopp = _component_opposite(_c.lda_c_pw, _p, _same_lda_c_pw_a, _same_lda_c_pw_a) * _v3
    return Epar_a + Epar_a + Eopp
end

_math_shape(::MathGGA{:wb97_xc}) = _ChannelsAndTotal()
kind(::MathGGA{:wb97_xc}) = :exchange_correlation

@inline function _math_exchange_terms(_f::MathGGA{:wb97_xc, _T, _P}) where {_T, _P}
    (; _q3, omega) = _f.params
    return (AttenuatedExchange{:erf, _T}(1, _q3, omega),)
end
