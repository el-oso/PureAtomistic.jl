# Written by gen/convert.jl from math/mgga/m11_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:m11_x}) = Val(:m11_x)
_math_density(::Val{:m11_x}) = 1.0e-11
_math_external(::Val{:m11_x}) = (:omega,)
_math_defaults(::Val{:m11_x}, ::Type{Float64}) = (; a_sr = 0.428, kappa_p = 0.804, kappa_r = 0.552, mu_p = 0.21951, mu_r = 0.12345679012345678, omega = 0.25, a = (-0.183999, -13.9046703, 11.8206837, 31.0098465, -51.9625696, 15.5750312, -6.9477573, -158.465014, -1.48447565, 55.1042124, -13.4714184, 0.0), b = (0.755999, 13.7137944, -12.7998304, -29.3428814, 59.1075674, -22.7604866, -10.276934, 164.752731, 18.5349258, -55.6825639, 7.47980859, 0.0))
_math_defaults(::Val{:m11_x}, ::Type{Float32}) = (; a_sr = 0.428f0, kappa_p = 0.804f0, kappa_r = 0.552f0, mu_p = 0.21951f0, mu_r = 0.12345679f0, omega = 0.25f0, a = (-0.183999f0, -13.904671f0, 11.8206835f0, 31.009846f0, -51.96257f0, 15.575031f0, -6.9477572f0, -158.46501f0, -1.4844756f0, 55.104214f0, -13.471418f0, 0.0f0), b = (0.755999f0, 13.713795f0, -12.79983f0, -29.342882f0, 59.107567f0, -22.760487f0, -10.276934f0, 164.75273f0, 18.534925f0, -55.682564f0, 7.479809f0, 0.0f0))
_math_defaults(::Val{:m11_x}, ::Type{BigFloat}) = (; a_sr = big"0.428", kappa_p = big"0.804", kappa_r = big"0.552", mu_p = big"0.21951", mu_r = big"1.234567901234567901234567901234567901234567901234567901234567901234567901234566e-01", omega = big"0.25", a = (big"-0.18399900e+00", big"-1.39046703e+01", big"1.18206837e+01", big"3.10098465e+01", big"-5.19625696e+01", big"1.55750312e+01", big"-6.94775730e+00", big"-1.58465014e+02", big"-1.48447565e+00", big"5.51042124e+01", big"-1.34714184e+01", big"0.00000000e+00"), b = (big"0.75599900e+00", big"1.37137944e+01", big"-1.27998304e+01", big"-2.93428814e+01", big"5.91075674e+01", big"-2.27604866e+01", big"-1.02769340e+01", big"1.64752731e+02", big"1.85349258e+01", big"-5.56825639e+01", big"7.47980859e+00", big"0.00000000e+00"))
_math_file(::Val{:revm11_x}) = Val(:m11_x)
_math_density(::Val{:revm11_x}) = 1.0e-11
_math_external(::Val{:revm11_x}) = (:omega,)
_math_defaults(::Val{:revm11_x}, ::Type{Float64}) = (; a_sr = 0.225, kappa_p = 0.804, kappa_r = 0.552, mu_p = 0.21951, mu_r = 0.12345679012345678, omega = 0.4, a = (-0.3288860885, -8.3888150476, 0.7123891057, 3.6196212952, 4.3941708207, 5.0453345584, 7.8667061191, 0.0, 0.0, 0.0, 0.0, 0.0), b = (1.1038860885, 8.0476369587, -0.7353624773, -2.473527555, -4.7319060355, -5.8502502096, -7.5059975327, 0.0, 0.0, 0.0, 0.0, 0.0))
_math_defaults(::Val{:revm11_x}, ::Type{Float32}) = (; a_sr = 0.225f0, kappa_p = 0.804f0, kappa_r = 0.552f0, mu_p = 0.21951f0, mu_r = 0.12345679f0, omega = 0.4f0, a = (-0.3288861f0, -8.388815f0, 0.7123891f0, 3.6196213f0, 4.3941708f0, 5.0453343f0, 7.866706f0, 0.0f0, 0.0f0, 0.0f0, 0.0f0, 0.0f0), b = (1.1038861f0, 8.047637f0, -0.73536247f0, -2.4735277f0, -4.731906f0, -5.8502502f0, -7.5059977f0, 0.0f0, 0.0f0, 0.0f0, 0.0f0, 0.0f0))
_math_defaults(::Val{:revm11_x}, ::Type{BigFloat}) = (; a_sr = big"0.225", kappa_p = big"0.804", kappa_r = big"0.552", mu_p = big"0.21951", mu_r = big"1.234567901234567901234567901234567901234567901234567901234567901234567901234566e-01", omega = big"0.40", a = (big"-0.3288860885e+00", big"-8.3888150476e+00", big"0.7123891057e+00", big"3.6196212952e+00", big"4.3941708207e+00", big"5.0453345584e+00", big"7.8667061191e+00", big"0.0000000000e+00", big"0.0000000000e+00", big"0.0000000000e+00", big"0.0000000000e+00", big"0.0000000000e+00"), b = (big"1.1038860885e+00", big"8.0476369587e+00", big"-0.7353624773e+00", big"-2.4735275550e+00", big"-4.7319060355e+00", big"-5.8502502096e+00", big"-7.5059975327e+00", big"0.0000000000e+00", big"0.0000000000e+00", big"0.0000000000e+00", big"0.0000000000e+00", big"0.0000000000e+00"))
_math_constants(::Val{:m11_x}, ::Type{Float64}) = (; cf = 4.557799872345597, _c2 = -0.9305257363491001, _c3 = 7.795554179441508, _c4 = 0.016455307846020558, _c5 = -0.016455307846020558)
_math_constants(::Val{:m11_x}, ::Type{Float32}) = (; cf = 4.5578f0, _c2 = -0.9305257f0, _c3 = 7.795554f0, _c4 = 0.016455308f0, _c5 = -0.016455308f0)
_math_constants(::Val{:m11_x}, ::Type{BigFloat}) = (; cf = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c2 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c3 = big"7.795554179441507917926941835599713488031224591678111889624624951577321034719946e+00", _c4 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c5 = big"-1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02")

@inline function _math_construct(::Val{:m11_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c3, _c4, _c5) = _math_constants(Val(:m11_x), _R)
    (; a_sr, kappa_p, kappa_r, mu_p, mu_r, omega) = _q
    _q1 = omega / _c3
    _q2 = 1 + kappa_p
    _q3 = _c4 * mu_p / kappa_p
    _q4 = _c5 * mu_r / kappa_r
    _q5 = a_sr - 1
    return MathMGGA{:m11_x, _T, _P}((; _q..., _q1, _q2, _q3, _q4, _q5), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:m11_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c2, cf) = _math_constants(Val(:m11_x), _R)
    (; _q1, _q2, _q3, _q4, a, b, kappa_p, kappa_r) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    tau_s = _s.tau
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _k_s_ = fast_invcbrt(_u1)
                local k_s = _q1 * _k_s_
                local att_s = attenuation_erf(k_s)
                return (_math_rpow(_u1, Val(4), Val(3)), att_s, _math_rpow(_u1, Val(-8), Val(3)), _math_rpow(_u1, Val(-5), Val(3)))
            end
        ), n_s
    )
    _v3 = _v2[1]
    att_s = _v2[2]
    _v4 = _v2[3]
    _v5 = _v2[4]
    _v6 = sigma_s * _v4
    Fp_s = _q2 - fast_div(kappa_p, 1 + _q3 * _v6)
    _v8 = _math_through(
        @inline(
            function (_u7)
                local w_s = fast_div(cf - _u7, cf + _u7)
                return (_math_poly(w_s, a), _math_poly(w_s, b))
            end
        ), tau_s * _v5
    )
    _v9 = _v8[1]
    _v10 = _v8[2]
    Fr_s = 1 - kappa_r * _math_expm1(_q4 * _v6)
    return (; energy = _c2 * (_v3 * (att_s * (Fp_s * _v9 + Fr_s * _v10))))
end

_math_shape(::MathMGGA{:m11_x}) = _ChannelSum()
kind(::MathMGGA{:m11_x}) = :exchange

@inline function _math_exchange_terms(_f::MathMGGA{:m11_x, _T, _P}) where {_T, _P}
    (; _q5, omega) = _f.params
    return (AttenuatedExchange{:erf, _T}(1, _q5, omega),)
end
