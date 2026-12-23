# Written by gen/convert.jl from math/mgga/m11_l_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:m11_l_x}) = Val(:m11_l_x)
_math_density(::Val{:m11_l_x}) = 1.0e-13
_math_external(::Val{:m11_l_x}) = (:omega,)
_math_defaults(::Val{:m11_l_x}, ::Type{Float64}) = (; kappa_p = 0.804, kappa_r = 0.552, mu_p = 0.21951, mu_r = 0.12345679012345678, omega = 0.25, lr_p = (-0.4386615, -121.4016, -139.3573, -2.046649, 28.04098, -13.12258, -6.361819, -0.8055758, 3.736551, 0.0, 0.0, 0.0), lr_r = (1.438662, 120.9465, 132.8252, 12.96355, 5.854866, -3.378162, -44.23393, 6.844475, 19.49541, 0.0, 0.0, 0.0), sr_p = (0.8121131, 17.38124, 1.154007, 68.69556, 101.6864, -5.887467, 45.17409, -2.773149, -26.17211, 0.0, 0.0, 0.0), sr_r = (0.1878869, -16.53877, 0.6755753, -75.67572, -104.0272, 18.31853, -55.73352, -3.52021, 37.24276, 0.0, 0.0, 0.0))
_math_defaults(::Val{:m11_l_x}, ::Type{Float32}) = (; kappa_p = 0.804f0, kappa_r = 0.552f0, mu_p = 0.21951f0, mu_r = 0.12345679f0, omega = 0.25f0, lr_p = (-0.4386615f0, -121.4016f0, -139.3573f0, -2.046649f0, 28.04098f0, -13.12258f0, -6.361819f0, -0.8055758f0, 3.736551f0, 0.0f0, 0.0f0, 0.0f0), lr_r = (1.438662f0, 120.9465f0, 132.8252f0, 12.96355f0, 5.854866f0, -3.378162f0, -44.23393f0, 6.844475f0, 19.49541f0, 0.0f0, 0.0f0, 0.0f0), sr_p = (0.8121131f0, 17.38124f0, 1.154007f0, 68.69556f0, 101.6864f0, -5.887467f0, 45.17409f0, -2.773149f0, -26.17211f0, 0.0f0, 0.0f0, 0.0f0), sr_r = (0.1878869f0, -16.53877f0, 0.6755753f0, -75.67572f0, -104.0272f0, 18.31853f0, -55.73352f0, -3.52021f0, 37.24276f0, 0.0f0, 0.0f0, 0.0f0))
_math_defaults(::Val{:m11_l_x}, ::Type{BigFloat}) = (; kappa_p = big"0.804", kappa_r = big"0.552", mu_p = big"0.21951", mu_r = big"1.234567901234567901234567901234567901234567901234567901234567901234567901234566e-01", omega = big"0.25", lr_p = (big"-4.386615e-01", big"-1.214016e+02", big"-1.393573e+02", big"-2.046649e+00", big"2.804098e+01", big"-1.312258e+01", big"-6.361819e+00", big"-8.055758e-01", big"3.736551e+00", big"0.000000e+00", big"0.000000e+00", big"0.000000e+00"), lr_r = (big"1.438662e+00", big"1.209465e+02", big"1.328252e+02", big"1.296355e+01", big"5.854866e+00", big"-3.378162e+00", big"-4.423393e+01", big"6.844475e+00", big"1.949541e+01", big"0.000000e+00", big"0.000000e+00", big"0.000000e+00"), sr_p = (big"8.121131e-01", big"1.738124e+01", big"1.154007e+00", big"6.869556e+01", big"1.016864e+02", big"-5.887467e+00", big"4.517409e+01", big"-2.773149e+00", big"-2.617211e+01", big"0.000000e+00", big"0.000000e+00", big"0.000000e+00"), sr_r = (big"1.878869e-01", big"-1.653877e+01", big"6.755753e-01", big"-7.567572e+01", big"-1.040272e+02", big"1.831853e+01", big"-5.573352e+01", big"-3.520210e+00", big"3.724276e+01", big"0.000000e+00", big"0.000000e+00", big"0.000000e+00"))
_math_constants(::Val{:m11_l_x}, ::Type{Float64}) = (; cf = 4.557799872345597, _c2 = -0.9305257363491001, _c3 = 7.795554179441508, _c4 = 0.016455307846020558, _c5 = -0.016455307846020558)
_math_constants(::Val{:m11_l_x}, ::Type{Float32}) = (; cf = 4.5578f0, _c2 = -0.9305257f0, _c3 = 7.795554f0, _c4 = 0.016455308f0, _c5 = -0.016455308f0)
_math_constants(::Val{:m11_l_x}, ::Type{BigFloat}) = (; cf = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c2 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c3 = big"7.795554179441507917926941835599713488031224591678111889624624951577321034719946e+00", _c4 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c5 = big"-1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02")

@inline function _math_construct(::Val{:m11_l_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c3, _c4, _c5) = _math_constants(Val(:m11_l_x), _R)
    (; kappa_p, kappa_r, mu_p, mu_r, omega) = _q
    _q1 = omega / _c3
    _q2 = 1 + kappa_p
    _q3 = _c4 * mu_p / kappa_p
    _q4 = _c5 * mu_r / kappa_r
    return MathMGGA{:m11_l_x, _T, _P}((; _q..., _q1, _q2, _q3, _q4), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:m11_l_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c2, cf) = _math_constants(Val(:m11_l_x), _R)
    (; _q1, _q2, _q3, _q4, kappa_p, kappa_r, lr_p, lr_r, sr_p, sr_r) = _f.params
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
                return (_math_poly(w_s, sr_p), _math_poly(w_s, sr_r), _math_poly(w_s, lr_p), _math_poly(w_s, lr_r))
            end
        ), tau_s * _v5
    )
    _v9 = _v8[1]
    _v10 = _v8[2]
    _v11 = _v8[3]
    _v12 = _v8[4]
    Fr_s = 1 - kappa_r * _math_expm1(_q4 * _v6)
    Fsr_s = Fp_s * _v9 + Fr_s * _v10
    Flr_s = Fp_s * _v11 + Fr_s * _v12
    return (; energy = _c2 * (_v3 * (att_s * Fsr_s + (1 - att_s) * Flr_s)))
end

_math_shape(::MathMGGA{:m11_l_x}) = _ChannelSum()
kind(::MathMGGA{:m11_l_x}) = :exchange
