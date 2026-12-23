# Written by gen/convert.jl from math/hyb/mn12_sx_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:mn12_sx_x}) = Val(:mn12_sx_x)
_math_external(::Val{:mn12_sx_x}) = ()
_math_defaults(::Val{:mn12_sx_x}, ::Type{Float64}) = (; ax_short = 0.25, gx = 0.004, omega = 0.11, omega_n = 2.5, c0 = ((0.5226556, -0.2681208, -4.670705, 3.06732, 4.09537, 2.653023), (0.5165969, -20.35442, -9.946472, 2.938637, 11.311, 0.0), (4.752452, -3.061331, -25.23173, 17.10903, 0.0, 0.0), (-23.5748, -27.27754, 16.03291, 0.0, 0.0, 0.0)), c1 = ((1.842503, 1.92712, 11.07987, -11.82087, -11.17768), (-5.821, 22.66545, 8.246708, -4.778364, 0.0), (0.5329122, -6.666755, 1.671429, 0.0, 0.0)), c2 = ((-3.311409, 0.3415913, -6.413076, 10.38584), (9.026277, 19.29689, 26.69232, 0.0)), c3 = (1.517278, -3.442503, 1.100161))
_math_defaults(::Val{:mn12_sx_x}, ::Type{Float32}) = (; ax_short = 0.25f0, gx = 0.004f0, omega = 0.11f0, omega_n = 2.5f0, c0 = ((0.5226556f0, -0.2681208f0, -4.670705f0, 3.06732f0, 4.09537f0, 2.653023f0), (0.5165969f0, -20.35442f0, -9.946472f0, 2.938637f0, 11.311f0, 0.0f0), (4.752452f0, -3.061331f0, -25.23173f0, 17.10903f0, 0.0f0, 0.0f0), (-23.5748f0, -27.27754f0, 16.03291f0, 0.0f0, 0.0f0, 0.0f0)), c1 = ((1.842503f0, 1.92712f0, 11.07987f0, -11.82087f0, -11.17768f0), (-5.821f0, 22.66545f0, 8.246708f0, -4.778364f0, 0.0f0), (0.5329122f0, -6.666755f0, 1.671429f0, 0.0f0, 0.0f0)), c2 = ((-3.311409f0, 0.3415913f0, -6.413076f0, 10.38584f0), (9.026277f0, 19.29689f0, 26.69232f0, 0.0f0)), c3 = (1.517278f0, -3.442503f0, 1.100161f0))
_math_defaults(::Val{:mn12_sx_x}, ::Type{BigFloat}) = (; ax_short = big"0.25", gx = big"0.004", omega = big"0.11", omega_n = big"2.5", c0 = ((big"5.226556e-01", big"-2.681208e-01", big"-4.670705e+00", big"3.067320e+00", big"4.095370e+00", big"2.653023e+00"), (big"5.165969e-01", big"-2.035442e+01", big"-9.946472e+00", big"2.938637e+00", big"1.131100e+01", big"0.0"), (big"4.752452e+00", big"-3.061331e+00", big"-2.523173e+01", big"1.710903e+01", big"0.0", big"0.0"), (big"-2.357480e+01", big"-2.727754e+01", big"1.603291e+01", big"0.0", big"0.0", big"0.0")), c1 = ((big"1.842503e+00", big"1.927120e+00", big"1.107987e+01", big"-1.182087e+01", big"-1.117768e+01"), (big"-5.821000e+00", big"2.266545e+01", big"8.246708e+00", big"-4.778364e+00", big"0.0"), (big"5.329122e-01", big"-6.666755e+00", big"1.671429e+00", big"0.0", big"0.0")), c2 = ((big"-3.311409e+00", big"3.415913e-01", big"-6.413076e+00", big"1.038584e+01"), (big"9.026277e+00", big"1.929689e+01", big"2.669232e+01", big"0.0")), c3 = (big"1.517278e+00", big"-3.442503e+00", big"1.100161e+00"))
_math_constants(::Val{:mn12_sx_x}, ::Type{Float64}) = (; _c1 = 4.557799872345597, _c2 = -0.9305257363491001)
_math_constants(::Val{:mn12_sx_x}, ::Type{Float32}) = (; _c1 = 4.5578f0, _c2 = -0.9305257f0)
_math_constants(::Val{:mn12_sx_x}, ::Type{BigFloat}) = (; _c1 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c2 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:mn12_sx_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; omega_n) = _q
    _q1 = omega_n^2
    _q2 = omega_n^3
    return MathMGGA{:mn12_sx_x, _T, _P}((; _q..., _q1, _q2), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:mn12_sx_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2) = _math_constants(Val(:mn12_sx_x), _R)
    (; _q1, _q2, c0, c1, c2, c3, gx, omega_n) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    tau_s = _s.tau
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_cbrt(_u1)
                local _v_s_ = fast_div(_v2, 1 + omega_n * _v2)
                return (_math_rpow(_u1, Val(4), Val(3)), _math_rpow(_u1, Val(-8), Val(3)), _math_rpow(_u1, Val(5), Val(3)), _v_s_, _v_s_^2, _v_s_^3)
            end
        ), n_s
    )
    _v4 = _v3[1]
    _v5 = _v3[2]
    _v6 = _v3[3]
    _v_s_ = _v3[4]
    _v7 = _v3[5]
    _v8 = _v3[6]
    _v9 = sigma_s * _v5
    _g_s_ = fast_div(_v9, 1 + gx * _v9)
    g_s = gx * _g_s_
    _v10 = _c1 * _v6
    w_s = fast_div(_v10 - tau_s, _v10 + tau_s)
    F_s = _math_poly2(g_s, w_s, c0) + omega_n * (_v_s_ * _math_poly2(g_s, w_s, c1)) + _q1 * (_v7 * _math_poly2(g_s, w_s, c2)) + _q2 * (_v8 * _math_poly(w_s, c3))
    return (; energy = _c2 * (_v4 * F_s))
end

_math_shape(::MathMGGA{:mn12_sx_x}) = _ChannelSum()
kind(::MathMGGA{:mn12_sx_x}) = :exchange

@inline function _math_exchange_terms(_f::MathMGGA{:mn12_sx_x, _T, _P}) where {_T, _P}
    (; ax_short, omega) = _f.params
    return (AttenuatedExchange{:erf, _T}(0, ax_short, omega),)
end
