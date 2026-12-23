# Written by gen/convert.jl from math/mgga/rscan_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:rscan_x}) = Val(:rscan_x)
_math_density(::Val{:rscan_x}) = 1.0e-11
_math_external(::Val{:rscan_x}) = ()
_math_defaults(::Val{:rscan_x}, ::Type{Float64}) = (; alphar = 0.001, c2x = 0.8, dx = 1.24, k1 = 0.065, taur = 0.0001, cf = (1.0, -0.667, -0.4445555, -0.663086601049, 1.45129704449, -0.887998041597, 0.234528941479, -0.023185843322))
_math_defaults(::Val{:rscan_x}, ::Type{Float32}) = (; alphar = 0.001f0, c2x = 0.8f0, dx = 1.24f0, k1 = 0.065f0, taur = 0.0001f0, cf = (1.0f0, -0.667f0, -0.4445555f0, -0.6630866f0, 1.451297f0, -0.88799804f0, 0.23452894f0, -0.023185844f0))
_math_defaults(::Val{:rscan_x}, ::Type{BigFloat}) = (; alphar = big"0.001", c2x = big"0.8", dx = big"1.24", k1 = big"0.065", taur = big"0.0001", cf = (big"1.0", big"-0.667", big"-0.4445555", big"-0.663086601049", big"1.451297044490", big"-0.887998041597", big"0.234528941479", big"-0.023185843322"))
_math_constants(::Val{:rscan_x}, ::Type{Float64}) = (; _c1 = -13.814793921328283, _r1_8 = 0.125, _c2 = 4.557799872345597, _r5_2 = 2.5, _rm1_2 = -0.5, _c3 = 0.002031519487163032, _c4 = 0.002577429052762639, b2 = 0.12083045973594572, _c6 = 0.9305257363491001, h0x = 1.174, _c8 = -0.016455307846020558, _r100_6561 = 0.015241579027587259, _r1606_18225 = 0.08812071330589849, _c9 = 0.02453360768175583, mu = 0.12345679012345678, _c10 = 0.00027077715630730573)
_math_constants(::Val{:rscan_x}, ::Type{Float32}) = (; _c1 = -13.814794f0, _r1_8 = 0.125f0, _c2 = 4.5578f0, _r5_2 = 2.5f0, _rm1_2 = -0.5f0, _c3 = 0.0020315195f0, _c4 = 0.002577429f0, b2 = 0.12083046f0, _c6 = 0.9305257f0, h0x = 1.174f0, _c8 = -0.016455308f0, _r100_6561 = 0.015241579f0, _r1606_18225 = 0.088120714f0, _c9 = 0.024533607f0, mu = 0.12345679f0, _c10 = 0.00027077715f0)
_math_constants(::Val{:rscan_x}, ::Type{BigFloat}) = (; _c1 = big"-1.381479392132828343141425494350275943078652430410016787494164293244477419124036e+01", _r1_8 = big"1.25e-01", _c2 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _r5_2 = big"2.5e+00", _rm1_2 = big"-5e-01", _c3 = big"2.03151948716303179099975123412562394835154547922405660258005174257367574969325e-03", _c4 = big"2.577429052762639028094743546792707590362800662329114524186467231533175717785189e-03", b2 = big"1.208304597359457206828283926680785569830608559362040622276021703239263281741431e-01", _c6 = big"9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", h0x = big"1.174", _c8 = big"-1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _r100_6561 = big"1.524157902758725803993293705227861606462429507696997408931565310166133211400698e-02", _r1606_18225 = big"8.812071330589849108367626886145404663923182441700960219478737997256515775034255e-02", _c9 = big"2.453360768175582990397805212620027434842249657064471879286694101508916323731141e-02", mu = big"1.234567901234567901234567901234567901234567901234567901234567901234567901234566e-01", _c10 = big"2.707771563073057199316877690157781995561749972074476089189616417811933436259943e-04")

@inline function _math_construct(::Val{:rscan_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c10, _c8, _c9, _r100_6561, _r1606_18225, mu) = _math_constants(Val(:rscan_x), _R)
    (; dx, k1, taur) = _q
    _q5 = 1 + k1
    _q6 = k1^2
    _q1 = _c8 * (_r100_6561 / k1 - _r1606_18225 - _c9) / mu
    _q2 = _c10 * (_r100_6561 / k1 - _r1606_18225 - _c9)
    _q3 = taur / 2
    _q4 = -dx
    return MathMGGA{:rscan_x, _T, _P}((; _q..., _q5, _q6, _q1, _q2, _q3, _q4), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:rscan_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3, _c4, _c6, _r1_8, _r5_2, _rm1_2, b2, h0x) = _math_constants(Val(:rscan_x), _R)
    (; _q1, _q2, _q3, _q4, _q5, _q6, alphar, c2x, cf, k1) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    tau_s = _s.tau
    _p_s_ = sigma_s * _math_rpow(n_s, Val(-8), Val(3))
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _y4_s_ = _u1^2 * _math_exp(_q1 * _u1)
                local _gx_s_ = _math_expm1(_c1 * _math_rpow(_u1, Val(-1), Val(4)))
                return (_y4_s_, _gx_s_)
            end
        ), _p_s_
    )
    _y4_s_ = _v2[1]
    _gx_s_ = _v2[2]
    y4_s = _q2 * _y4_s_
    al_s = fast_div(tau_s - _r1_8 * fast_div(sigma_s, n_s), _q3 + _c2 * _math_rpow(n_s, Val(5), Val(3)))
    _v5 = _math_through(
        @inline(
            function (_u3)
                local ar_s = fast_div(_u3^3, alphar + _u3^2)
                local _v4 = 1 - ar_s
                local f_s = _math_select(_math_le(ar_s, _r5_2), _math_poly(_math_min(ar_s, _r5_2), cf), _q4 * _math_exp(fast_div(c2x, 1 - _math_max(ar_s, _r5_2))))
                return (_v4 * _math_exp(_rm1_2 * _v4^2), f_s)
            end
        ), al_s
    )
    _v6 = _v5[1]
    f_s = _v5[2]
    xx_s = _c3 * _p_s_ + y4_s + (_c4 * _p_s_ + b2 * _v6)^2
    h1x_s = _q5 - fast_div(_q6, k1 + xx_s)
    return (; energy = _c6 * (_math_rpow(n_s, Val(4), Val(3)) * ((h1x_s + f_s * (h0x - h1x_s)) * _gx_s_)))
end

_math_shape(::MathMGGA{:rscan_x}) = _ChannelSum()
kind(::MathMGGA{:rscan_x}) = :exchange
