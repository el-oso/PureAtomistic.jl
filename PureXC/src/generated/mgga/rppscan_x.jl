# Written by gen/convert.jl from math/mgga/rppscan_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:rppscan_x}) = Val(:rppscan_x)
_math_density(::Val{:rppscan_x}) = 1.0e-11
_math_external(::Val{:rppscan_x}) = ()
_math_defaults(::Val{:rppscan_x}, ::Type{Float64}) = (; c2x = 0.8, dx = 1.24, eta = 0.001, k1 = 0.065, cf = (1.0, -0.667, -0.4445555, -0.663086601049, 1.45129704449, -0.887998041597, 0.234528941479, -0.023185843322))
_math_defaults(::Val{:rppscan_x}, ::Type{Float32}) = (; c2x = 0.8f0, dx = 1.24f0, eta = 0.001f0, k1 = 0.065f0, cf = (1.0f0, -0.667f0, -0.4445555f0, -0.6630866f0, 1.451297f0, -0.88799804f0, 0.23452894f0, -0.023185844f0))
_math_defaults(::Val{:rppscan_x}, ::Type{BigFloat}) = (; c2x = big"0.8", dx = big"1.24", eta = big"0.001", k1 = big"0.065", cf = (big"1.0", big"-0.667", big"-0.4445555", big"-0.663086601049", big"1.451297044490", big"-0.887998041597", big"0.234528941479", big"-0.023185843322"))
_math_constants(::Val{:rppscan_x}, ::Type{Float64}) = (; _c1 = -13.814793921328283, _r1_8 = 0.125, _c2 = 0.21940410461360743, _r5_2 = 2.5, _rm1_2 = -0.5, _c3 = 0.002031519487163032, _c4 = 0.002577429052762639, b2 = 0.12083045973594572, h0x = 1.174, _c7 = 0.9305257363491001, _c8 = -0.016455307846020558, _r100_6561 = 0.015241579027587259, _r1606_18225 = 0.08812071330589849, _c9 = 0.02453360768175583, mu = 0.12345679012345678, _c10 = 0.00027077715630730573, _c11 = 0.0822765392301028)
_math_constants(::Val{:rppscan_x}, ::Type{Float32}) = (; _c1 = -13.814794f0, _r1_8 = 0.125f0, _c2 = 0.2194041f0, _r5_2 = 2.5f0, _rm1_2 = -0.5f0, _c3 = 0.0020315195f0, _c4 = 0.002577429f0, b2 = 0.12083046f0, h0x = 1.174f0, _c7 = 0.9305257f0, _c8 = -0.016455308f0, _r100_6561 = 0.015241579f0, _r1606_18225 = 0.088120714f0, _c9 = 0.024533607f0, mu = 0.12345679f0, _c10 = 0.00027077715f0, _c11 = 0.08227654f0)
_math_constants(::Val{:rppscan_x}, ::Type{BigFloat}) = (; _c1 = big"-1.381479392132828343141425494350275943078652430410016787494164293244477419124036e+01", _r1_8 = big"1.25e-01", _c2 = big"2.194041046136074334279731332855673864219669117561981130786455881979569809668721e-01", _r5_2 = big"2.5e+00", _rm1_2 = big"-5e-01", _c3 = big"2.03151948716303179099975123412562394835154547922405660258005174257367574969325e-03", _c4 = big"2.577429052762639028094743546792707590362800662329114524186467231533175717785189e-03", b2 = big"1.208304597359457206828283926680785569830608559362040622276021703239263281741431e-01", h0x = big"1.174", _c7 = big"9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c8 = big"-1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _r100_6561 = big"1.524157902758725803993293705227861606462429507696997408931565310166133211400698e-02", _r1606_18225 = big"8.812071330589849108367626886145404663923182441700960219478737997256515775034255e-02", _c9 = big"2.453360768175582990397805212620027434842249657064471879286694101508916323731141e-02", mu = big"1.234567901234567901234567901234567901234567901234567901234567901234567901234566e-01", _c10 = big"2.707771563073057199316877690157781995561749972074476089189616417811933436259943e-04", _c11 = big"8.227653923010278753548992498208776990823759190857429240449209557423386786257676e-02")

@inline function _math_construct(::Val{:rppscan_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c10, _c11, _c8, _c9, _r100_6561, _r1606_18225, mu) = _math_constants(Val(:rppscan_x), _R)
    (; dx, eta, k1) = _q
    _q5 = 1 + k1
    _q6 = k1^2
    _q1 = _c8 * (_r100_6561 / k1 - _r1606_18225 - _c9) / mu
    _q4 = _c10 * (_r100_6561 / k1 - _r1606_18225 - _c9)
    _q2 = _c11 * eta / 3
    _q3 = -dx
    return MathMGGA{:rppscan_x, _T, _P}((; _q..., _q5, _q6, _q1, _q4, _q2, _q3), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:rppscan_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3, _c4, _c7, _r1_8, _r5_2, _rm1_2, b2, h0x) = _math_constants(Val(:rppscan_x), _R)
    (; _q1, _q2, _q3, _q4, _q5, _q6, c2x, cf, k1) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _tau_s = _s.tau
    _p_ = _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _gx_ = _math_expm1(_c1 * _math_rpow(_u1, Val(-1), Val(4)))
                return (_u1^2 * _math_exp(_q1 * _u1), _gx_)
            end
        ), _p_
    )
    _v3 = _v2[1]
    _gx_ = _v2[2]
    _ar_ = fast_div((_tau_s - _r1_8 * fast_div(_sigma_s, _n_s)) * _math_rpow(_n_s, Val(-5), Val(3)), 1 + _q2 * _p_)
    _v6 = _math_through(
        @inline(
            function (_u4)
                local _v5 = 1 - _c2 * _u4
                local ar = _c2 * _u4
                local f = _math_select(_math_le(ar, _r5_2), _math_poly(_math_min(ar, _r5_2), cf), _q3 * _math_exp(fast_div(c2x, 1 - _math_max(ar, _r5_2))))
                return (_v5 * _math_exp(_rm1_2 * _v5^2), f)
            end
        ), _ar_
    )
    _v7 = _v6[1]
    f = _v6[2]
    x = _c3 * _p_ + _q4 * _v3 + (_c4 * _p_ + b2 * _v7)^2
    h1x = _q5 - fast_div(_q6, k1 + x)
    _F_ = (h1x + f * (h0x - h1x)) * _gx_
    return (; energy = _c7 * (_math_rpow(_n_s, Val(4), Val(3)) * _F_))
end

_math_shape(::MathMGGA{:rppscan_x}) = _ChannelSum()
kind(::MathMGGA{:rppscan_x}) = :exchange
