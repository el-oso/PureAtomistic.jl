# Written by gen/convert.jl from math/mgga/scan_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:scan_x}) = Val(:scan_x)
_math_external(::Val{:scan_x}) = ()
_math_defaults(::Val{:scan_x}, ::Type{Float64}) = (; a0 = 0.0, c1x = 0.667, c2x = 0.8, dx = 1.24, k1 = 0.065)
_math_defaults(::Val{:scan_x}, ::Type{Float32}) = (; a0 = 0.0f0, c1x = 0.667f0, c2x = 0.8f0, dx = 1.24f0, k1 = 0.065f0)
_math_defaults(::Val{:scan_x}, ::Type{BigFloat}) = (; a0 = big"0.0", c1x = big"0.667", c2x = big"0.8", dx = big"1.24", k1 = big"0.065")
_math_file(::Val{:revscan0_x}) = Val(:scan_x)
_math_external(::Val{:revscan0_x}) = ()
_math_defaults(::Val{:revscan0_x}, ::Type{Float64}) = (; a0 = 0.25, c1x = 0.607, c2x = 0.7, dx = 1.37, k1 = 0.065)
_math_defaults(::Val{:revscan0_x}, ::Type{Float32}) = (; a0 = 0.25f0, c1x = 0.607f0, c2x = 0.7f0, dx = 1.37f0, k1 = 0.065f0)
_math_defaults(::Val{:revscan0_x}, ::Type{BigFloat}) = (; a0 = big"0.25", c1x = big"0.607", c2x = big"0.7", dx = big"1.37", k1 = big"0.065")
_math_file(::Val{:revscan_x}) = Val(:scan_x)
_math_external(::Val{:revscan_x}) = ()
_math_defaults(::Val{:revscan_x}, ::Type{Float64}) = (; a0 = 0.0, c1x = 0.607, c2x = 0.7, dx = 1.37, k1 = 0.065)
_math_defaults(::Val{:revscan_x}, ::Type{Float32}) = (; a0 = 0.0f0, c1x = 0.607f0, c2x = 0.7f0, dx = 1.37f0, k1 = 0.065f0)
_math_defaults(::Val{:revscan_x}, ::Type{BigFloat}) = (; a0 = big"0.0", c1x = big"0.607", c2x = big"0.7", dx = big"1.37", k1 = big"0.065")
_math_file(::Val{:scan0_x}) = Val(:scan_x)
_math_external(::Val{:scan0_x}) = ()
_math_defaults(::Val{:scan0_x}, ::Type{Float64}) = (; a0 = 0.25, c1x = 0.667, c2x = 0.8, dx = 1.24, k1 = 0.065)
_math_defaults(::Val{:scan0_x}, ::Type{Float32}) = (; a0 = 0.25f0, c1x = 0.667f0, c2x = 0.8f0, dx = 1.24f0, k1 = 0.065f0)
_math_defaults(::Val{:scan0_x}, ::Type{BigFloat}) = (; a0 = big"0.25", c1x = big"0.667", c2x = big"0.8", dx = big"1.24", k1 = big"0.065")
_math_constants(::Val{:scan_x}, ::Type{Float64}) = (; _c1 = -13.814793921328283, _r1_8 = 0.125, _c2 = 0.21940410461360743, _r999_1000 = 0.999, _r1001_1000 = 1.001, _rm1_2 = -0.5, _c3 = 0.002031519487163032, _c4 = 0.002577429052762639, b2 = 0.12083045973594572, h0x = 1.174, _c7 = -4.9479, mu = 0.12345679012345678, b1 = 0.15663207743548518, _r100_6561 = 0.015241579027587259, _r1606_18225 = 0.08812071330589849, _c9 = 0.02453360768175583, _c10 = -0.016455307846020558, _c11 = 0.00027077715630730573, _c12 = 0.9305257363491001)
_math_constants(::Val{:scan_x}, ::Type{Float32}) = (; _c1 = -13.814794f0, _r1_8 = 0.125f0, _c2 = 0.2194041f0, _r999_1000 = 0.999f0, _r1001_1000 = 1.001f0, _rm1_2 = -0.5f0, _c3 = 0.0020315195f0, _c4 = 0.002577429f0, b2 = 0.12083046f0, h0x = 1.174f0, _c7 = -4.9479f0, mu = 0.12345679f0, b1 = 0.15663208f0, _r100_6561 = 0.015241579f0, _r1606_18225 = 0.088120714f0, _c9 = 0.024533607f0, _c10 = -0.016455308f0, _c11 = 0.00027077715f0, _c12 = 0.9305257f0)
_math_constants(::Val{:scan_x}, ::Type{BigFloat}) = (; _c1 = big"-1.381479392132828343141425494350275943078652430410016787494164293244477419124036e+01", _r1_8 = big"1.25e-01", _c2 = big"2.194041046136074334279731332855673864219669117561981130786455881979569809668721e-01", _r999_1000 = big"9.989999999999999999999999999999999999999999999999999999999999999999999999999994e-01", _r1001_1000 = big"1.001000000000000000000000000000000000000000000000000000000000000000000000000001e+00", _rm1_2 = big"-5e-01", _c3 = big"2.03151948716303179099975123412562394835154547922405660258005174257367574969325e-03", _c4 = big"2.577429052762639028094743546792707590362800662329114524186467231533175717785189e-03", b2 = big"1.208304597359457206828283926680785569830608559362040622276021703239263281741431e-01", h0x = big"1.174", _c7 = big"-4.947900000000000000000000000000000000000000000000000000000000000000000000000006e+00", mu = big"1.234567901234567901234567901234567901234567901234567901234567901234567901234566e-01", b1 = big"1.566320774354851934777405090141759072002640725098941547394842948643489439294448e-01", _r100_6561 = big"1.524157902758725803993293705227861606462429507696997408931565310166133211400698e-02", _r1606_18225 = big"8.812071330589849108367626886145404663923182441700960219478737997256515775034255e-02", _c9 = big"2.453360768175582990397805212620027434842249657064471879286694101508916323731141e-02", _c10 = big"-1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c11 = big"2.707771563073057199316877690157781995561749972074476089189616417811933436259943e-04", _c12 = big"9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:scan_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c10, _c11, _c12, _c9, _r100_6561, _r1606_18225, mu) = _math_constants(Val(:scan_x), _R)
    (; a0, c1x, dx, k1) = _q
    _q5 = 1 + k1
    _q6 = k1^2
    _b4_p = _r100_6561 / k1 - _r1606_18225 - _c9
    _q1 = _c10 * _b4_p / mu
    _q4 = _c11 * _b4_p
    _q2 = -c1x
    _q3 = -dx
    _q10 = -(1 - a0)
    _q7 = _c12 * (1 - a0)
    _q8 = (-_b4_p) / mu
    return MathMGGA{:scan_x, _T, _P}((; _q..., _q5, _q6, _b4_p, _q1, _q4, _q2, _q3, _q10, _q7, _q8), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:scan_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3, _c4, _r1001_1000, _r1_8, _r999_1000, _rm1_2, b2, h0x) = _math_constants(Val(:scan_x), _R)
    (; _q1, _q2, _q3, _q4, _q5, _q6, _q7, c2x, k1) = _f.params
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
    _v8 = _math_through(
        @inline(
            function (_u4)
                local _v5 = 1 - _c2 * _u4
                local _v6 = _c2 * _u4
                local lo = _math_min(_v6, _r999_1000)
                local hi = _math_max(_v6, _r1001_1000)
                local _v7 = _math_exp(_math_select(_math_lt(_v6, 1), _q2 * fast_div(lo, 1 - lo), fast_div(c2x, 1 - hi)))
                local f = _math_select(_math_lt(_v6, 1), 1, _q3) * _v7
                return (_v5 * _math_exp(_rm1_2 * _v5^2), f)
            end
        ), (_tau_s - _r1_8 * fast_div(_sigma_s, _n_s)) * _math_rpow(_n_s, Val(-5), Val(3))
    )
    _v9 = _v8[1]
    f = _v8[2]
    x = _c3 * _p_ + _q4 * _v3 + (_c4 * _p_ + b2 * _v9)^2
    h1x = _q5 - fast_div(_q6, k1 + x)
    _F_ = (h1x + f * (h0x - h1x)) * _gx_
    return (; energy = _q7 * (_math_rpow(_n_s, Val(4), Val(3)) * _F_))
end

@inline function _math_value(_f::MathMGGA{:scan_x}, _s2, alpha)
    _R = _math_type(_s2)
    (; _c7, _r1001_1000, _r999_1000, _rm1_2, b1, b2, h0x, mu) = _math_constants(Val(:scan_x), _R)
    (; _b4_p, _q10, _q2, _q3, _q5, _q6, _q8, c2x, k1) = _f.params
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _gx_ = _math_expm1(_c7 * _math_rpow(_u1, Val(-1), Val(4)))
                return (_u1^2 * _math_exp(_q8 * _u1), _gx_)
            end
        ), _s2
    )
    _v3 = _v2[1]
    _gx_ = _v2[2]
    _v7 = _math_through(
        @inline(
            function (_u4)
                local _v5 = 1 - _u4
                local lo = _math_min(_u4, _r999_1000)
                local hi = _math_max(_u4, _r1001_1000)
                local _v6 = _math_exp(_math_select(_math_lt(_u4, 1), _q2 * fast_div(lo, 1 - lo), fast_div(c2x, 1 - hi)))
                local f = _math_select(_math_lt(_u4, 1), 1, _q3) * _v6
                return (_v5 * _math_exp(_rm1_2 * _v5^2), f)
            end
        ), alpha
    )
    _v8 = _v7[1]
    f = _v7[2]
    x = mu * _s2 + _b4_p * _v3 + (b1 * _s2 + b2 * _v8)^2
    h1x = _q5 - fast_div(_q6, k1 + x)
    _F_ = (h1x + f * (h0x - h1x)) * _gx_
    return _q10 * _F_
end

_math_shape(::MathMGGA{:scan_x}) = _ChannelSum()
kind(::MathMGGA{:scan_x}) = :exchange

@inline function _math_exchange_terms(_f::MathMGGA{:scan_x, _T, _P}) where {_T, _P}
    (; a0) = _f.params
    return (AttenuatedExchange{:erf, _T}(a0, 0, 0),)
end
