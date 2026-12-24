# Written by gen/convert.jl from math/mgga/revtpss_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:revtpss_x}) = Val(:revtpss_x)
_math_external(::Val{:revtpss_x}) = ()
_math_defaults(::Val{:revtpss_x}, ::Type{Float64}) = (; b = 0.4, c = 2.35203946, e = 2.16769874, kappa = 0.804, mu = 0.14)
_math_defaults(::Val{:revtpss_x}, ::Type{Float32}) = (; b = 0.4f0, c = 2.3520396f0, e = 2.1676986f0, kappa = 0.804f0, mu = 0.14f0)
_math_defaults(::Val{:revtpss_x}, ::Type{BigFloat}) = (; b = big"0.40", c = big"2.35203946", e = big"2.16769874", kappa = big"0.804", mu = big"0.14")
_math_constants(::Val{:revtpss_x}, ::Type{Float64}) = (; _r1_8 = 0.125, _c1 = 0.6582123138408223, _c2 = 0.0822765392301028, _c3 = 0.21940410461360743, _r9_20 = 0.45, _c4 = 0.010970205230680371, _c5 = 0.016455307846020558, _r10_81 = 0.12345679012345678, _r146_2025 = 0.07209876543209877, _c6 = 0.02549076297610764, _c7 = -0.9305257363491001, _r2_3 = 0.6666666666666666, _r100_6561 = 0.015241579027587259, _c8 = 0.00027077715630730573, _r4_45 = 0.08888888888888889, _c9 = 4.455721464706743e-6)
_math_constants(::Val{:revtpss_x}, ::Type{Float32}) = (; _r1_8 = 0.125f0, _c1 = 0.6582123f0, _c2 = 0.08227654f0, _c3 = 0.2194041f0, _r9_20 = 0.45f0, _c4 = 0.010970205f0, _c5 = 0.016455308f0, _r10_81 = 0.12345679f0, _r146_2025 = 0.07209876f0, _c6 = 0.025490763f0, _c7 = -0.9305257f0, _r2_3 = 0.6666667f0, _r100_6561 = 0.015241579f0, _c8 = 0.00027077715f0, _r4_45 = 0.08888889f0, _c9 = 4.4557214f-6)
_math_constants(::Val{:revtpss_x}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01", _c1 = big"6.58212313840822300283919399856702159265900735268594339235936764593870942900614e-01", _c2 = big"8.227653923010278753548992498208776990823759190857429240449209557423386786257676e-02", _c3 = big"2.194041046136074334279731332855673864219669117561981130786455881979569809668721e-01", _r9_20 = big"4.499999999999999999999999999999999999999999999999999999999999999999999999999983e-01", _c4 = big"1.097020523068037167139865666427836932109834558780990565393227940989784904834363e-02", _c5 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _r10_81 = big"1.234567901234567901234567901234567901234567901234567901234567901234567901234566e-01", _r146_2025 = big"7.209876543209876543209876543209876543209876543209876543209876543209876543209845e-02", _c6 = big"2.549076297610763915124031527587850857668791281543634798565373354896875825376153e-02", _c7 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _r2_3 = big"6.666666666666666666666666666666666666666666666666666666666666666666666666666695e-01", _r100_6561 = big"1.524157902758725803993293705227861606462429507696997408931565310166133211400698e-02", _c8 = big"2.707771563073057199316877690157781995561749972074476089189616417811933436259943e-04", _r4_45 = big"8.888888888888888888888888888888888888888888888888888888888888888888888888888848e-02", _c9 = big"4.455721464706742703625339959686933221279427887863829304760432062488568869597198e-06")

@inline function _math_construct(::Val{:revtpss_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c3, _c5, _c8, _c9, _r100_6561, _r4_45) = _math_constants(Val(:revtpss_x), _R)
    (; b, e, kappa, mu) = _q
    _q6 = 1 + kappa
    _q1 = _c3 * b
    _q8 = _r100_6561 / kappa
    _q2 = _c8 * _q8
    _q10 = sqrt(e)
    _q3 = _r4_45 * _q10
    _q9 = e * mu
    _q4 = _c9 * _q9
    _q5 = _c5 * _q10
    _q7 = 1 / kappa
    return MathMGGA{:revtpss_x, _T, _P}((; _q..., _q6, _q1, _q8, _q2, _q10, _q3, _q9, _q4, _q5, _q7), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:revtpss_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3, _c4, _c5, _c6, _c7, _r10_81, _r146_2025, _r1_8, _r9_20) = _math_constants(Val(:revtpss_x), _R)
    (; _q1, _q2, _q3, _q4, _q5, _q6, _q7, c, kappa) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _tau_s = _s.tau
    _v1 = (_tau_s - _r1_8 * fast_div(_sigma_s, _n_s)) * _math_rpow(_n_s, Val(-5), Val(3))
    _v2 = _c1 * _v1
    _p_ = _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    _v3 = _c2 * _p_
    dz = _v3 + _v2
    z = _math_select(_math_lt(_v2, _v3), 1 - _c1 * fast_div(_v1, dz), _c2 * fast_div(_p_, dz))
    _v6 = _math_through(
        @inline(
            function (_u4)
                local _v5 = _u4^2
                return (fast_div(_u4^3, (1 + _v5)^2), _v5)
            end
        ), z
    )
    _v7 = _v6[1]
    _v8 = _v6[2]
    _v11 = _math_through(
        @inline(
            function (_u9)
                local _v10 = -1 + _c3 * _u9
                return fast_div(_v10, fast_sqrt(1 + _q1 * (_u9 * _v10)))
            end
        ), _v1
    )
    q = _r9_20 * _v11 + _c4 * _p_
    _v13 = _math_through(@inline((_u12) -> fast_sqrt(9 + _u12^2)), dz)
    _rt_ = z * _v13
    x2 = _c5 * ((_r10_81 + c * _v7) * _p_) + _r146_2025 * q^2 - _c6 * (q * _rt_)
    x4 = _q2 * _p_^2 + _q3 * _v8 + _q4 * _p_^3
    x = fast_div(x2 + x4, (1 + _q5 * _p_)^2)
    return (; energy = _c7 * (_math_rpow(_n_s, Val(4), Val(3)) * (_q6 - fast_div(kappa, 1 + _q7 * x))))
end

@inline function _math_value(_f::MathMGGA{:revtpss_x}, _s2, alpha)
    _R = _math_type(_s2)
    (; _c6, _r10_81, _r146_2025, _r2_3, _r9_20) = _math_constants(Val(:revtpss_x), _R)
    (; _q10, _q3, _q6, _q7, _q8, _q9, b, c, kappa) = _f.params
    _v1 = 3 * alpha
    _v2 = 5 * _s2
    dz = _v2 + _v1
    z = _math_select(_math_lt(_v1, _v2), 1 - 3 * fast_div(alpha, dz), 5 * fast_div(_s2, dz))
    _v5 = _math_through(
        @inline(
            function (_u3)
                local _v4 = _u3^2
                return (fast_div(_u3^3, (1 + _v4)^2), _v4)
            end
        ), z
    )
    _v6 = _v5[1]
    _v7 = _v5[2]
    _v10 = _math_through(
        @inline(
            function (_u8)
                local _v9 = -1 + _u8
                return fast_div(_v9, fast_sqrt(1 + b * (_u8 * _v9)))
            end
        ), alpha
    )
    q = _r9_20 * _v10 + _r2_3 * _s2
    _v12 = _math_through(@inline((_u11) -> fast_sqrt(9 + _u11^2)), dz)
    _rt_ = z * _v12
    x2 = (_r10_81 + c * _v6) * _s2 + _r146_2025 * q^2 - _c6 * (q * _rt_)
    x4 = _q8 * _s2^2 + _q3 * _v7 + _q9 * _s2^3
    x = fast_div(x2 + x4, (1 + _q10 * _s2)^2)
    return _q6 - fast_div(kappa, 1 + _q7 * x)
end

_math_shape(::MathMGGA{:revtpss_x}) = _ChannelSum()
kind(::MathMGGA{:revtpss_x}) = :exchange
