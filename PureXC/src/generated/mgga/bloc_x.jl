# Written by gen/convert.jl from math/mgga/bloc_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:bloc_x}) = Val(:bloc_x)
_math_external(::Val{:bloc_x}) = ()
_math_defaults(::Val{:bloc_x}, ::Type{Float64}) = (; az = 4.0, b = 0.4, bz = -3.3, c = 1.59096, e = 1.537, kappa = 0.804, mu = 0.21951)
_math_defaults(::Val{:bloc_x}, ::Type{Float32}) = (; az = 4.0f0, b = 0.4f0, bz = -3.3f0, c = 1.59096f0, e = 1.537f0, kappa = 0.804f0, mu = 0.21951f0)
_math_defaults(::Val{:bloc_x}, ::Type{BigFloat}) = (; az = big"4.0", b = big"0.40", bz = big"-3.3", c = big"1.59096", e = big"1.537", kappa = big"0.804", mu = big"0.21951")
_math_constants(::Val{:bloc_x}, ::Type{Float64}) = (; _r1_8 = 0.125, _r1_64 = 0.015625, mug = 0.12345679012345678, _c1 = 0.016455307846020558, _c2 = 0.21940410461360743, _r9_20 = 0.45, _c3 = 0.010970205230680371, _c4 = 0.0822765392301028, _c5 = 0.6582123138408223, _r146_2025 = 0.07209876543209877, _c6 = 0.003186345372013455, _c7 = -0.9305257363491001, _c8 = 4.127071426723148e-6, _r1_720 = 0.001388888888888889, _c9 = 4.455721464706743e-6)
_math_constants(::Val{:bloc_x}, ::Type{Float32}) = (; _r1_8 = 0.125f0, _r1_64 = 0.015625f0, mug = 0.12345679f0, _c1 = 0.016455308f0, _c2 = 0.2194041f0, _r9_20 = 0.45f0, _c3 = 0.010970205f0, _c4 = 0.08227654f0, _c5 = 0.6582123f0, _r146_2025 = 0.07209876f0, _c6 = 0.0031863453f0, _c7 = -0.9305257f0, _c8 = 4.1270714f-6, _r1_720 = 0.0013888889f0, _c9 = 4.4557214f-6)
_math_constants(::Val{:bloc_x}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01", _r1_64 = big"1.5625e-02", mug = big"1.234567901234567901234567901234567901234567901234567901234567901234567901234566e-01", _c1 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c2 = big"2.194041046136074334279731332855673864219669117561981130786455881979569809668721e-01", _r9_20 = big"4.499999999999999999999999999999999999999999999999999999999999999999999999999983e-01", _c3 = big"1.097020523068037167139865666427836932109834558780990565393227940989784904834363e-02", _c4 = big"8.227653923010278753548992498208776990823759190857429240449209557423386786257676e-02", _c5 = big"6.58212313840822300283919399856702159265900735268594339235936764593870942900614e-01", _r146_2025 = big"7.209876543209876543209876543209876543209876543209876543209876543209876543209845e-02", _c6 = big"3.186345372013454893905039409484813572085989101929543498206716693621094781720191e-03", _c7 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c8 = big"4.127071426723147689859591053433595481728013979689797422937991796695524213168649e-06", _r1_720 = big"1.388888888888888888888888888888888888888888888888888888888888888888888888888883e-03", _c9 = big"4.455721464706742703625339959686933221279427887863829304760432062488568869597198e-06")

@inline function _math_construct(::Val{:bloc_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1, _c2, _c8, _c9, _r1_720, _r1_8) = _math_constants(Val(:bloc_x), _R)
    (; b, bz, e, kappa, mu) = _q
    _q7 = 1 + kappa
    _q8 = kappa^2
    _q1 = _r1_8 * bz
    _q2 = _c2 * b
    _q3 = _c8 / kappa
    _q4 = _r1_720 * sqrt(e)
    _q5 = _c9 * (e * mu)
    _q6 = _c1 * sqrt(e)
    return MathMGGA{:bloc_x, _T, _P}((; _q..., _q7, _q8, _q1, _q2, _q3, _q4, _q5, _q6), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:bloc_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3, _c4, _c5, _c6, _c7, _r146_2025, _r1_64, _r1_8, _r9_20, mug) = _math_constants(Val(:bloc_x), _R)
    (; _q1, _q2, _q3, _q4, _q5, _q6, _q7, _q8, az, c, kappa) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _tau_s = _s.tau
    _v1 = fast_div(_sigma_s, _n_s)
    _v2 = fast_div(_v1, _tau_s)
    _v5 = _math_through(
        @inline(
            function (_u3)
                local _v4 = _u3^2
                return (fast_div(_math_pow(_r1_8 * _u3, az + _q1 * _u3), (1 + _r1_64 * _v4)^2), _v4)
            end
        ), _v2
    )
    _v6 = _v5[1]
    _v7 = _v5[2]
    _p_ = _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    _c1_ = (mug + c * _v6) * _p_
    c1 = _c1 * _c1_
    _v8 = (_tau_s - _r1_8 * _v1) * _math_rpow(_n_s, Val(-5), Val(3))
    _v11 = _math_through(
        @inline(
            function (_u9)
                local _v10 = -1 + _c2 * _u9
                return fast_div(_v10, fast_sqrt(1 + _q2 * (_u9 * _v10)))
            end
        ), _v8
    )
    qb = _r9_20 * _v11 + _c3 * _p_
    dz = _c4 * _p_ + _c5 * _v8
    _v13 = _math_through(@inline((_u12) -> fast_sqrt(9 + _u12^2)), dz)
    _rt_ = _v2 * _v13
    c2 = _r146_2025 * qb^2 - _c6 * (qb * _rt_)
    c3 = _q3 * _p_^2 + _q4 * _v7 + _q5 * _p_^3
    x = fast_div(c1 + c2 + c3, (1 + _q6 * _p_)^2)
    F = _q7 - fast_div(_q8, kappa + x)
    return (; energy = _c7 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathMGGA{:bloc_x}) = _ChannelSum()
kind(::MathMGGA{:bloc_x}) = :exchange
