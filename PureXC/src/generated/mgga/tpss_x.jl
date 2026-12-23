# Written by gen/convert.jl from math/mgga/tpss_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:tpss_x}) = Val(:tpss_x)
_math_external(::Val{:tpss_x}) = ()
_math_defaults(::Val{:tpss_x}, ::Type{Float64}) = (; b = 0.4, c = 1.59096, e = 1.537, kappa = 0.804, mu = 0.21951)
_math_defaults(::Val{:tpss_x}, ::Type{Float32}) = (; b = 0.4f0, c = 1.59096f0, e = 1.537f0, kappa = 0.804f0, mu = 0.21951f0)
_math_defaults(::Val{:tpss_x}, ::Type{BigFloat}) = (; b = big"0.40", c = big"1.59096", e = big"1.537", kappa = big"0.8040", mu = big"0.21951")
_math_file(::Val{:modtpss_x}) = Val(:tpss_x)
_math_external(::Val{:modtpss_x}) = ()
_math_defaults(::Val{:modtpss_x}, ::Type{Float64}) = (; b = 0.4, c = 1.38496, e = 1.37, kappa = 0.804, mu = 0.252)
_math_defaults(::Val{:modtpss_x}, ::Type{Float32}) = (; b = 0.4f0, c = 1.38496f0, e = 1.37f0, kappa = 0.804f0, mu = 0.252f0)
_math_defaults(::Val{:modtpss_x}, ::Type{BigFloat}) = (; b = big"0.40", c = big"1.38496", e = big"1.37", kappa = big"0.8040", mu = big"0.252")
_math_constants(::Val{:tpss_x}, ::Type{Float64}) = (; _r1_8 = 0.125, _c1 = 0.0822765392301028, _c2 = 0.6582123138408223, _c3 = 0.006769428907682643, _c4 = 0.21940410461360743, _r9_20 = 0.45, _c5 = 0.010970205230680371, _c6 = 0.016455307846020558, _r10_81 = 0.12345679012345678, _r146_2025 = 0.07209876543209877, _c7 = 0.002097291760008972, _c8 = -0.9305257363491001, _c9 = 0.00027077715630730573, _r100_6561 = 0.015241579027587259, _c10 = 0.0006017270140162349, _c11 = 4.455721464706743e-6)
_math_constants(::Val{:tpss_x}, ::Type{Float32}) = (; _r1_8 = 0.125f0, _c1 = 0.08227654f0, _c2 = 0.6582123f0, _c3 = 0.006769429f0, _c4 = 0.2194041f0, _r9_20 = 0.45f0, _c5 = 0.010970205f0, _c6 = 0.016455308f0, _r10_81 = 0.12345679f0, _r146_2025 = 0.07209876f0, _c7 = 0.0020972919f0, _c8 = -0.9305257f0, _c9 = 0.00027077715f0, _r100_6561 = 0.015241579f0, _c10 = 0.000601727f0, _c11 = 4.4557214f-6)
_math_constants(::Val{:tpss_x}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01", _c1 = big"8.227653923010278753548992498208776990823759190857429240449209557423386786257676e-02", _c2 = big"6.58212313840822300283919399856702159265900735268594339235936764593870942900614e-01", _c3 = big"6.769428907682642998292194225394454988904374930186190222974041044529833590649841e-03", _c4 = big"2.194041046136074334279731332855673864219669117561981130786455881979569809668721e-01", _r9_20 = big"4.499999999999999999999999999999999999999999999999999999999999999999999999999983e-01", _c5 = big"1.097020523068037167139865666427836932109834558780990565393227940989784904834363e-02", _c6 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _r10_81 = big"1.234567901234567901234567901234567901234567901234567901234567901234567901234566e-01", _r146_2025 = big"7.209876543209876543209876543209876543209876543209876543209876543209876543209845e-02", _c7 = big"2.097291760008971858033779632670884991292137998534261531499645649687451007003598e-03", _c8 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c9 = big"2.707771563073057199316877690157781995561749972074476089189616417811933436259943e-04", _r100_6561 = big"1.524157902758725803993293705227861606462429507696997408931565310166133211400698e-02", _c10 = big"6.017270140162349331815283755906182212359444382387724642643592039582074302799864e-04", _c11 = big"4.455721464706742703625339959686933221279427887863829304760432062488568869597198e-06")

@inline function _math_construct(::Val{:tpss_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c10, _c11, _c3, _c4, _c6, _c9, _r100_6561) = _math_constants(Val(:tpss_x), _R)
    (; b, c, e, kappa, mu) = _q
    _q7 = 1 + kappa
    _q2 = _c3 * c
    _q1 = _c4 * b
    _q3 = _c9 * (_r100_6561 / kappa)
    _q4 = _c10 * sqrt(e)
    _q5 = _c11 * (e * mu)
    _q6 = _c6 * sqrt(e)
    _q8 = 1 / kappa
    return MathMGGA{:tpss_x, _T, _P}((; _q..., _q7, _q2, _q1, _q3, _q4, _q5, _q6, _q8), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:tpss_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3, _c4, _c5, _c6, _c7, _c8, _r10_81, _r146_2025, _r1_8, _r9_20) = _math_constants(Val(:tpss_x), _R)
    (; _q1, _q2, _q3, _q4, _q5, _q6, _q7, _q8, kappa) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _tau_s = _s.tau
    _p_ = _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    _v1 = (_tau_s - _r1_8 * fast_div(_sigma_s, _n_s)) * _math_rpow(_n_s, Val(-5), Val(3))
    dz = _c1 * _p_ + _c2 * _v1
    _z_ = fast_div(_p_, dz)
    _v4 = _math_through(
        @inline(
            function (_u2)
                local _v3 = _u2^2
                return (fast_div(_v3, (1 + _c3 * _v3)^2), _v3)
            end
        ), _z_
    )
    _v5 = _v4[1]
    _v6 = _v4[2]
    _v9 = _math_through(
        @inline(
            function (_u7)
                local _v8 = -1 + _c4 * _u7
                return fast_div(_v8, fast_sqrt(1 + _q1 * (_u7 * _v8)))
            end
        ), _v1
    )
    q = _r9_20 * _v9 + _c5 * _p_
    _v11 = _math_through(@inline((_u10) -> fast_sqrt(9 + _u10^2)), dz)
    _rt_ = _z_ * _v11
    x2 = _c6 * ((_r10_81 + _q2 * _v5) * _p_) + _r146_2025 * q^2 - _c7 * (q * _rt_)
    x4 = _q3 * _p_^2 + _q4 * _v6 + _q5 * _p_^3
    x = fast_div(x2 + x4, (1 + _q6 * _p_)^2)
    return (; energy = _c8 * (_math_rpow(_n_s, Val(4), Val(3)) * (_q7 - fast_div(kappa, 1 + _q8 * x))))
end

_math_shape(::MathMGGA{:tpss_x}) = _ChannelSum()
kind(::MathMGGA{:tpss_x}) = :exchange
