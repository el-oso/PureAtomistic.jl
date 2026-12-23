# Written by gen/convert.jl from math/mgga/tm_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:tm_x}) = Val(:tm_x)
_math_external(::Val{:tm_x}) = ()
_math_defaults(::Val{:tm_x}, ::Type{Float64}) = (; b = 0.0, beta = 79.873, lambda = 0.6866)
_math_defaults(::Val{:tm_x}, ::Type{Float32}) = (; b = 0.0f0, beta = 79.873f0, lambda = 0.6866f0)
_math_defaults(::Val{:tm_x}, ::Type{BigFloat}) = (; b = big"0.0", beta = big"79.873", lambda = big"0.6866")
_math_file(::Val{:revtm_x}) = Val(:tm_x)
_math_external(::Val{:revtm_x}) = ()
_math_defaults(::Val{:revtm_x}, ::Type{Float64}) = (; b = 0.4, beta = 79.873, lambda = 0.6866)
_math_defaults(::Val{:revtm_x}, ::Type{Float32}) = (; b = 0.4f0, beta = 79.873f0, lambda = 0.6866f0)
_math_defaults(::Val{:revtm_x}, ::Type{BigFloat}) = (; b = big"0.4", beta = big"79.873", lambda = big"0.6866")
_math_constants(::Val{:tm_x}, ::Type{Float64}) = (; _r1_8 = 0.125, _r10_81 = 0.12345679012345678, _c1 = 0.0011286219373127955, _c2 = 0.21940410461360743, _c3 = 0.02742551307670093, _c4 = 0.0030472792307445476, _r7_9 = 0.7777777777777778, _r9_20 = 0.45, _c5 = 0.010970205230680371, _c6 = 0.016455307846020558, _r146_2025 = 0.07209876543209877, _r73_675 = 0.10814814814814815, _c7 = -0.9305257363491001, _c8 = 11.51871549221439, _c9 = 9.790908168382233, _r1_2 = 0.5)
_math_constants(::Val{:tm_x}, ::Type{Float32}) = (; _r1_8 = 0.125f0, _r10_81 = 0.12345679f0, _c1 = 0.001128622f0, _c2 = 0.2194041f0, _c3 = 0.027425513f0, _c4 = 0.0030472793f0, _r7_9 = 0.7777778f0, _r9_20 = 0.45f0, _c5 = 0.010970205f0, _c6 = 0.016455308f0, _r146_2025 = 0.07209876f0, _r73_675 = 0.10814815f0, _c7 = -0.9305257f0, _c8 = 11.518716f0, _c9 = 9.790908f0, _r1_2 = 0.5f0)
_math_constants(::Val{:tm_x}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01", _r10_81 = big"1.234567901234567901234567901234567901234567901234567901234567901234567901234566e-01", _c1 = big"1.128621937312795439444306241180902193528636377346698112544473190318708749829583e-03", _c2 = big"2.194041046136074334279731332855673864219669117561981130786455881979569809668721e-01", _c3 = big"2.742551307670092917849664166069592330274586396952476413483069852474462262085901e-02", _c4 = big"3.047279230744547686499626851188435922527318218836084903870077613860513624539875e-03", _r7_9 = big"7.777777777777777777777777777777777777777777777777777777777777777777777777777739e-01", _r9_20 = big"4.499999999999999999999999999999999999999999999999999999999999999999999999999983e-01", _c5 = big"1.097020523068037167139865666427836932109834558780990565393227940989784904834363e-02", _c6 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _r146_2025 = big"7.209876543209876543209876543209876543209876543209876543209876543209876543209845e-02", _r73_675 = big"1.081481481481481481481481481481481481481481481481481481481481481481481481481477e-01", _c7 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c8 = big"1.151871549221439025496858949749228778715326286720040093662889338039274150076075e+01", _c9 = big"9.790908168382231716723301072868444619080273437120340796134559373333830275646665e+00", _r1_2 = big"5e-01")

@inline function _math_construct(::Val{:tm_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2, _c6, _c8, _c9, _r1_2) = _math_constants(Val(:tm_x), _R)
    (; b, beta, lambda) = _q
    _q1 = _c8 * (2 * lambda - 1)^2 / 27
    _q2 = beta * (_c6 * (2 * lambda - 1)^2)^2
    _q3 = _c9 * (2 * lambda - 1)^2 / 54
    _q4 = 3 * (lambda^2 - lambda + _r1_2)
    _q5 = _c2 * b
    return MathMGGA{:tm_x, _T, _P}((; _q..., _q1, _q2, _q3, _q4, _q5), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:tm_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3, _c4, _c5, _c6, _c7, _r10_81, _r146_2025, _r1_8, _r73_675, _r7_9, _r9_20) = _math_constants(Val(:tm_x), _R)
    (; _q1, _q2, _q3, _q4, _q5) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _tau_s = _s.tau
    _v1 = fast_div(_sigma_s, _n_s)
    _v4 = _math_through(
        @inline(
            function (_u2)
                local zw = _math_min(_r1_8 * _u2, 1)
                local _v3 = zw^3
                local w = fast_div(zw^2 + 3 * _v3, (1 + _v3)^2)
                return (w, zw)
            end
        ), fast_div(_v1, _tau_s)
    )
    w = _v4[1]
    zw = _v4[2]
    _p_ = _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    _v7 = _math_through(
        @inline(
            function (_u5)
                local _v6 = 1 + _q1 * _u5 + _q2 * _u5^2
                return (_math_rpow(_v6, Val(-1), Val(5)), _math_rpow(_v6, Val(2), Val(5)), (_r10_81 + _c1 * _u5) * _u5)
            end
        ), _p_
    )
    _v8 = _v7[1]
    _v9 = _v7[2]
    _v10 = _v7[3]
    _v11 = (_tau_s - _r1_8 * _v1) * _math_rpow(_n_s, Val(-5), Val(3))
    r = _c2 * _v11 + _c3 * _p_
    R = 1 + _q3 * _p_ - (r - _q4 * (-1 + r - _c4 * _p_))
    Fdme = _v8 + _r7_9 * fast_div(R, _v9)
    _v14 = _math_through(
        @inline(
            function (_u12)
                local _v13 = -1 + _c2 * _u12
                return fast_div(_v13, fast_sqrt(1 + _q5 * (_u12 * _v13)))
            end
        ), _v11
    )
    qt = _r9_20 * _v14 + _c5 * _p_
    _v15 = _c6 * _v10 + _r146_2025 * qt^2 - _r73_675 * ((qt * zw) * (1 - zw))
    Fsc = _math_rpow0(1 + 10 * _v15, Val(1), Val(10))
    return (; energy = _c7 * (_math_rpow(_n_s, Val(4), Val(3)) * (w * Fdme + (1 - w) * Fsc)))
end

_math_shape(::MathMGGA{:tm_x}) = _ChannelSum()
kind(::MathMGGA{:tm_x}) = :exchange
