# Written by gen/convert.jl from math/hyb/pjs18_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pjs18_x}) = Val(:pjs18_x)
_math_density(::Val{:pjs18_x}) = 1.0e-14
_math_external(::Val{:pjs18_x}) = (:omega,)
_math_defaults(::Val{:pjs18_x}, ::Type{Float64}) = (; beta = 79.873, lambda = 0.6866, omega = 0.33)
_math_defaults(::Val{:pjs18_x}, ::Type{Float32}) = (; beta = 79.873f0, lambda = 0.6866f0, omega = 0.33f0)
_math_defaults(::Val{:pjs18_x}, ::Type{BigFloat}) = (; beta = big"79.873", lambda = big"0.6866", omega = big"0.33")
_math_constants(::Val{:pjs18_x}, ::Type{Float64}) = (; K = 4.557799872345597, _r1_72 = 0.013888888888888888, _c2 = 0.17064763692169468, _c3 = -0.9305257363491001, _c4 = 15.19266624115199, tiny = 1.0e-60, _c6 = 0.42661909230423667, _c7 = 0.016455307846020558, _c8 = 7.795554179441508, _r1_2 = 0.5, _r7_18 = 0.3888888888888889, _c9 = 4.0315504222750365)
_math_constants(::Val{:pjs18_x}, ::Type{Float32}) = (; K = 4.5578f0, _r1_72 = 0.013888889f0, _c2 = 0.17064764f0, _c3 = -0.9305257f0, _c4 = 15.192666f0, tiny = 0.0f0, _c6 = 0.42661908f0, _c7 = 0.016455308f0, _c8 = 7.795554f0, _r1_2 = 0.5f0, _r7_18 = 0.3888889f0, _c9 = 4.0315504f0)
_math_constants(::Val{:pjs18_x}, ::Type{BigFloat}) = (; K = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _r1_72 = big"1.388888888888888888888888888888888888888888888888888888888888888888888888888886e-02", _c2 = big"1.706476369216946704439791036665524116615298202548207546167243463761887629742341e-01", _c3 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c4 = big"1.519266624115199045762721253199768452838493793966691364908677624581394167660194e+01", tiny = big"1e-60", _c6 = big"4.26619092304236676109947759166381029153824550637051886541810865940471907435583e-01", _c7 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c8 = big"7.795554179441507917926941835599713488031224591678111889624624951577321034719946e+00", _r1_2 = big"5e-01", _r7_18 = big"3.88888888888888888888888888888888888888888888888888888888888888888888888888887e-01", _c9 = big"4.03155042227503658923900632412230072550364200352014032782011268313745952526629e+00")

@inline function _math_construct(::Val{:pjs18_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c4, _c6, _c7, _c8, _c9, _r1_2, _r7_18, tiny) = _math_constants(Val(:pjs18_x), _R)
    (; beta, lambda, omega) = _q
    _q6 = _c4 / max(omega, tiny)^2
    _q1 = _c6 * (2 * lambda - 1)^2
    _q2 = beta * (_c7 * (2 * lambda - 1)^2)^2
    _q3 = max(omega, tiny) / _c8
    _q4 = 3 * (lambda^2 - lambda + _r1_2)
    _q5 = _r7_18 * (2 * lambda - 1)^2
    _q7 = _c9 * (2 * lambda - 1)^2 / 54
    return MathMGGA{:pjs18_x, _T, _P}((; _q..., _q6, _q1, _q2, _q3, _q4, _q5, _q7), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:pjs18_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; K, _c2, _c3, _r1_72) = _math_constants(Val(:pjs18_x), _R)
    (; _q1, _q2, _q3, _q4, _q5, _q6, _q7) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    tau_s = _s.tau
    _H_s_ = sigma_s * _math_rpow(n_s, Val(-8), Val(3))
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = 1 + _q1 * _u1 + _q2 * _u1^2
                local f_s = _math_rpow(_v2, Val(1), Val(10))
                return (f_s, _math_rpow(_v2, Val(2), Val(5)))
            end
        ), _H_s_
    )
    f_s = _v3[1]
    _v4 = _v3[2]
    _v6 = _math_through(
        @inline(
            function (_u5)
                local _A_s_ = fast_inv(_u5)
                local A_s = _q3 * _A_s_
                local J1_s = attenuation_erf_scaled(A_s)
                local J2_s = attenuation_j2(A_s)
                local J3_s = attenuation_j3(A_s)
                return (J1_s, J2_s, J3_s)
            end
        ), fast_cbrt(n_s) * f_s
    )
    J1_s = _v6[1]
    J2_s = _v6[2]
    J3_s = _v6[3]
    _v7 = -K + tau_s * _math_rpow(n_s, Val(-5), Val(3))
    _G_s_ = _q4 * (_v7 - _r1_72 * _H_s_) - _v7 + _q5 * _H_s_
    _v8 = _q6 * (_math_rpow(n_s, Val(2), Val(3)) * J1_s) + _c2 * fast_div(J2_s * _G_s_, _v4) + _q7 * fast_div(J3_s * _H_s_, _v4)
    return (; energy = _c3 * (_math_rpow(n_s, Val(4), Val(3)) * _v8))
end

_math_shape(::MathMGGA{:pjs18_x}) = _ChannelSum()
kind(::MathMGGA{:pjs18_x}) = :exchange

@inline function _math_exchange_terms(_f::MathMGGA{:pjs18_x, _T, _P}) where {_T, _P}
    (; omega) = _f.params
    return (AttenuatedExchange{:erf, _T}(1, -1, omega),)
end
