# Written by gen/convert.jl from math/gga/ityh_optx_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:ityh_optx_x}) = Val(:ityh_optx_x)
_math_external(::Val{:ityh_optx_x}) = (:omega,)
_math_defaults(::Val{:ityh_optx_x}, ::Type{Float64}) = (; a1 = 1.05151, a2 = 1.43169, gamma = 6.0, omega = 0.2)
_math_defaults(::Val{:ityh_optx_x}, ::Type{Float32}) = (; a1 = 1.05151f0, a2 = 1.43169f0, gamma = 6.0f0, omega = 0.2f0)
_math_defaults(::Val{:ityh_optx_x}, ::Type{BigFloat}) = (; a1 = big"1.05151", a2 = big"1.43169", gamma = big"6.0", omega = big"0.2")
_math_constants(::Val{:ityh_optx_x}, ::Type{Float64}) = (; cx = 0.9305257363491001, tiny = 1.0e-60, _c3 = 7.795554179441508, _c4 = -0.9305257363491001, _c5 = 28.274333882308138, _c6 = 1.8610514726982001)
_math_constants(::Val{:ityh_optx_x}, ::Type{Float32}) = (; cx = 0.9305257f0, tiny = 0.0f0, _c3 = 7.795554f0, _c4 = -0.9305257f0, _c5 = 28.274334f0, _c6 = 1.8610514f0)
_math_constants(::Val{:ityh_optx_x}, ::Type{BigFloat}) = (; cx = big"9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", tiny = big"1e-60", _c3 = big"7.795554179441507917926941835599713488031224591678111889624624951577321034719946e+00", _c4 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c5 = big"2.827433388230813914616379044951552595777452459437595238877450133077034765657599e+01", _c6 = big"1.861051472698200050004020436143334502052358600558004860296870669739440718180096e+00")

@inline function _math_construct(::Val{:ityh_optx_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c3, _c4, _c5, _c6, cx, tiny) = _math_constants(Val(:ityh_optx_x), _R)
    (; a2, gamma, omega) = _q
    _q1 = (a2 / cx) * gamma^2
    _q2 = max(omega, tiny) / _c3
    _q3 = _c4 * (_c5 / (_c6 * max(omega, tiny)^2))
    return MathGGA{:ityh_optx_x, _T, _P}((; _q..., _q1, _q2, _q3), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:ityh_optx_x}, _s::MathChannel)
    (; _q1, _q2, _q3, a1, gamma) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    _v2 = _math_through(
        @inline(
            function (_u1)
                local F_s = a1 + _q1 * fast_div(_u1, 1 + gamma * _u1)^2
                return _math_rpow(F_s, Val(-1), Val(2))
            end
        ), sigma_s * _math_rpow(n_s, Val(-8), Val(3))
    )
    _k_s_ = _v2 * fast_cbrt(n_s)
    att_s = _math_through(
        @inline(
            function (_u3)
                local _a_s_ = fast_inv(_u3)
                local a_s = _q2 * _a_s_
                local att_s = attenuation_erf_scaled(a_s)
                return att_s
            end
        ), _k_s_
    )
    return (; energy = _q3 * (n_s^2 * att_s))
end

_math_shape(::MathGGA{:ityh_optx_x}) = _ChannelSum()
kind(::MathGGA{:ityh_optx_x}) = :exchange
