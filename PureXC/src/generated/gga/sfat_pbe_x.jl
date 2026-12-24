# Written by gen/convert.jl from math/gga/sfat_pbe_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:sfat_pbe_x}) = Val(:sfat_pbe_x)
_math_external(::Val{:sfat_pbe_x}) = (:omega,)
_math_defaults(::Val{:sfat_pbe_x}, ::Type{Float64}) = (; omega = 0.44)
_math_defaults(::Val{:sfat_pbe_x}, ::Type{Float32}) = (; omega = 0.44f0)
_math_defaults(::Val{:sfat_pbe_x}, ::Type{BigFloat}) = (; omega = big"0.44")
_math_constants(::Val{:sfat_pbe_x}, ::Type{Float64}) = (; _c1 = 0.016455307846020558, tiny = 1.0e-60, _c3 = 7.795554179441508, _c4 = -0.9305257363491001, _c5 = 28.274333882308138, _c6 = 1.8610514726982001)
_math_constants(::Val{:sfat_pbe_x}, ::Type{Float32}) = (; _c1 = 0.016455308f0, tiny = 0.0f0, _c3 = 7.795554f0, _c4 = -0.9305257f0, _c5 = 28.274334f0, _c6 = 1.8610514f0)
_math_constants(::Val{:sfat_pbe_x}, ::Type{BigFloat}) = (; _c1 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", tiny = big"1e-60", _c3 = big"7.795554179441507917926941835599713488031224591678111889624624951577321034719946e+00", _c4 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c5 = big"2.827433388230813914616379044951552595777452459437595238877450133077034765657599e+01", _c6 = big"1.861051472698200050004020436143334502052358600558004860296870669739440718180096e+00")

@inline function _math_construct(::Val{:sfat_pbe_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c3, _c4, _c5, _c6, tiny) = _math_constants(Val(:sfat_pbe_x), _R)
    (; omega) = _q
    _q1 = max(omega, tiny) / _c3
    _q2 = _c4 * (_c5 / (_c6 * max(omega, tiny)^2))
    return MathGGA{:sfat_pbe_x, _T, _P}((; _q..., _q1, _q2), (; pbe_x = _math_build(Val(:pbe_x), _P, _P)), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:sfat_pbe_x}, _s::MathChannel)
    _c = _f.components
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:sfat_pbe_x), _R)
    (; _q1, _q2) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    _v2 = _math_through(
        @inline(
            function (_u1)
                local F_s = _component_value(_c.pbe_x, _c1 * _u1)
                return fast_sqrt(fast_inv(F_s))
            end
        ), sigma_s * _math_rpow(n_s, Val(-8), Val(3))
    )
    _k_s_ = _v2 * fast_cbrt(n_s)
    att_s = _math_through(
        @inline(
            function (_u3)
                local _a_s_ = fast_inv(_u3)
                local a_s = _q1 * _a_s_
                local att_s = attenuation_yukawa_scaled(a_s)
                return att_s
            end
        ), _k_s_
    )
    return (; energy = _q2 * (n_s^2 * att_s))
end

_math_shape(::MathGGA{:sfat_pbe_x}) = _ChannelSum()
kind(::MathGGA{:sfat_pbe_x}) = :exchange
