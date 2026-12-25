# Written by gen/convert.jl from math/gga/pbe_erf_gws_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pbe_erf_gws_x}) = Val(:pbe_erf_gws_x)
_math_external(::Val{:pbe_erf_gws_x}) = (:omega,)
_math_defaults(::Val{:pbe_erf_gws_x}, ::Type{Float64}) = (; alpha_x = 19.0, kappa = 0.804, mu = 0.2195149727645171, omega = 0.5)
_math_defaults(::Val{:pbe_erf_gws_x}, ::Type{Float32}) = (; alpha_x = 19.0f0, kappa = 0.804f0, mu = 0.21951497f0, omega = 0.5f0)
_math_defaults(::Val{:pbe_erf_gws_x}, ::Type{BigFloat}) = (; alpha_x = big"19.0", kappa = big"0.8040", mu = big"0.2195149727645171", omega = big"0.5")
_math_constants(::Val{:pbe_erf_gws_x}, ::Type{Float64}) = (; mlo = 1.0e-9, _rm1_4 = -0.25, _c2 = 7.795554179441508, _c3 = 0.016455307846020558)
_math_constants(::Val{:pbe_erf_gws_x}, ::Type{Float32}) = (; mlo = 1.0f-9, _rm1_4 = -0.25f0, _c2 = 7.795554f0, _c3 = 0.016455308f0)
_math_constants(::Val{:pbe_erf_gws_x}, ::Type{BigFloat}) = (; mlo = big"1e-9", _rm1_4 = big"-2.5e-01", _c2 = big"7.795554179441507917926941835599713488031224591678111889624624951577321034719946e+00", _c3 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02")

@inline function _math_construct(::Val{:pbe_erf_gws_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2, _c3) = _math_constants(Val(:pbe_erf_gws_x), _R)
    (; alpha_x, kappa, mu, omega) = _q
    _q1 = omega / _c2
    _q2 = (-alpha_x) * _q1^2
    _q3 = _c3 * (mu / 14)
    _q4 = kappa * _q3
    return MathGGA{:pbe_erf_gws_x, _T, _P}((; _q..., _q1, _q2, _q3, _q4), (; slater_x = _math_build(Val(:slater_x), _P, _P)), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:pbe_erf_gws_x}, _s::MathChannel)
    _c = _f.components
    _R = _math_type(_s.n)
    (; _rm1_4, mlo) = _math_constants(Val(:pbe_erf_gws_x), _R)
    (; _q1, _q2, _q3, _q4, kappa) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    _v4 = _math_through(
        @inline(
            function (_u1)
                local _m_s_ = fast_invcbrt(_u1)
                local m_s = _q1 * _m_s_
                local att_s = attenuation_erf(m_s)
                local mb_s = _math_min(_math_max(m_s, mlo), 6)
                local _v2 = _math_rpow(mb_s, Val(-2), Val(1))
                local _v3 = mb_s^2
                local num_s = 14 + _math_exp(_rm1_4 * _v2) * (22 + _v2 + 144 * _v3) - 144 * _v3
                return (att_s, num_s * _math_exp(_q2 * _math_rpow(_u1, Val(-2), Val(3))), _math_rpow(_u1, Val(-8), Val(3)))
            end
        ), n_s
    )
    att_s = _v4[1]
    _v5 = _v4[2]
    _v6 = _v4[3]
    _X_s_ = _v5 * (sigma_s * _v6)
    X_s = _q3 * _X_s_
    return (; energy = (_component_channel(_c.slater_x, _s) * att_s) * (1 + _q4 * fast_div(_X_s_, kappa * att_s + X_s)))
end

_math_shape(::MathGGA{:pbe_erf_gws_x}) = _ChannelSum()
kind(::MathGGA{:pbe_erf_gws_x}) = :exchange
