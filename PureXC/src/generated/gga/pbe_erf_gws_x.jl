# Written by gen/convert.jl from math/gga/pbe_erf_gws_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pbe_erf_gws_x}) = Val(:pbe_erf_gws_x)
_math_external(::Val{:pbe_erf_gws_x}) = (:omega,)
_math_defaults(::Val{:pbe_erf_gws_x}, ::Type{Float64}) = (; alpha_x = 19.0, kappa = 0.804, mu = 0.2195149727645171, omega = 0.5)
_math_defaults(::Val{:pbe_erf_gws_x}, ::Type{Float32}) = (; alpha_x = 19.0f0, kappa = 0.804f0, mu = 0.21951497f0, omega = 0.5f0)
_math_defaults(::Val{:pbe_erf_gws_x}, ::Type{BigFloat}) = (; alpha_x = big"19.0", kappa = big"0.8040", mu = big"0.2195149727645171", omega = big"0.5")
_math_constants(::Val{:pbe_erf_gws_x}, ::Type{Float64}) = (; mlo = 1.0e-9, _r3_2 = 1.5, _rm1_4 = -0.25, _c2 = 14.179630807244129, _r1_2 = 0.5, _c3 = 7.795554179441508, _c4 = 0.016455307846020558, b0 = 0.08641975308641975)
_math_constants(::Val{:pbe_erf_gws_x}, ::Type{Float32}) = (; mlo = 1.0f-9, _r3_2 = 1.5f0, _rm1_4 = -0.25f0, _c2 = 14.179631f0, _r1_2 = 0.5f0, _c3 = 7.795554f0, _c4 = 0.016455308f0, b0 = 0.086419754f0)
_math_constants(::Val{:pbe_erf_gws_x}, ::Type{BigFloat}) = (; mlo = big"1e-9", _r3_2 = big"1.5e+00", _rm1_4 = big"-2.5e-01", _c2 = big"1.41796308072441282183853398667291614623803956489790970257104623188232902767282e+01", _r1_2 = big"5e-01", _c3 = big"7.795554179441507917926941835599713488031224591678111889624624951577321034719946e+00", _c4 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", b0 = big"8.641975308641975308641975308641975308641975308641975308641975308641975308641933e-02")

@inline function _math_construct(::Val{:pbe_erf_gws_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c3, _c4, b0) = _math_constants(Val(:pbe_erf_gws_x), _R)
    (; alpha_x, kappa, mu, omega) = _q
    _q3 = 1 + kappa
    _q1 = omega / _c3
    _q2 = (-alpha_x) * _q1^2
    _q4 = _c4 * (mu / b0) / kappa
    return MathGGA{:pbe_erf_gws_x, _T, _P}((; _q..., _q3, _q1, _q2, _q4), (; sr = _math_build(Val(:erf_x), _P, _P, (; omega = omega))), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:pbe_erf_gws_x}, _s::MathChannel)
    _c = _f.components
    _R = _math_type(_s.n)
    (; _c2, _r1_2, _r3_2, _rm1_4, mlo) = _math_constants(Val(:pbe_erf_gws_x), _R)
    (; _q1, _q2, _q3, _q4, kappa) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    _v5 = _math_through(
        @inline(
            function (_u1)
                local _m_s_ = fast_invcbrt(_u1)
                local m_s = _q1 * _m_s_
                local mb_s = _math_min(_math_max(m_s, mlo), _r3_2)
                local _v2 = mb_s^2
                local _c2_s_ = _v2 * (-7 + 72 * _v2)
                local c2_s = 2 * _c2_s_
                local _v3 = _math_ipow(mb_s, Val(4))
                local c1_s = 1 + 22 * _v2 + 144 * _v3
                local decay_s = _math_exp(_rm1_4 * _math_rpow(mb_s, Val(-2), Val(1)))
                local _v4 = -3 + (32 * _v3 - 24 * _v2) + _c2 * (mb_s * (1 - decay_s * _math_erfcx(fast_div(_r1_2, mb_s))))
                local c4_s = _v2 * _v4
                local _c3_s_ = _v3 * (1 - 2 * _v2)
                local b_s = fast_div(c2_s - c1_s * decay_s, 54 * c4_s + 864 * (_c3_s_ * decay_s))
                local _bsr_s_ = b_s * _math_exp(_q2 * _math_rpow(_u1, Val(-2), Val(3)))
                return (_bsr_s_, _math_rpow(_u1, Val(-8), Val(3)))
            end
        ), n_s
    )
    _bsr_s_ = _v5[1]
    _v6 = _v5[2]
    F_s = _q3 - fast_div(kappa, 1 + _q4 * (_bsr_s_ * (sigma_s * _v6)))
    return (; energy = _component_channel(_c.sr, _s) * F_s)
end

_math_shape(::MathGGA{:pbe_erf_gws_x}) = _ChannelSum()
kind(::MathGGA{:pbe_erf_gws_x}) = :exchange
