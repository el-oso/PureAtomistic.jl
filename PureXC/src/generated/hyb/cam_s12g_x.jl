# Written by gen/convert.jl from math/hyb/cam_s12g_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:cam_s12g_x}) = Val(:cam_s12g_x)
_math_external(::Val{:cam_s12g_x}) = ()
_math_defaults(::Val{:cam_s12g_x}, ::Type{Float64}) = (; A = 1.03323556, C = 0.00417251, D = 0.00115216, E = 0.00706184, Fmax = 1.757, a0 = 0.0, aw = 0.34485046, omega = 1.52420731)
_math_defaults(::Val{:cam_s12g_x}, ::Type{Float32}) = (; A = 1.0332355f0, C = 0.00417251f0, D = 0.00115216f0, E = 0.00706184f0, Fmax = 1.757f0, a0 = 0.0f0, aw = 0.34485045f0, omega = 1.5242074f0)
_math_defaults(::Val{:cam_s12g_x}, ::Type{BigFloat}) = (; A = big"1.03323556", C = big"0.00417251", D = big"0.00115216", E = big"0.00706184", Fmax = big"1.757", a0 = big"0.0", aw = big"0.34485046", omega = big"1.52420731")
_math_file(::Val{:cam_s12h_x}) = Val(:cam_s12g_x)
_math_external(::Val{:cam_s12h_x}) = ()
_math_defaults(::Val{:cam_s12h_x}, ::Type{Float64}) = (; A = 1.02149642, C = 0.00825905, D = 0.00235804, E = 0.00654977, Fmax = 1.757, a0 = 0.25, aw = 0.10897845, omega = 0.48516891)
_math_defaults(::Val{:cam_s12h_x}, ::Type{Float32}) = (; A = 1.0214964f0, C = 0.00825905f0, D = 0.00235804f0, E = 0.00654977f0, Fmax = 1.757f0, a0 = 0.25f0, aw = 0.10897845f0, omega = 0.4851689f0)
_math_defaults(::Val{:cam_s12h_x}, ::Type{BigFloat}) = (; A = big"1.02149642", C = big"0.00825905", D = big"0.00235804", E = big"0.00654977", Fmax = big"1.757", a0 = big"0.25", aw = big"0.10897845", omega = big"0.48516891")
_math_constants(::Val{:cam_s12g_x}, ::Type{Float64}) = (; _c1 = -0.9305257363491001, _c2 = 7.795554179441508)
_math_constants(::Val{:cam_s12g_x}, ::Type{Float32}) = (; _c1 = -0.9305257f0, _c2 = 7.795554f0)
_math_constants(::Val{:cam_s12g_x}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c2 = big"7.795554179441507917926941835599713488031224591678111889624624951577321034719946e+00")

@inline function _math_construct(::Val{:cam_s12g_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2) = _math_constants(Val(:cam_s12g_x), _R)
    (; A, E, Fmax, a0, aw, omega) = _q
    _q1 = (Fmax - A) * E
    _q5 = -aw
    _q3 = 1 - a0 + _q5
    _q2 = omega / _c2
    _q4 = a0 + aw
    return MathGGA{:cam_s12g_x, _T, _P}((; _q..., _q1, _q5, _q3, _q2, _q4), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:cam_s12g_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:cam_s12g_x), _R)
    (; A, C, D, E, _q1, _q2, _q3, aw) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    _v3 = _math_through(
        @inline(
            function (_u1)
                local P_s = C * _u1 + D * _u1^2
                local _v2 = fast_div(P_s, 1 + P_s) * fast_div(_u1, 1 + E * _u1)
                local F_s = A + _q1 * _v2
                return (_v2, fast_sqrt(fast_inv(F_s)))
            end
        ), sigma_s * _math_rpow(n_s, Val(-8), Val(3))
    )
    _v4 = _v3[1]
    _v5 = _v3[2]
    F_s = A + _q1 * _v4
    _k_s_ = _v5 * fast_cbrt(n_s)
    att_s = _math_through(
        @inline(
            function (_u6)
                local _r_s_ = fast_inv(_u6)
                local r_s = _q2 * _r_s_
                local att_s = attenuation_erf(r_s)
                return att_s
            end
        ), _k_s_
    )
    return (; energy = _c1 * (_math_rpow(n_s, Val(4), Val(3)) * (F_s * (_q3 + aw * att_s))))
end

_math_shape(::MathGGA{:cam_s12g_x}) = _ChannelSum()
kind(::MathGGA{:cam_s12g_x}) = :exchange

@inline function _math_exchange_terms(_f::MathGGA{:cam_s12g_x, _T, _P}) where {_T, _P}
    (; _q4, _q5, omega) = _f.params
    return (AttenuatedExchange{:erf, _T}(_q4, _q5, omega),)
end
