# Written by gen/convert.jl from math/gga/sfat_pbe_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:sfat_pbe_x}) = Val(:sfat_pbe_x)
_math_external(::Val{:sfat_pbe_x}) = (:omega,)
_math_defaults(::Val{:sfat_pbe_x}, ::Type{Float64}) = (; omega = 0.44)
_math_defaults(::Val{:sfat_pbe_x}, ::Type{Float32}) = (; omega = 0.44f0)
_math_defaults(::Val{:sfat_pbe_x}, ::Type{BigFloat}) = (; omega = big"0.44")
_math_constants(::Val{:sfat_pbe_x}, ::Type{Float64}) = (; _c1 = 0.016455307846020558, _c2 = -0.9305257363491001, _c3 = 7.795554179441508)
_math_constants(::Val{:sfat_pbe_x}, ::Type{Float32}) = (; _c1 = 0.016455308f0, _c2 = -0.9305257f0, _c3 = 7.795554f0)
_math_constants(::Val{:sfat_pbe_x}, ::Type{BigFloat}) = (; _c1 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c2 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c3 = big"7.795554179441507917926941835599713488031224591678111889624624951577321034719946e+00")

@inline function _math_construct(::Val{:sfat_pbe_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c3) = _math_constants(Val(:sfat_pbe_x), _R)
    (; omega) = _q
    _q1 = omega / _c3
    return MathGGA{:sfat_pbe_x, _T, _P}((; _q..., _q1), (; pbe_x = _math_build(Val(:pbe_x), _P, _P)), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:sfat_pbe_x}, _s::MathChannel)
    _c = _f.components
    _R = _math_type(_s.n)
    (; _c1, _c2) = _math_constants(Val(:sfat_pbe_x), _R)
    (; _q1) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    _v2 = _math_through(
        @inline(
            function (_u1)
                local F_s = _component_value(_c.pbe_x, _c1 * _u1)
                return (fast_sqrt(fast_inv(F_s)), F_s)
            end
        ), sigma_s * _math_rpow(n_s, Val(-8), Val(3))
    )
    _v3 = _v2[1]
    F_s = _v2[2]
    _k_s_ = _v3 * fast_cbrt(n_s)
    att_s = _math_through(
        @inline(
            function (_u4)
                local _a_s_ = fast_inv(_u4)
                local a_s = _q1 * _a_s_
                local att_s = attenuation_yukawa(a_s)
                return att_s
            end
        ), _k_s_
    )
    return (; energy = _c2 * (_math_rpow(n_s, Val(4), Val(3)) * (att_s * F_s)))
end

_math_shape(::MathGGA{:sfat_pbe_x}) = _ChannelSum()
kind(::MathGGA{:sfat_pbe_x}) = :exchange
