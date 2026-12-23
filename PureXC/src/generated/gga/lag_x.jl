# Written by gen/convert.jl from math/gga/lag_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lag_x}) = Val(:lag_x)
_math_external(::Val{:lag_x}) = ()
_math_defaults(::Val{:lag_x}, ::Type{Float64}) = (; a1 = 0.041106, a2 = 2.626712, a3 = 0.09207, a4 = 0.657946)
_math_defaults(::Val{:lag_x}, ::Type{Float32}) = (; a1 = 0.041106f0, a2 = 2.626712f0, a3 = 0.09207f0, a4 = 0.657946f0)
_math_defaults(::Val{:lag_x}, ::Type{BigFloat}) = (; a1 = big"0.041106", a2 = big"2.626712", a3 = big"0.092070", a4 = big"0.657946")
_math_constants(::Val{:lag_x}, ::Type{Float64}) = (; _c1 = 0.1282782438530422, _c2 = -0.9305257363491001)
_math_constants(::Val{:lag_x}, ::Type{Float32}) = (; _c1 = 0.12827824f0, _c2 = -0.9305257f0)
_math_constants(::Val{:lag_x}, ::Type{BigFloat}) = (; _c1 = big"1.282782438530421943003109254455883701295729654143265303235955781047127363146449e-01", _c2 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:lag_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathGGA{:lag_x, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:lag_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2) = _math_constants(Val(:lag_x), _R)
    (; a1, a2, a3, a4) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _math_pow(_c1 * fast_sqrt(_u1), a2)
                return fast_div(_v2, _math_pow(1 + a3 * _v2, a4))
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    F = 1 + a1 * _v3
    return (; energy = _c2 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathGGA{:lag_x}) = _ChannelSum()
kind(::MathGGA{:lag_x}) = :exchange
