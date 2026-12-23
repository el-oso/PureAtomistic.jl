# Written by gen/convert.jl from math/gga/airy_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:airy_x}) = Val(:airy_x)
_math_external(::Val{:airy_x}) = ()
_math_defaults(::Val{:airy_x}, ::Type{Float64}) = (; a1 = 0.041106, a10 = 3.473804, a2 = 2.626712, a3 = 0.09207, a4 = 0.657946, a5 = 133.983631, a6 = 3.217063, a7 = 136.707378, a8 = 3.223476, a9 = 2.675484)
_math_defaults(::Val{:airy_x}, ::Type{Float32}) = (; a1 = 0.041106f0, a10 = 3.473804f0, a2 = 2.626712f0, a3 = 0.09207f0, a4 = 0.657946f0, a5 = 133.98363f0, a6 = 3.217063f0, a7 = 136.70738f0, a8 = 3.223476f0, a9 = 2.675484f0)
_math_defaults(::Val{:airy_x}, ::Type{BigFloat}) = (; a1 = big"0.041106", a10 = big"3.473804", a2 = big"2.626712", a3 = big"0.092070", a4 = big"0.657946", a5 = big"133.983631", a6 = big"3.217063", a7 = big"136.707378", a8 = big"3.223476", a9 = big"2.675484")
_math_constants(::Val{:airy_x}, ::Type{Float64}) = (; _c1 = 0.1282782438530422, _c2 = -0.9305257363491001)
_math_constants(::Val{:airy_x}, ::Type{Float32}) = (; _c1 = 0.12827824f0, _c2 = -0.9305257f0)
_math_constants(::Val{:airy_x}, ::Type{BigFloat}) = (; _c1 = big"1.282782438530421943003109254455883701295729654143265303235955781047127363146449e-01", _c2 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:airy_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathGGA{:airy_x, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:airy_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2) = _math_constants(Val(:airy_x), _R)
    (; a1, a10, a2, a3, a4, a5, a6, a7, a8, a9) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v4 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _c1 * fast_sqrt(_u1)
                local _v3 = _math_pow(_v2, a2)
                local _Fgrad_ = fast_div(_v3, _math_pow(1 + a3 * _v3, a4))
                local Fgrad = a1 * _Fgrad_
                local Fslow = fast_div(1 - a5 * _math_pow(_v2, a6) + a7 * _math_pow(_v2, a8), 1 + a9 * _math_pow(_v2, a10))
                return Fgrad + Fslow
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    return (; energy = _c2 * (_math_rpow(_n_s, Val(4), Val(3)) * _v4))
end

_math_shape(::MathGGA{:airy_x}) = _ChannelSum()
kind(::MathGGA{:airy_x}) = :exchange
