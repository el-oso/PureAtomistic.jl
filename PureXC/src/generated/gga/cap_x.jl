# Written by gen/convert.jl from math/gga/cap_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:cap_x}) = Val(:cap_x)
_math_external(::Val{:cap_x}) = ()
_math_defaults(::Val{:cap_x}, ::Type{Float64}) = (; c = 0.05240533950570443, mu = 0.2195149727645171)
_math_defaults(::Val{:cap_x}, ::Type{Float32}) = (; c = 0.05240534f0, mu = 0.21951497f0)
_math_defaults(::Val{:cap_x}, ::Type{BigFloat}) = (; c = big"0.05240533950570443", mu = big"0.2195149727645171")
_math_constants(::Val{:cap_x}, ::Type{Float64}) = (; _c1 = 0.1282782438530422, _c2 = -0.9305257363491001)
_math_constants(::Val{:cap_x}, ::Type{Float32}) = (; _c1 = 0.12827824f0, _c2 = -0.9305257f0)
_math_constants(::Val{:cap_x}, ::Type{BigFloat}) = (; _c1 = big"1.282782438530421943003109254455883701295729654143265303235955781047127363146449e-01", _c2 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:cap_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1) = _math_constants(Val(:cap_x), _R)
    (; mu) = _q
    _q1 = _c1 * mu
    return MathGGA{:cap_x, _T, _P}((; _q..., _q1), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:cap_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2) = _math_constants(Val(:cap_x), _R)
    (; _q1, c) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v4 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_sqrt(_u1)
                local _v3 = fast_log1p(_c1 * _v2)
                return fast_div(_v2 * _v3, 1 + c * _v3)
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    return (; energy = _c2 * (_math_rpow(_n_s, Val(4), Val(3)) * (1 + _q1 * _v4)))
end

_math_shape(::MathGGA{:cap_x}) = _ChannelSum()
kind(::MathGGA{:cap_x}) = :exchange
