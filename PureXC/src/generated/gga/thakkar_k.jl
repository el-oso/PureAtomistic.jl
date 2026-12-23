# Written by gen/convert.jl from math/gga/thakkar_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:thakkar_k}) = Val(:thakkar_k)
_math_external(::Val{:thakkar_k}) = ()
_math_defaults(::Val{:thakkar_k}, ::Type{Float64}) = (; a = 0.0055, b = 0.0253, c = 0.072)
_math_defaults(::Val{:thakkar_k}, ::Type{Float32}) = (; a = 0.0055f0, b = 0.0253f0, c = 0.072f0)
_math_defaults(::Val{:thakkar_k}, ::Type{BigFloat}) = (; a = big"0.0055", b = big"0.0253", c = big"0.072")
_math_constants(::Val{:thakkar_k}, ::Type{Float64}) = (; _c1 = 3.174802103936399, _c2 = 4.557799872345597)
_math_constants(::Val{:thakkar_k}, ::Type{Float32}) = (; _c1 = 3.174802f0, _c2 = 4.5578f0)
_math_constants(::Val{:thakkar_k}, ::Type{BigFloat}) = (; _c1 = big"3.174802103936398949503411278544616520782986655799706019616571523650433011248446e+00", _c2 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00")

@inline function _math_construct(::Val{:thakkar_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathGGA{:thakkar_k, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:thakkar_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2) = _math_constants(Val(:thakkar_k), _R)
    (; a, b, c) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v4 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_sqrt(_u1)
                local _v3 = 1 + a * fast_div(_u1, 1 + b * (_u1 * _b88_h(_u1))) - c * fast_div(_v2, 1 + _c1 * _v2)
                return _v3
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    return (; energy = _c2 * (_math_rpow(_n_s, Val(5), Val(3)) * _v4))
end

_math_shape(::MathGGA{:thakkar_k}) = _ChannelSum()
kind(::MathGGA{:thakkar_k}) = :kinetic
