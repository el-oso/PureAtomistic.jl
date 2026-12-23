# Written by gen/convert.jl from math/gga/fr_b88_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:fr_b88_k}) = Val(:fr_b88_k)
_math_external(::Val{:fr_b88_k}) = ()
_math_defaults(::Val{:fr_b88_k}, ::Type{Float64}) = (; b = 0.004596, c = 0.02774)
_math_defaults(::Val{:fr_b88_k}, ::Type{Float32}) = (; b = 0.004596f0, c = 0.02774f0)
_math_defaults(::Val{:fr_b88_k}, ::Type{BigFloat}) = (; b = big"0.004596", c = big"0.02774")
_math_constants(::Val{:fr_b88_k}, ::Type{Float64}) = (; _c1 = 4.557799872345597)
_math_constants(::Val{:fr_b88_k}, ::Type{Float32}) = (; _c1 = 4.5578f0)
_math_constants(::Val{:fr_b88_k}, ::Type{BigFloat}) = (; _c1 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00")

@inline function _math_construct(::Val{:fr_b88_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathGGA{:fr_b88_k, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:fr_b88_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:fr_b88_k), _R)
    (; b, c) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v2 = _math_through(@inline((_u1) -> fast_div(_u1, 1 + c * (_u1 * _b88_h(_u1)))), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3)))
    return (; energy = _c1 * (_math_rpow(_n_s, Val(5), Val(3)) * (1 + b * _v2)))
end

_math_shape(::MathGGA{:fr_b88_k}) = _ChannelSum()
kind(::MathGGA{:fr_b88_k}) = :kinetic
