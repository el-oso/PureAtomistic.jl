# Written by gen/convert.jl from math/gga/llp_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:llp_k}) = Val(:llp_k)
_math_external(::Val{:llp_k}) = ()
_math_defaults(::Val{:llp_k}, ::Type{Float64}) = (; a1 = 0.0044188, a2 = 0.0253)
_math_defaults(::Val{:llp_k}, ::Type{Float32}) = (; a1 = 0.0044188f0, a2 = 0.0253f0)
_math_defaults(::Val{:llp_k}, ::Type{BigFloat}) = (; a1 = big"0.0044188", a2 = big"0.0253")
_math_constants(::Val{:llp_k}, ::Type{Float64}) = (; _c1 = 4.557799872345597)
_math_constants(::Val{:llp_k}, ::Type{Float32}) = (; _c1 = 4.5578f0)
_math_constants(::Val{:llp_k}, ::Type{BigFloat}) = (; _c1 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00")

@inline function _math_construct(::Val{:llp_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathGGA{:llp_k, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:llp_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:llp_k), _R)
    (; a1, a2) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v2 = _math_through(@inline((_u1) -> fast_div(_u1, 1 + a2 * (_u1 * _b88_h(_u1)))), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3)))
    F = 1 + a1 * _v2
    return (; energy = _c1 * (_math_rpow(_n_s, Val(5), Val(3)) * F))
end

_math_shape(::MathGGA{:llp_k}) = _ChannelSum()
kind(::MathGGA{:llp_k}) = :kinetic
