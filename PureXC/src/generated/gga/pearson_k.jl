# Written by gen/convert.jl from math/gga/pearson_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pearson_k}) = Val(:pearson_k)
_math_density(::Val{:pearson_k}) = 1.0e-14
_math_external(::Val{:pearson_k}) = ()
_math_defaults(::Val{:pearson_k}, ::Type{Float64}) = (;)
_math_defaults(::Val{:pearson_k}, ::Type{Float32}) = (;)
_math_defaults(::Val{:pearson_k}, ::Type{BigFloat}) = (;)
_math_constants(::Val{:pearson_k}, ::Type{Float64}) = (; _c1 = 4.455721464706743e-6, _c2 = 0.0030472792307445476, _c3 = 4.557799872345597)
_math_constants(::Val{:pearson_k}, ::Type{Float32}) = (; _c1 = 4.4557214f-6, _c2 = 0.0030472793f0, _c3 = 4.5578f0)
_math_constants(::Val{:pearson_k}, ::Type{BigFloat}) = (; _c1 = big"4.455721464706742703625339959686933221279427887863829304760432062488568869597198e-06", _c2 = big"3.047279230744547686499626851188435922527318218836084903870077613860513624539875e-03", _c3 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00")

@inline function _math_construct(::Val{:pearson_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathGGA{:pearson_k, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:pearson_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3) = _math_constants(Val(:pearson_k), _R)
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v2 = _math_through(@inline((_u1) -> fast_div(_u1, 1 + _c1 * _u1^3)), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3)))
    F = 1 + _c2 * _v2
    return (; energy = _c3 * (_math_rpow(_n_s, Val(5), Val(3)) * F))
end

_math_shape(::MathGGA{:pearson_k}) = _ChannelSum()
kind(::MathGGA{:pearson_k}) = :kinetic
