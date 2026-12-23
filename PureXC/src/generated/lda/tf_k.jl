# Written by gen/convert.jl from math/lda/tf_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:tf_k}) = Val(:tf_k)
_math_external(::Val{:tf_k}) = ()
_math_defaults(::Val{:tf_k}, ::Type{Float64}) = (;)
_math_defaults(::Val{:tf_k}, ::Type{Float32}) = (;)
_math_defaults(::Val{:tf_k}, ::Type{BigFloat}) = (;)
_math_constants(::Val{:tf_k}, ::Type{Float64}) = (; _c1 = 4.557799872345597)
_math_constants(::Val{:tf_k}, ::Type{Float32}) = (; _c1 = 4.5578f0)
_math_constants(::Val{:tf_k}, ::Type{BigFloat}) = (; _c1 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00")

@inline function _math_construct(::Val{:tf_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathLDA{:tf_k, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathLDA{:tf_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:tf_k), _R)
    n_s = _s.n
    return (; energy = _c1 * _math_rpow(n_s, Val(5), Val(3)))
end

_math_shape(::MathLDA{:tf_k}) = _ChannelSum()
kind(::MathLDA{:tf_k}) = :kinetic
