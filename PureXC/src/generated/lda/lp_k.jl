# Written by gen/convert.jl from math/lda/lp_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lp_k}) = Val(:lp_k)
_math_external(::Val{:lp_k}) = ()
_math_defaults(::Val{:lp_k}, ::Type{Float64}) = (;)
_math_defaults(::Val{:lp_k}, ::Type{Float32}) = (;)
_math_defaults(::Val{:lp_k}, ::Type{BigFloat}) = (;)
_math_constants(::Val{:lp_k}, ::Type{Float64}) = (; _c1 = 4.71238898038469)
_math_constants(::Val{:lp_k}, ::Type{Float32}) = (; _c1 = 4.712389f0)
_math_constants(::Val{:lp_k}, ::Type{BigFloat}) = (; _c1 = big"4.712388980384689857693965074919254326295754099062658731462416888461724609429332e+00")

@inline function _math_construct(::Val{:lp_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathLDA{:lp_k, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathLDA{:lp_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:lp_k), _R)
    n_s = _s.n
    return (; energy = _c1 * _math_rpow(n_s, Val(5), Val(3)))
end

_math_shape(::MathLDA{:lp_k}) = _ChannelSum()
kind(::MathLDA{:lp_k}) = :kinetic
