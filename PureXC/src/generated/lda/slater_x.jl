# Written by gen/convert.jl from math/lda/slater_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:slater_x}) = Val(:slater_x)
_math_external(::Val{:slater_x}) = ()
_math_defaults(::Val{:slater_x}, ::Type{Float64}) = (;)
_math_defaults(::Val{:slater_x}, ::Type{Float32}) = (;)
_math_defaults(::Val{:slater_x}, ::Type{BigFloat}) = (;)
_math_constants(::Val{:slater_x}, ::Type{Float64}) = (; _c1 = -0.9305257363491001, ax = -0.7385587663820224)
_math_constants(::Val{:slater_x}, ::Type{Float32}) = (; _c1 = -0.9305257f0, ax = -0.73855877f0)
_math_constants(::Val{:slater_x}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", ax = big"-7.385587663820224058842300326808362677823201206890110370619757606833499566113948e-01")

@inline function _math_construct(::Val{:slater_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathLDA{:slater_x, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathLDA{:slater_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:slater_x), _R)
    _n_s = _s.n
    return (; energy = _c1 * _math_rpow(_n_s, Val(4), Val(3)))
end

@inline function _math_value(_f::MathLDA{:slater_x}, n)
    _R = _math_type(n)
    (; ax) = _math_constants(Val(:slater_x), _R)
    _eps_ = fast_cbrt(n)
    eps = ax * _eps_
    return eps
end

_math_shape(::MathLDA{:slater_x}) = _ChannelSum()
kind(::MathLDA{:slater_x}) = :exchange
