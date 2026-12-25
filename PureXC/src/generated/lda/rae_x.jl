# Written by gen/convert.jl from math/lda/rae_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:rae_x}) = Val(:rae_x)
_math_external(::Val{:rae_x}) = (:electrons,)
_math_defaults(::Val{:rae_x}, ::Type{Float64}) = (; electrons = 1.0)
_math_defaults(::Val{:rae_x}, ::Type{Float32}) = (; electrons = 1.0f0)
_math_defaults(::Val{:rae_x}, ::Type{BigFloat}) = (; electrons = big"1.0")
_math_constants(::Val{:rae_x}, ::Type{Float64}) = (; _c1 = -0.9305257363491001)
_math_constants(::Val{:rae_x}, ::Type{Float32}) = (; _c1 = -0.9305257f0)
_math_constants(::Val{:rae_x}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:rae_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1) = _math_constants(Val(:rae_x), _R)
    (; electrons) = _q
    _q1 = _c1 * (1 - 8 * (1 / cbrt(4 * electrons)) / 3 + 2 * (1 / cbrt(4 * electrons))^2 - (1 / cbrt(4 * electrons))^4 / 3)
    return MathLDA{:rae_x, _T, _P}((; _q..., _q1), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathLDA{:rae_x}, _s::MathChannel)
    (; _q1) = _f.params
    _n_s = _s.n
    return (; energy = _q1 * _math_rpow(_n_s, Val(4), Val(3)))
end

_math_shape(::MathLDA{:rae_x}) = _ChannelSum()
kind(::MathLDA{:rae_x}) = :exchange
