# Written by gen/convert.jl from math/lda/lda_2d_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lda_2d_x}) = Val(:lda_2d_x)
_math_external(::Val{:lda_2d_x}) = ()
_math_defaults(::Val{:lda_2d_x}, ::Type{Float64}) = (;)
_math_defaults(::Val{:lda_2d_x}, ::Type{Float32}) = (;)
_math_defaults(::Val{:lda_2d_x}, ::Type{BigFloat}) = (;)
_math_constants(::Val{:lda_2d_x}, ::Type{Float64}) = (; _c1 = -1.5045055561273502)
_math_constants(::Val{:lda_2d_x}, ::Type{Float32}) = (; _c1 = -1.5045055f0)
_math_constants(::Val{:lda_2d_x}, ::Type{BigFloat}) = (; _c1 = big"-1.504505556127350098528211870828726895584135011543996951584228591228379915843982e+00")

@inline function _math_construct(::Val{:lda_2d_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathLDA{:lda_2d_x, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathLDA{:lda_2d_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:lda_2d_x), _R)
    _n_s = _s.n
    return (; energy = _c1 * _math_rpow(_n_s, Val(3), Val(2)))
end

_math_shape(::MathLDA{:lda_2d_x}) = _ChannelSum()
kind(::MathLDA{:lda_2d_x}) = :exchange
