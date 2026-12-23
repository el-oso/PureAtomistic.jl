# Written by gen/convert.jl from math/lda/sloc_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:sloc_x}) = Val(:sloc_x)
_math_external(::Val{:sloc_x}) = (:a, :b)
_math_defaults(::Val{:sloc_x}, ::Type{Float64}) = (; a = 1.67, b = 0.3)
_math_defaults(::Val{:sloc_x}, ::Type{Float32}) = (; a = 1.67f0, b = 0.3f0)
_math_defaults(::Val{:sloc_x}, ::Type{BigFloat}) = (; a = big"1.67", b = big"0.3")

@inline function _math_construct(::Val{:sloc_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; a, b) = _q
    _q1 = (-a) / (b + 1)
    return MathLDA{:sloc_x, _T, _P}((; _q..., _q1), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathLDA{:sloc_x}, _s::MathChannel)
    (; _q1, b) = _f.params
    _n_s = _s.n
    _v2 = _math_through(@inline((_u1) -> _u1 * _math_pow(2 * _u1, b)), _n_s)
    return (; energy = _q1 * _v2)
end

_math_shape(::MathLDA{:sloc_x}) = _ChannelSum()
kind(::MathLDA{:sloc_x}) = :exchange
