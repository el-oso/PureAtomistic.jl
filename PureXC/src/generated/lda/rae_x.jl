# Written by gen/convert.jl from math/lda/rae_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:rae_x}) = Val(:rae_x)
_math_external(::Val{:rae_x}) = (:electrons,)
_math_defaults(::Val{:rae_x}, ::Type{Float64}) = (; electrons = 1.0)
_math_defaults(::Val{:rae_x}, ::Type{Float32}) = (; electrons = 1.0f0)
_math_defaults(::Val{:rae_x}, ::Type{BigFloat}) = (; electrons = big"1.0")

@inline function _math_construct(::Val{:rae_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; electrons) = _q
    _f_p = 1 - 8 * (1 / cbrt(4 * electrons)) / 3 + 2 * (1 / cbrt(4 * electrons))^2 - (1 / cbrt(4 * electrons))^4 / 3
    return MathLDA{:rae_x, _T, _P}((; _q..., _f_p), (; slater_x = _math_build(Val(:slater_x), _P, _P)), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathLDA{:rae_x}, _s::MathChannel)
    _c = _f.components
    (; _f_p) = _f.params
    _n_s = _s.n
    _v2 = _math_through(@inline((_u1) -> _u1 * _component_value(_c.slater_x, 2 * _u1)), _n_s)
    return (; energy = _f_p * _v2)
end

_math_shape(::MathLDA{:rae_x}) = _ChannelSum()
kind(::MathLDA{:rae_x}) = :exchange
