# Written by gen/convert.jl from math/lda/xalpha_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:xalpha_c}) = Val(:xalpha_c)
_math_external(::Val{:xalpha_c}) = (:alpha,)
_math_defaults(::Val{:xalpha_c}, ::Type{Float64}) = (; alpha = 1.0)
_math_defaults(::Val{:xalpha_c}, ::Type{Float32}) = (; alpha = 1.0f0)
_math_defaults(::Val{:xalpha_c}, ::Type{BigFloat}) = (; alpha = big"1.0")
_math_constants(::Val{:xalpha_c}, ::Type{Float64}) = (; _r3_2 = 1.5)
_math_constants(::Val{:xalpha_c}, ::Type{Float32}) = (; _r3_2 = 1.5f0)
_math_constants(::Val{:xalpha_c}, ::Type{BigFloat}) = (; _r3_2 = big"1.5e+00")

@inline function _math_construct(::Val{:xalpha_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _r3_2) = _math_constants(Val(:xalpha_c), _R)
    (; alpha) = _q
    return MathMix(XC(((_r3_2 * alpha - 1, _math_semilocal(lda_x(_T))),)), (), nothing)
end
