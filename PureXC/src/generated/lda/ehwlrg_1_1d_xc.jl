# Written by gen/convert.jl from math/lda/ehwlrg_1_1d_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:ehwlrg_1_1d_xc}) = Val(:ehwlrg_1_1d_xc)
_math_external(::Val{:ehwlrg_1_1d_xc}) = ()
_math_defaults(::Val{:ehwlrg_1_1d_xc}, ::Type{Float64}) = (; a1 = -0.803, a2 = 0.82, a3 = -0.47, p = 0.638)
_math_defaults(::Val{:ehwlrg_1_1d_xc}, ::Type{Float32}) = (; a1 = -0.803f0, a2 = 0.82f0, a3 = -0.47f0, p = 0.638f0)
_math_defaults(::Val{:ehwlrg_1_1d_xc}, ::Type{BigFloat}) = (; a1 = big"-0.803", a2 = big"0.82", a3 = big"-0.47", p = big"0.638")
_math_file(::Val{:ehwlrg_2_1d_xc}) = Val(:ehwlrg_1_1d_xc)
_math_external(::Val{:ehwlrg_2_1d_xc}) = ()
_math_defaults(::Val{:ehwlrg_2_1d_xc}, ::Type{Float64}) = (; a1 = -0.74, a2 = 0.68, a3 = -0.38, p = 0.604)
_math_defaults(::Val{:ehwlrg_2_1d_xc}, ::Type{Float32}) = (; a1 = -0.74f0, a2 = 0.68f0, a3 = -0.38f0, p = 0.604f0)
_math_defaults(::Val{:ehwlrg_2_1d_xc}, ::Type{BigFloat}) = (; a1 = big"-0.74", a2 = big"0.68", a3 = big"-0.38", p = big"0.604")
_math_file(::Val{:ehwlrg_3_1d_xc}) = Val(:ehwlrg_1_1d_xc)
_math_external(::Val{:ehwlrg_3_1d_xc}) = ()
_math_defaults(::Val{:ehwlrg_3_1d_xc}, ::Type{Float64}) = (; a1 = -0.77, a2 = 0.79, a3 = -0.48, p = 0.61)
_math_defaults(::Val{:ehwlrg_3_1d_xc}, ::Type{Float32}) = (; a1 = -0.77f0, a2 = 0.79f0, a3 = -0.48f0, p = 0.61f0)
_math_defaults(::Val{:ehwlrg_3_1d_xc}, ::Type{BigFloat}) = (; a1 = big"-0.77", a2 = big"0.79", a3 = big"-0.48", p = big"0.61")

@inline function _math_construct(::Val{:ehwlrg_1_1d_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathLDA{:ehwlrg_1_1d_xc, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:ehwlrg_1_1d_xc}, _p::MathPoint, _a, _b)
    (; a1, a2, a3, p) = _f.params
    n = _p.n
    _v2 = _math_through(@inline((_u1) -> _u1 * (_math_pow(_u1, p) * (a1 + a2 * _u1 + a3 * _u1^2))), n)
    return _v2
end

@inline function _math_total(_f::MathLDA{:ehwlrg_1_1d_xc}, _p::_MathRestricted, _a, _b)
    (; a1, a2, a3, p) = _f.params
    n = _p.n
    _v2 = _math_through(@inline((_u1) -> _u1 * (_math_pow(_u1, p) * (a1 + a2 * _u1 + a3 * _u1^2))), n)
    return _v2
end

_math_shape(::MathLDA{:ehwlrg_1_1d_xc}) = _DensityTotal()
kind(::MathLDA{:ehwlrg_1_1d_xc}) = :exchange_correlation
