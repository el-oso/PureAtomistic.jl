# Written by gen/convert.jl from math/lda/ow_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:ow_c}) = Val(:ow_c)
_math_external(::Val{:ow_c}) = ()
_math_defaults(::Val{:ow_c}, ::Type{Float64}) = (; a = 0.0526, d = 0.349)
_math_defaults(::Val{:ow_c}, ::Type{Float32}) = (; a = 0.0526f0, d = 0.349f0)
_math_defaults(::Val{:ow_c}, ::Type{BigFloat}) = (; a = big"0.0526", d = big"0.349")
_math_file(::Val{:ow_lyp_c}) = Val(:ow_c)
_math_external(::Val{:ow_lyp_c}) = ()
_math_defaults(::Val{:ow_lyp_c}, ::Type{Float64}) = (; a = 0.04918, d = 0.349)
_math_defaults(::Val{:ow_lyp_c}, ::Type{Float32}) = (; a = 0.04918f0, d = 0.349f0)
_math_defaults(::Val{:ow_lyp_c}, ::Type{BigFloat}) = (; a = big"0.04918", d = big"0.349")

@inline function _math_construct(::Val{:ow_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; a) = _q
    _q1 = (-4) * a
    _q2 = -a
    return MathLDA{:ow_c, _T, _P}((; _q..., _q1, _q2), (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:ow_c}, _p::MathPoint, _a, _b)
    (; _q1, d) = _f.params
    n = _p.n
    n_a = _p.a.n
    n_b = _p.b.n
    _v2 = _math_through(@inline((_u1) -> _u1 * (1 + d * fast_invcbrt(_u1))), n)
    return _q1 * fast_div(n_a * n_b, _v2)
end

@inline function _math_total(_f::MathLDA{:ow_c}, _p::_MathRestricted, _a, _b)
    (; _q2, d) = _f.params
    n = _p.n
    _v2 = _math_through(@inline((_u1) -> fast_div(_u1^2, _u1 * (1 + d * fast_invcbrt(_u1)))), n)
    return _q2 * _v2
end

_math_shape(::MathLDA{:ow_c}) = _JointTotal()
kind(::MathLDA{:ow_c}) = :correlation
