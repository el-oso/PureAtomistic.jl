# Written by gen/convert.jl from math/lda/lp_a_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lp_a_xc}) = Val(:lp_a_xc)
_math_external(::Val{:lp_a_xc}) = ()
_math_defaults(::Val{:lp_a_xc}, ::Type{Float64}) = (; a = -0.8626, b = 0.0)
_math_defaults(::Val{:lp_a_xc}, ::Type{Float32}) = (; a = -0.8626f0, b = 0.0f0)
_math_defaults(::Val{:lp_a_xc}, ::Type{BigFloat}) = (; a = big"-0.8626", b = big"0.0")
_math_file(::Val{:lp_b_xc}) = Val(:lp_a_xc)
_math_external(::Val{:lp_b_xc}) = ()
_math_defaults(::Val{:lp_b_xc}, ::Type{Float64}) = (; a = -0.906, b = 0.021987)
_math_defaults(::Val{:lp_b_xc}, ::Type{Float32}) = (; a = -0.906f0, b = 0.021987f0)
_math_defaults(::Val{:lp_b_xc}, ::Type{BigFloat}) = (; a = big"-0.906", b = big"2.1987e-2")

@inline function _math_construct(::Val{:lp_a_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathLDA{:lp_a_xc, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:lp_a_xc}, _p::MathPoint, _a, _b)
    (; a, b) = _f.params
    _n = _p.n
    _um = _p.z.um
    _up = _p.z.up
    return a * (_n * fast_div(_up * _um, b + fast_invcbrt(_n)))
end

@inline function _math_total(_f::MathLDA{:lp_a_xc}, _p::_MathRestricted, _a, _b)
    (; a, b) = _f.params
    _n = _p.n
    _v2 = _math_through(@inline((_u1) -> _u1 * fast_inv(b + fast_invcbrt(_u1))), _n)
    return a * _v2
end

_math_shape(::MathLDA{:lp_a_xc}) = _JointTotal()
kind(::MathLDA{:lp_a_xc}) = :exchange_correlation
