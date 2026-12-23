# Written by gen/convert.jl from math/lda/epc17_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:epc17_c}) = Val(:epc17_c)
_math_external(::Val{:epc17_c}) = ()
_math_defaults(::Val{:epc17_c}, ::Type{Float64}) = (; a = 2.35, b = 2.4, c = 3.2)
_math_defaults(::Val{:epc17_c}, ::Type{Float32}) = (; a = 2.35f0, b = 2.4f0, c = 3.2f0)
_math_defaults(::Val{:epc17_c}, ::Type{BigFloat}) = (; a = big"2.35", b = big"2.4", c = big"3.2")
_math_file(::Val{:epc17_2_c}) = Val(:epc17_c)
_math_external(::Val{:epc17_2_c}) = ()
_math_defaults(::Val{:epc17_2_c}, ::Type{Float64}) = (; a = 2.35, b = 2.4, c = 6.6)
_math_defaults(::Val{:epc17_2_c}, ::Type{Float32}) = (; a = 2.35f0, b = 2.4f0, c = 6.6f0)
_math_defaults(::Val{:epc17_2_c}, ::Type{BigFloat}) = (; a = big"2.35", b = big"2.4", c = big"6.6")
_math_constants(::Val{:epc17_c}, ::Type{Float64}) = (; _rm1_4 = -0.25, _c1 = 0.5, _r1_4 = 0.25)
_math_constants(::Val{:epc17_c}, ::Type{Float32}) = (; _rm1_4 = -0.25f0, _c1 = 0.5f0, _r1_4 = 0.25f0)
_math_constants(::Val{:epc17_c}, ::Type{BigFloat}) = (; _rm1_4 = big"-2.5e-01", _c1 = big"5e-01", _r1_4 = big"2.5e-01")

@inline function _math_construct(::Val{:epc17_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1, _r1_4) = _math_constants(Val(:epc17_c), _R)
    (; b, c) = _q
    _q1 = _c1 * b
    _q2 = _r1_4 * c
    return MathLDA{:epc17_c, _T, _P}((; _q..., _q1, _q2), (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:epc17_c}, _p::MathPoint, _a, _b)
    (; a, b, c) = _f.params
    n_a = _p.a.n
    n_b = _p.b.n
    product = n_a * n_b
    _v2 = _math_through(@inline((_u1) -> fast_div(_u1, a - b * fast_sqrt(_u1) + c * _u1)), product)
    return -_v2
end

@inline function _math_total(_f::MathLDA{:epc17_c}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _rm1_4) = _math_constants(Val(:epc17_c), _R)
    (; _q1, _q2, a) = _f.params
    n = _p.n
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _product_ = _u1^2
                return fast_div(_product_, a - _q1 * _u1 + _q2 * _product_)
            end
        ), n
    )
    return _rm1_4 * _v2
end

_math_shape(::MathLDA{:epc17_c}) = _JointTotal()
kind(::MathLDA{:epc17_c}) = :correlation
