# Written by gen/convert.jl from math/lda/epc18_1_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:epc18_1_c}) = Val(:epc18_1_c)
_math_external(::Val{:epc18_1_c}) = ()
_math_defaults(::Val{:epc18_1_c}, ::Type{Float64}) = (; a = 1.8, b = 0.1, c = 0.03)
_math_defaults(::Val{:epc18_1_c}, ::Type{Float32}) = (; a = 1.8f0, b = 0.1f0, c = 0.03f0)
_math_defaults(::Val{:epc18_1_c}, ::Type{BigFloat}) = (; a = big"1.8", b = big"0.1", c = big"0.03")
_math_file(::Val{:epc18_2_c}) = Val(:epc18_1_c)
_math_external(::Val{:epc18_2_c}) = ()
_math_defaults(::Val{:epc18_2_c}, ::Type{Float64}) = (; a = 3.9, b = 0.5, c = 0.06)
_math_defaults(::Val{:epc18_2_c}, ::Type{Float32}) = (; a = 3.9f0, b = 0.5f0, c = 0.06f0)
_math_defaults(::Val{:epc18_2_c}, ::Type{BigFloat}) = (; a = big"3.9", b = big"0.5", c = big"0.06")
_math_constants(::Val{:epc18_1_c}, ::Type{Float64}) = (; _rm1_4 = -0.25, _c1 = 4.0, _c2 = 16.0)
_math_constants(::Val{:epc18_1_c}, ::Type{Float32}) = (; _rm1_4 = -0.25f0, _c1 = 4.0f0, _c2 = 16.0f0)
_math_constants(::Val{:epc18_1_c}, ::Type{BigFloat}) = (; _rm1_4 = big"-2.5e-01", _c1 = big"4e+00", _c2 = big"1.6e+01")

@inline function _math_construct(::Val{:epc18_1_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1, _c2) = _math_constants(Val(:epc18_1_c), _R)
    (; b, c) = _q
    _q1 = _c1 * b
    _q2 = _c2 * c
    return MathLDA{:epc18_1_c, _T, _P}((; _q..., _q1, _q2), (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:epc18_1_c}, _p::MathPoint, _a, _b)
    (; a, b, c) = _f.params
    n_a = _p.a.n
    n_b = _p.b.n
    w = fast_cbrt(n_a) + fast_cbrt(n_b)
    _v2 = _math_through(@inline((_u1) -> a - b * _u1^3 + c * _math_ipow(_u1, Val(6))), w)
    return -fast_div(n_a * n_b, _v2)
end

@inline function _math_total(_f::MathLDA{:epc18_1_c}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _rm1_4) = _math_constants(Val(:epc18_1_c), _R)
    (; _q1, _q2, a) = _f.params
    n = _p.n
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _u1^2
                return fast_div(_v2, a - _q1 * _u1 + _q2 * _v2)
            end
        ), n
    )
    return _rm1_4 * _v3
end

_math_shape(::MathLDA{:epc18_1_c}) = _JointTotal()
kind(::MathLDA{:epc18_1_c}) = :correlation
