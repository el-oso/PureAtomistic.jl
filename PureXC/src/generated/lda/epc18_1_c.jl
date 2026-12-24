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
_math_constants(::Val{:epc18_1_c}, ::Type{Float64}) = (; _c1 = 0.7937005259840998, _rm1_4 = -0.25)
_math_constants(::Val{:epc18_1_c}, ::Type{Float32}) = (; _c1 = 0.7937005f0, _rm1_4 = -0.25f0)
_math_constants(::Val{:epc18_1_c}, ::Type{BigFloat}) = (; _c1 = big"7.937005259840997373758528196361541301957466639499265049041428809126082528121116e-01", _rm1_4 = big"-2.5e-01")

@inline function _math_construct(::Val{:epc18_1_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathLDA{:epc18_1_c, _T, _P}(_q, (;), _math_thresholds(_T, _d))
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
    (; _c1, _rm1_4) = _math_constants(Val(:epc18_1_c), _R)
    (; a, b, c) = _f.params
    n = _p.n
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _c1 * fast_cbrt(_u1)
                local w = _v2 + _v2
                return fast_div(_u1^2, a - b * w^3 + c * _math_ipow(w, Val(6)))
            end
        ), n
    )
    return _rm1_4 * _v3
end

_math_shape(::MathLDA{:epc18_1_c}) = _JointTotal()
kind(::MathLDA{:epc18_1_c}) = :correlation
