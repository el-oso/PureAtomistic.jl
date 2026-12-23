# Written by gen/convert.jl from math/lda/prm_2d_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:prm_2d_c}) = Val(:prm_2d_c)
_math_external(::Val{:prm_2d_c}) = (:electrons,)
_math_defaults(::Val{:prm_2d_c}, ::Type{Float64}) = (; electrons = 2.0, q0 = 3.9274)
_math_defaults(::Val{:prm_2d_c}, ::Type{Float32}) = (; electrons = 2.0f0, q0 = 3.9274f0)
_math_defaults(::Val{:prm_2d_c}, ::Type{BigFloat}) = (; electrons = big"2.0", q0 = big"3.9274")
_math_constants(::Val{:prm_2d_c}, ::Type{Float64}) = (; _c1 = 0.886226925452758, _c2 = 3.141592653589793, _c3 = -1.5707963267948966, _c4 = -0.886226925452758, _c5 = 1.772453850905516)
_math_constants(::Val{:prm_2d_c}, ::Type{Float32}) = (; _c1 = 0.88622695f0, _c2 = 3.1415927f0, _c3 = -1.5707964f0, _c4 = -0.88622695f0, _c5 = 1.7724539f0)
_math_constants(::Val{:prm_2d_c}, ::Type{BigFloat}) = (; _c1 = big"8.862269254527580136490837416705725913987747280611935641069038949264556422955125e-01", _c2 = big"3.141592653589793238462643383279502884197169399375105820974944592307816406286198e+00", _c3 = big"-1.570796326794896619231321691639751442098584699687552910487472296153908203143099e+00", _c4 = big"-8.862269254527580136490837416705725913987747280611935641069038949264556422955125e-01", _c5 = big"1.772453850905516027298167483341145182797549456122387128213807789852911284591025e+00")

@inline function _math_construct(::Val{:prm_2d_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2, _c3, _c4, _c5) = _math_constants(Val(:prm_2d_c), _R)
    (; electrons, q0) = _q
    _q6 = _c2 / (2 * q0^2)
    _q1 = _c3 * q0 / (2 * sqrt(2 + _c2 / ((2 * (electrons - 1)) * q0^2)))
    _q2 = _c4 * q0 / (2 + _c2 / ((2 * (electrons - 1)) * q0^2))
    _q3 = _c5 * q0^2 / ((4 * q0) * _math_low_power(2 + _c2 / ((2 * (electrons - 1)) * q0^2), 3, 2))
    _q4 = _c3 * q0 / sqrt(1 + _c2 / ((2 * (electrons - 1)) * q0^2))
    _q5 = q0 / (1 + _c2 / ((2 * (electrons - 1)) * q0^2))
    return MathLDA{:prm_2d_c, _T, _P}((; _q..., _q6, _q1, _q2, _q3, _q4, _q5), (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:prm_2d_c}, _p::MathPoint, _a, _b)
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:prm_2d_c), _R)
    (; _q1, _q2, _q3, _q4, _q5, _q6, q0) = _f.params
    _n = _p.n
    _v4 = _math_through(
        @inline(
            function (_u1)
                local _b_ = fast_sqrt(_u1)
                local b = q0 * _b_
                local _v2 = _c1 + b
                local _d_ = fast_inv(_v2)
                local _v3 = _b_ * _d_
                local _f_ = fast_div(_b_, _v2)
                local g = _q1 * _v3 + _q2 * (_f_ * _d_) + _q3 * (fast_div(_u1, _v2^2) * _math_rpow(_u1, Val(-1), Val(2))) + _q4 * _v3 + _q5 * _f_
                return _u1 * g
            end
        ), _n
    )
    return _q6 * _v4
end

@inline function _math_total(_f::MathLDA{:prm_2d_c}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:prm_2d_c), _R)
    (; _q1, _q2, _q3, _q4, _q5, _q6, q0) = _f.params
    _n = _p.n
    _v4 = _math_through(
        @inline(
            function (_u1)
                local _b_ = fast_sqrt(_u1)
                local b = q0 * _b_
                local _v2 = _c1 + b
                local _d_ = fast_inv(_v2)
                local _v3 = _b_ * _d_
                local _f_ = fast_div(_b_, _v2)
                local g = _q1 * _v3 + _q2 * (_f_ * _d_) + _q3 * (fast_div(_u1, _v2^2) * _math_rpow(_u1, Val(-1), Val(2))) + _q4 * _v3 + _q5 * _f_
                return _u1 * g
            end
        ), _n
    )
    return _q6 * _v4
end

_math_shape(::MathLDA{:prm_2d_c}) = _JointTotal()
kind(::MathLDA{:prm_2d_c}) = :correlation
