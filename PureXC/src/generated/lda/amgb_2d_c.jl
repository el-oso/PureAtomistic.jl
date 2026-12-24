# Written by gen/convert.jl from math/lda/amgb_2d_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:amgb_2d_c}) = Val(:amgb_2d_c)
_math_density(::Val{:amgb_2d_c}) = 1.0e-9
_math_external(::Val{:amgb_2d_c}) = ()
_math_defaults(::Val{:amgb_2d_c}, ::Type{Float64}) = (; a0 = -0.1925, a1 = 0.117331, a2 = 0.0234188, b0 = 0.0863136, b1 = -0.03394, b2 = -0.037093, beta = 1.3386, c0 = 0.0572384, c1 = -0.00766765, c2 = 0.0163618, e0 = 1.0022, e1 = 0.4133, e2 = 1.424301, f0 = -0.02069, g0 = 0.33997, g1 = 0.0668467, h0 = 0.01747, h1 = 0.0007799, h2 = 1.163099)
_math_defaults(::Val{:amgb_2d_c}, ::Type{Float32}) = (; a0 = -0.1925f0, a1 = 0.117331f0, a2 = 0.0234188f0, b0 = 0.0863136f0, b1 = -0.03394f0, b2 = -0.037093f0, beta = 1.3386f0, c0 = 0.0572384f0, c1 = -0.00766765f0, c2 = 0.0163618f0, e0 = 1.0022f0, e1 = 0.4133f0, e2 = 1.424301f0, f0 = -0.02069f0, g0 = 0.33997f0, g1 = 0.0668467f0, h0 = 0.01747f0, h1 = 0.0007799f0, h2 = 1.163099f0)
_math_defaults(::Val{:amgb_2d_c}, ::Type{BigFloat}) = (; a0 = big"-0.1925", a1 = big"0.117331", a2 = big"0.0234188", b0 = big"0.0863136", b1 = big"-0.03394", b2 = big"-0.037093", beta = big"1.3386", c0 = big"0.0572384", c1 = big"-0.00766765", c2 = big"0.0163618", e0 = big"1.0022", e1 = big"0.4133", e2 = big"1.424301", f0 = big"-0.02069", g0 = big"0.33997", g1 = big"0.0668467", h0 = big"0.01747", h1 = big"0.0007799", h2 = big"1.163099")
_math_constants(::Val{:amgb_2d_c}, ::Type{Float64}) = (; _c1 = -0.5319230405352435, _c2 = 1.063846081070487, _r3_8 = 0.375, _r3_128 = 0.0234375, _c3 = -1.063846081070487, _c4 = -0.30010543871903533, _c5 = 0.6002108774380707, _c6 = -0.6002108774380707, _c7 = 0.5641895835477563, _c8 = 0.3183098861837907, _c9 = 0.17958712212516656, _c10 = 0.4237772081237576, _c11 = -0.5641895835477563)
_math_constants(::Val{:amgb_2d_c}, ::Type{Float32}) = (; _c1 = -0.53192306f0, _c2 = 1.0638461f0, _r3_8 = 0.375f0, _r3_128 = 0.0234375f0, _c3 = -1.0638461f0, _c4 = -0.30010545f0, _c5 = 0.6002109f0, _c6 = -0.6002109f0, _c7 = 0.5641896f0, _c8 = 0.31830987f0, _c9 = 0.17958713f0, _c10 = 0.42377722f0, _c11 = -0.5641896f0)
_math_constants(::Val{:amgb_2d_c}, ::Type{BigFloat}) = (; _c1 = big"-5.319230405352435705865947465791758246344781748865795435545677728942105678657316e-01", _c2 = big"1.063846081070487141173189493158351649268956349773159087109135545788421135731463e+00", _r3_8 = big"3.75e-01", _r3_128 = big"2.34375e-02", _c3 = big"-1.063846081070487141173189493158351649268956349773159087109135545788421135731463e+00", _c4 = big"-3.001054387190353565183997303355801942215247166517402085238124904104862435730173e-01", _c5 = big"6.002108774380707130367994606711603884430494333034804170476249808209724871460346e-01", _c6 = big"-6.002108774380707130367994606711603884430494333034804170476249808209724871460346e-01", _c7 = big"5.641895835477562869480794515607725858440506293289988568440857217106424684414956e-01", _c8 = big"3.183098861837906715377675267450287240689192914809128974953346881177935952684543e-01", _c9 = big"1.795871221251665616890819836276927552821859434348267246213320371734592255727805e-01", _c10 = big"4.237772081237575967910077420494581028879148682535879477330196219627356223960607e-01", _c11 = big"-5.641895835477562869480794515607725858440506293289988568440857217106424684414956e-01")

@inline function _math_construct(::Val{:amgb_2d_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c10, _c11, _c7, _c8, _c9) = _math_constants(Val(:amgb_2d_c), _R)
    (; a0, a1, a2, b0, b1, b2, beta, c0, c1, c2, e0, e1, e2, f0, g0, g1, h0, h1, h2) = _q
    _q1 = _c7 * b0
    _q2 = _c8 * c0
    _q20 = a0 * h0
    _q3 = _c9 * _q20
    _q4 = _c7 * e0
    _q5 = _c10 * f0
    _q6 = _c8 * g0
    _q7 = _c9 * h0
    _q8 = _c7 * b1
    _q9 = _c8 * c1
    _q21 = a1 * h1
    _q10 = _c9 * _q21
    _q11 = _c7 * e1
    _q12 = _c8 * g1
    _q13 = _c9 * h1
    _q14 = _c7 * b2
    _q15 = _c8 * c2
    _q22 = a2 * h2
    _q16 = _c9 * _q22
    _q17 = _c7 * e2
    _q18 = _c9 * h2
    _q23 = -beta
    _q19 = _c11 * beta
    return MathLDA{:amgb_2d_c, _T, _P}((; _q..., _q1, _q2, _q20, _q3, _q4, _q5, _q6, _q7, _q8, _q9, _q21, _q10, _q11, _q12, _q13, _q14, _q15, _q22, _q16, _q17, _q18, _q23, _q19), (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:amgb_2d_c}, _p::MathPoint, _a, _b)
    _R = _math_type(_p.n)
    (; _c1, _c2, _r3_128, _r3_8) = _math_constants(Val(:amgb_2d_c), _R)
    (; _q1, _q10, _q11, _q12, _q13, _q14, _q15, _q16, _q17, _q18, _q19, _q2, _q3, _q4, _q5, _q6, _q7, _q8, _q9, a0, a1, a2) = _f.params
    _n = _p.n
    _umf = _p.z.umf
    _upf = _p.z.upf
    zeta = _p.z.zeta
    _v8 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _math_rpow(_u1, Val(-1), Val(2))
                local _v3 = fast_inv(_u1)
                local _v4 = _math_rpow(_u1, Val(-3), Val(2))
                local _v5 = (_q1 * _v2 + _q2 * _v3 - _q3 * _v4) * _math_log1p(fast_inv(_q4 * _v2 + _q5 * _math_rpow(_u1, Val(-3), Val(4)) + _q6 * _v3 + _q7 * _v4))
                local _v6 = (_q8 * _v2 + _q9 * _v3 - _q10 * _v4) * fast_log1p(fast_inv(_q11 * _v2 + _q12 * _v3 + _q13 * _v4))
                local _v7 = (_q14 * _v2 + _q15 * _v3 - _q16 * _v4) * fast_log1p(fast_inv(_q17 * _v2 + _q18 * _v4))
                return (_v5, _v6, _v7, _math_expm1(_q19 * _v2), fast_sqrt(_u1))
            end
        ), _n
    )
    _v9 = _v8[1]
    _v10 = _v8[2]
    _v11 = _v8[3]
    _v12 = _v8[4]
    _v13 = _v8[5]
    al0 = a0 + _v9
    al1 = a1 + _v10
    _v14 = zeta^2
    al2 = a2 + _v11
    _v15 = _math_ipow(zeta, Val(4))
    _ex_ = _v13 * (_math_rpow(_upf, Val(3), Val(2)) + _math_rpow(_umf, Val(3), Val(2)))
    ex = _c1 * _ex_
    ex6 = ex + _c2 * (_v13 * (1 + _r3_8 * _v14 + _r3_128 * _v15))
    return _n * (al0 + al1 * _v14 + al2 * _v15 + _v12 * ex6)
end

@inline function _math_total(_f::MathLDA{:amgb_2d_c}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _c2, _c3) = _math_constants(Val(:amgb_2d_c), _R)
    (; _q1, _q19, _q2, _q3, _q4, _q5, _q6, _q7, a0) = _f.params
    _n = _p.n
    _v6 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _math_rpow(_u1, Val(-1), Val(2))
                local _v3 = fast_inv(_u1)
                local _v4 = _math_rpow(_u1, Val(-3), Val(2))
                local _v5 = (_q1 * _v2 + _q2 * _v3 - _q3 * _v4) * _math_log1p(fast_inv(_q4 * _v2 + _q5 * _math_rpow(_u1, Val(-3), Val(4)) + _q6 * _v3 + _q7 * _v4))
                local al0 = a0 + _v5
                local _ex_ = fast_sqrt(_u1)
                local ex = _c3 * _ex_
                local ex6 = ex + _c2 * _ex_
                return _u1 * (al0 + _math_expm1(_q19 * _v2) * ex6)
            end
        ), _n
    )
    return _v6
end

@inline function _math_value(_f::MathLDA{:amgb_2d_c}, rs, _z::MathZeta)
    _R = _math_type(rs)
    (; _c4, _c5, _r3_128, _r3_8) = _math_constants(Val(:amgb_2d_c), _R)
    (; _q20, _q21, _q22, _q23, a0, a1, a2, b0, b1, b2, c0, c1, c2, e0, e1, e2, f0, g0, g1, h0, h1, h2) = _f.params
    _umf = _z.umf
    _upf = _z.upf
    zeta = _z.zeta
    _v7 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _u1^2
                local _v3 = _u1^3
                local _v4 = (b0 * _u1 + c0 * _v2 - _q20 * _v3) * _math_log1p(fast_inv(e0 * _u1 + f0 * _math_rpow(_u1, Val(3), Val(2)) + g0 * _v2 + h0 * _v3))
                local _v5 = (b1 * _u1 + c1 * _v2 - _q21 * _v3) * fast_log1p(fast_inv(e1 * _u1 + g1 * _v2 + h1 * _v3))
                local _v6 = (b2 * _u1 + c2 * _v2 - _q22 * _v3) * fast_log1p(fast_inv(e2 * _u1 + h2 * _v3))
                return (_v4, _v5, _v6, _math_expm1(_q23 * _u1), fast_inv(_u1))
            end
        ), rs
    )
    _v8 = _v7[1]
    _v9 = _v7[2]
    _v10 = _v7[3]
    _v11 = _v7[4]
    _v12 = _v7[5]
    al0 = a0 + _v8
    al1 = a1 + _v9
    _v13 = zeta^2
    al2 = a2 + _v10
    _v14 = _math_ipow(zeta, Val(4))
    _ex_ = _v12 * (_math_rpow(_upf, Val(3), Val(2)) + _math_rpow(_umf, Val(3), Val(2)))
    ex = _c4 * _ex_
    ex6 = ex + _c5 * (_v12 * (1 + _r3_8 * _v13 + _r3_128 * _v14))
    return al0 + al1 * _v13 + al2 * _v14 + _v11 * ex6
end

@inline function _math_value(_f::MathLDA{:amgb_2d_c}, rs, _z::MathUnpolarized)
    _R = _math_type(rs)
    (; _c5, _c6) = _math_constants(Val(:amgb_2d_c), _R)
    (; _q20, _q23, a0, b0, c0, e0, f0, g0, h0) = _f.params
    _v5 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _u1^2
                local _v3 = _u1^3
                local _v4 = (b0 * _u1 + c0 * _v2 - _q20 * _v3) * _math_log1p(fast_inv(e0 * _u1 + f0 * _math_rpow(_u1, Val(3), Val(2)) + g0 * _v2 + h0 * _v3))
                local al0 = a0 + _v4
                local _ex_ = fast_inv(_u1)
                local ex = _c6 * _ex_
                local ex6 = ex + _c5 * _ex_
                return al0 + _math_expm1(_q23 * _u1) * ex6
            end
        ), rs
    )
    return _v5
end

_math_shape(::MathLDA{:amgb_2d_c}) = _JointTotal()
kind(::MathLDA{:amgb_2d_c}) = :correlation
