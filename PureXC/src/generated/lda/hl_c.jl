# Written by gen/convert.jl from math/lda/hl_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:hl_c}) = Val(:hl_c)
_math_external(::Val{:hl_c}) = ()
_math_defaults(::Val{:hl_c}, ::Type{Float64}) = (; cF = 0.0225, cP = 0.0225, rF = 21.0, rP = 21.0)
_math_defaults(::Val{:hl_c}, ::Type{Float32}) = (; cF = 0.0225f0, cP = 0.0225f0, rF = 21.0f0, rP = 21.0f0)
_math_defaults(::Val{:hl_c}, ::Type{BigFloat}) = (; cF = big"0.0225", cP = big"0.0225", rF = big"21.0", rP = big"21.0")
_math_file(::Val{:gl_c}) = Val(:hl_c)
_math_external(::Val{:gl_c}) = ()
_math_defaults(::Val{:gl_c}, ::Type{Float64}) = (; cF = 0.0203, cP = 0.0333, rF = 15.9, rP = 11.4)
_math_defaults(::Val{:gl_c}, ::Type{Float32}) = (; cF = 0.0203f0, cP = 0.0333f0, rF = 15.9f0, rP = 11.4f0)
_math_defaults(::Val{:gl_c}, ::Type{BigFloat}) = (; cF = big"0.0203", cP = big"0.0333", rF = big"15.9", rP = big"11.4")
_math_file(::Val{:vbh_c}) = Val(:hl_c)
_math_external(::Val{:vbh_c}) = ()
_math_defaults(::Val{:vbh_c}, ::Type{Float64}) = (; cF = 0.0127, cP = 0.0252, rF = 75.0, rP = 30.0)
_math_defaults(::Val{:vbh_c}, ::Type{Float32}) = (; cF = 0.0127f0, cP = 0.0252f0, rF = 75.0f0, rP = 30.0f0)
_math_defaults(::Val{:vbh_c}, ::Type{BigFloat}) = (; cF = big"0.0127", cP = big"0.0252", rF = big"75.0", rP = big"30.0")
_math_constants(::Val{:hl_c}, ::Type{Float64}) = (; _r1_5 = 0.2, _r1_7 = 0.14285714285714285, _r1_9 = 0.1111111111111111, _r1_11 = 0.09090909090909091, _r1_13 = 0.07692307692307693, _r1_15 = 0.06666666666666667, _r1_17 = 0.058823529411764705, _r1_19 = 0.05263157894736842, _r1_21 = 0.047619047619047616, _r1_23 = 0.043478260869565216, _r1_25 = 0.04, _r1_27 = 0.037037037037037035, _r3_2 = 1.5, _r1_4 = 0.25, _r1_12 = 0.08333333333333333, _r1_3 = 0.3333333333333333, _r1_2 = 0.5, _c1 = 1.9236610509315364, _c2 = 0.6203504908994)
_math_constants(::Val{:hl_c}, ::Type{Float32}) = (; _r1_5 = 0.2f0, _r1_7 = 0.14285715f0, _r1_9 = 0.11111111f0, _r1_11 = 0.09090909f0, _r1_13 = 0.07692308f0, _r1_15 = 0.06666667f0, _r1_17 = 0.05882353f0, _r1_19 = 0.05263158f0, _r1_21 = 0.04761905f0, _r1_23 = 0.04347826f0, _r1_25 = 0.04f0, _r1_27 = 0.037037037f0, _r3_2 = 1.5f0, _r1_4 = 0.25f0, _r1_12 = 0.083333336f0, _r1_3 = 0.33333334f0, _r1_2 = 0.5f0, _c1 = 1.923661f0, _c2 = 0.6203505f0)
_math_constants(::Val{:hl_c}, ::Type{BigFloat}) = (; _r1_5 = big"2.000000000000000000000000000000000000000000000000000000000000000000000000000004e-01", _r1_7 = big"1.428571428571428571428571428571428571428571428571428571428571428571428571428568e-01", _r1_9 = big"1.111111111111111111111111111111111111111111111111111111111111111111111111111109e-01", _r1_11 = big"9.090909090909090909090909090909090909090909090909090909090909090909090909090958e-02", _r1_13 = big"7.692307692307692307692307692307692307692307692307692307692307692307692307692324e-02", _r1_15 = big"6.666666666666666666666666666666666666666666666666666666666666666666666666666717e-02", _r1_17 = big"5.88235294117647058823529411764705882352941176470588235294117647058823529411765e-02", _r1_19 = big"5.263157894736842105263157894736842105263157894736842105263157894736842105263132e-02", _r1_21 = big"4.761904761904761904761904761904761904761904761904761904761904761904761904761894e-02", _r1_23 = big"4.34782608695652173913043478260869565217391304347826086956521739130434782608698e-02", _r1_25 = big"3.999999999999999999999999999999999999999999999999999999999999999999999999999998e-02", _r1_27 = big"3.703703703703703703703703703703703703703703703703703703703703703703703703703678e-02", _r3_2 = big"1.5e+00", _r1_4 = big"2.5e-01", _r1_12 = big"8.333333333333333333333333333333333333333333333333333333333333333333333333333369e-02", _r1_3 = big"3.333333333333333333333333333333333333333333333333333333333333333333333333333348e-01", _r1_2 = big"5e-01", _c1 = big"1.92366105093153631975945812327526830548087239630068049494513043699025809106909e+00", _c2 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01")

@inline function _math_construct(::Val{:hl_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2) = _math_constants(Val(:hl_c), _R)
    (; cF, cP, rF, rP) = _q
    _q1 = _c2 / rP
    _q3 = -cP
    _q2 = 2 * _q1
    _q4 = _c2 / rF
    _q6 = -cF
    _q5 = 2 * _q4
    return MathLDA{:hl_c, _T, _P}((; _q..., _q1, _q3, _q2, _q4, _q6, _q5), (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:hl_c}, _p::MathPoint, _a, _b)
    _R = _math_type(_p.n)
    (; _c1, _r1_11, _r1_12, _r1_13, _r1_15, _r1_17, _r1_19, _r1_2, _r1_21, _r1_23, _r1_25, _r1_27, _r1_3, _r1_4, _r1_5, _r1_7, _r1_9, _r3_2) = _math_constants(Val(:hl_c), _R)
    (; _q1, _q2, _q3, _q4, _q5, _q6) = _f.params
    _n = _p.n
    _z = _p.z
    _v12 = _math_through(
        @inline(
            function (_u1)
                local _xP_ = fast_invcbrt(_u1)
                local xP = _q1 * _xP_
                local _v2 = 1 + _q2 * _xP_
                local vP = fast_inv(_v2)
                local _v3 = _math_rpow(_v2, Val(-2), Val(1))
                local BP = _v3 * _math_poly(_v3, (_r1_5, _r1_7, _r1_9, _r1_11, _r1_13, _r1_15, _r1_17, _r1_19, _r1_21, _r1_23, _r1_25, _r1_27))
                local _v4 = vP * (_r3_2 + _r1_4 * vP - _r1_12 * _v3 + 2 * (_v3 * (_r1_3 + BP))) + _r1_4 * ((1 - vP)^3 * BP)
                local _v5 = _math_min(xP, 3)
                local _v6 = (1 + _v5^3) * fast_log1p(fast_inv(_v5)) + _r1_2 * _v5 - _v5^2
                local eP = _math_select(_math_lt(3, xP), _q3 * _v4, _q3 * (-_r1_3 + _v6))
                local xF = _q4 * _xP_
                local _v7 = 1 + _q5 * _xP_
                local vF = fast_inv(_v7)
                local _v8 = _math_rpow(_v7, Val(-2), Val(1))
                local BF = _v8 * _math_poly(_v8, (_r1_5, _r1_7, _r1_9, _r1_11, _r1_13, _r1_15, _r1_17, _r1_19, _r1_21, _r1_23, _r1_25, _r1_27))
                local _v9 = vF * (_r3_2 + _r1_4 * vF - _r1_12 * _v8 + 2 * (_v8 * (_r1_3 + BF))) + _r1_4 * ((1 - vF)^3 * BF)
                local _v10 = _math_min(xF, 3)
                local _v11 = (1 + _v10^3) * fast_log1p(fast_inv(_v10)) + _r1_2 * _v10 - _v10^2
                local eF = _math_select(_math_lt(3, xF), _q6 * _v9, _q6 * (-_r1_3 + _v11))
                return (eP, eF - eP)
            end
        ), _n
    )
    eP = _v12[1]
    _v13 = _v12[2]
    _v15 = _math_through(
        @inline(
            function (_u14)
                local _u14_upf = _u14.upf
                local _u14_umf = _u14.umf
                return _math_rpow(_u14_upf, Val(4), Val(3)) + _math_rpow(_u14_umf, Val(4), Val(3))
            end
        ), _z
    )
    _f_ = -2 + _v15
    return _n * (eP + _c1 * (_v13 * _f_))
end

@inline function _math_total(_f::MathLDA{:hl_c}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _r1_11, _r1_12, _r1_13, _r1_15, _r1_17, _r1_19, _r1_2, _r1_21, _r1_23, _r1_25, _r1_27, _r1_3, _r1_4, _r1_5, _r1_7, _r1_9, _r3_2) = _math_constants(Val(:hl_c), _R)
    (; _q1, _q2, _q3) = _f.params
    _n = _p.n
    _v7 = _math_through(
        @inline(
            function (_u1)
                local _xP_ = fast_invcbrt(_u1)
                local xP = _q1 * _xP_
                local _v2 = 1 + _q2 * _xP_
                local vP = fast_inv(_v2)
                local _v3 = _math_rpow(_v2, Val(-2), Val(1))
                local BP = _v3 * _math_poly(_v3, (_r1_5, _r1_7, _r1_9, _r1_11, _r1_13, _r1_15, _r1_17, _r1_19, _r1_21, _r1_23, _r1_25, _r1_27))
                local _v4 = vP * (_r3_2 + _r1_4 * vP - _r1_12 * _v3 + 2 * (_v3 * (_r1_3 + BP))) + _r1_4 * ((1 - vP)^3 * BP)
                local _v5 = _math_min(xP, 3)
                local _v6 = (1 + _v5^3) * fast_log1p(fast_inv(_v5)) + _r1_2 * _v5 - _v5^2
                local eP = _math_select(_math_lt(3, xP), _q3 * _v4, _q3 * (-_r1_3 + _v6))
                return _u1 * eP
            end
        ), _n
    )
    return _v7
end

_math_shape(::MathLDA{:hl_c}) = _JointTotal()
kind(::MathLDA{:hl_c}) = :correlation
