# Written by gen/convert.jl from math/mgga/b94_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:b94_c}) = Val(:b94_c)
_math_density(::Val{:b94_c}) = 1.0e-14
_math_external(::Val{:b94_c}) = ()
_math_defaults(::Val{:b94_c}, ::Type{Float64}) = (; c_os = 0.63, c_ss = 0.88)
_math_defaults(::Val{:b94_c}, ::Type{Float32}) = (; c_os = 0.63f0, c_ss = 0.88f0)
_math_defaults(::Val{:b94_c}, ::Type{BigFloat}) = (; c_os = big"0.63", c_ss = big"0.88")
_math_constants(::Val{:b94_c}, ::Type{Float64}) = (; _rm1_2 = -0.5, _r1_3 = 0.3333333333333333, _r1_5 = 0.2, _r1_7 = 0.14285714285714285, _r1_9 = 0.1111111111111111, _r1_11 = 0.09090909090909091, _r1_13 = 0.07692307692307693, _r1_15 = 0.06666666666666667, _r1_17 = 0.058823529411764705, _r1_19 = 0.05263157894736842, _r1_21 = 0.047619047619047616, _r1_23 = 0.043478260869565216, _r1_2 = 0.5, _r1_8 = 0.125, _r1_4 = 0.25)
_math_constants(::Val{:b94_c}, ::Type{Float32}) = (; _rm1_2 = -0.5f0, _r1_3 = 0.33333334f0, _r1_5 = 0.2f0, _r1_7 = 0.14285715f0, _r1_9 = 0.11111111f0, _r1_11 = 0.09090909f0, _r1_13 = 0.07692308f0, _r1_15 = 0.06666667f0, _r1_17 = 0.05882353f0, _r1_19 = 0.05263158f0, _r1_21 = 0.04761905f0, _r1_23 = 0.04347826f0, _r1_2 = 0.5f0, _r1_8 = 0.125f0, _r1_4 = 0.25f0)
_math_constants(::Val{:b94_c}, ::Type{BigFloat}) = (; _rm1_2 = big"-5e-01", _r1_3 = big"3.333333333333333333333333333333333333333333333333333333333333333333333333333348e-01", _r1_5 = big"2.000000000000000000000000000000000000000000000000000000000000000000000000000004e-01", _r1_7 = big"1.428571428571428571428571428571428571428571428571428571428571428571428571428568e-01", _r1_9 = big"1.111111111111111111111111111111111111111111111111111111111111111111111111111109e-01", _r1_11 = big"9.090909090909090909090909090909090909090909090909090909090909090909090909090958e-02", _r1_13 = big"7.692307692307692307692307692307692307692307692307692307692307692307692307692324e-02", _r1_15 = big"6.666666666666666666666666666666666666666666666666666666666666666666666666666717e-02", _r1_17 = big"5.88235294117647058823529411764705882352941176470588235294117647058823529411765e-02", _r1_19 = big"5.263157894736842105263157894736842105263157894736842105263157894736842105263132e-02", _r1_21 = big"4.761904761904761904761904761904761904761904761904761904761904761904761904761894e-02", _r1_23 = big"4.34782608695652173913043478260869565217391304347826086956521739130434782608698e-02", _r1_2 = big"5e-01", _r1_8 = big"1.25e-01", _r1_4 = big"2.5e-01")

@inline function _math_construct(::Val{:b94_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; c_os, c_ss) = _q
    _q5 = c_os^2
    _q4 = 2 * _q5
    _q6 = (-4) * c_os / 5
    _q1 = -c_ss
    _q2 = _q1^2
    _q3 = (-_q1^4) / 50
    _q7 = (-c_os) / 5
    return MathLaplacian{:b94_c, _T, _P}((; _q..., _q5, _q4, _q6, _q1, _q2, _q3, _q7), (; br89_1_x = _math_build(Val(:br89_1_x), _P, _P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathLaplacian{:b94_c}, _s::MathChannel)
    _c = _f.components
    _R = _math_type(_s.n)
    (; _r1_11, _r1_13, _r1_15, _r1_17, _r1_19, _r1_2, _r1_21, _r1_23, _r1_3, _r1_5, _r1_7, _r1_8, _r1_9, _rm1_2) = _math_constants(Val(:b94_c), _R)
    (; _q1, _q2, _q3, c_ss) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    tau_s = _s.tau
    _R_s_ = _component_over_channel(n_s, _c.br89_1_x, _s)
    R_s = _rm1_2 * _R_s_
    _v4 = _math_through(
        @inline(
            function (_u1)
                local zp_s = _q1 * _u1
                local _vp_s_ = fast_div(_u1, 4 + zp_s)
                local _v2 = _vp_s_ * (1 + c_ss * ((_vp_s_ * (1 + c_ss * _vp_s_)) * _math_poly(_q2 * _vp_s_^2, (_r1_3, _r1_5, _r1_7, _r1_9, _r1_11, _r1_13, _r1_15, _r1_17, _r1_19, _r1_21, _r1_23))))
                local _v3 = _math_max(zp_s, _r1_2)
                local lp_s = _math_select(_math_lt(zp_s, _r1_2), _q1 * _v2, 1 - 2 * fast_div(fast_log1p(_r1_2 * _v3), _v3))
                return (_math_ipow(_u1, Val(4)), lp_s)
            end
        ), _R_s_
    )
    _v5 = _v4[1]
    lp_s = _v4[2]
    _epar_s_ = ((n_s * (tau_s - _r1_8 * fast_div(sigma_s, n_s))) * _v5) * lp_s
    epar_s = _q3 * _epar_s_
    return (; energy = nothing, R = R_s, epar = epar_s)
end

@inline function _math_total(_f::MathLaplacian{:b94_c}, _p::MathPoint, _a, _b)
    _R = _math_type(_p.n)
    (; _r1_11, _r1_13, _r1_15, _r1_17, _r1_19, _r1_21, _r1_23, _r1_3, _r1_4, _r1_5, _r1_7, _r1_9) = _math_constants(Val(:b94_c), _R)
    (; _q4, _q5, _q6, c_os) = _f.params
    R_a = _a.R
    R_b = _b.R
    epar_a = _a.epar
    epar_b = _b.epar
    n_a = _p.a.n
    n_b = _p.b.n
    _zo_ = R_a + R_b
    lo = _math_through(
        @inline(
            function (_u1)
                local zo = c_os * _u1
                local _vo_ = fast_div(_u1, 2 + zo)
                local _v2 = _vo_^2
                local _v3 = _q4 * (_v2 * (fast_inv(1 - c_os * _vo_) - c_os * (_vo_ * _math_poly(_q5 * _v2, (_r1_3, _r1_5, _r1_7, _r1_9, _r1_11, _r1_13, _r1_15, _r1_17, _r1_19, _r1_21, _r1_23)))))
                local _v4 = _math_max(zo, _r1_4)
                local lo = _math_select(_math_lt(zo, _r1_4), _v3, _v4 - fast_log1p(_v4))
                return lo
            end
        ), _zo_
    )
    _eopp_ = ((n_a * n_b) * _zo_) * lo
    eopp = _q6 * _eopp_
    return eopp + epar_a + epar_b
end

@inline function _math_total(_f::MathLaplacian{:b94_c}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _r1_11, _r1_13, _r1_15, _r1_17, _r1_19, _r1_21, _r1_23, _r1_3, _r1_4, _r1_5, _r1_7, _r1_9) = _math_constants(Val(:b94_c), _R)
    (; _q4, _q5, _q7, c_os) = _f.params
    R_a = _a.R
    epar_a = _a.epar
    n = _p.n
    _v5 = _math_through(
        @inline(
            function (_u1)
                local _zo_ = _u1 + _u1
                local zo = c_os * _zo_
                local _vo_ = fast_div(_zo_, 2 + zo)
                local _v2 = _vo_^2
                local _v3 = _q4 * (_v2 * (fast_inv(1 - c_os * _vo_) - c_os * (_vo_ * _math_poly(_q5 * _v2, (_r1_3, _r1_5, _r1_7, _r1_9, _r1_11, _r1_13, _r1_15, _r1_17, _r1_19, _r1_21, _r1_23)))))
                local _v4 = _math_max(zo, _r1_4)
                local lo = _math_select(_math_lt(zo, _r1_4), _v3, _v4 - fast_log1p(_v4))
                return (_zo_, lo)
            end
        ), R_a
    )
    _zo_ = _v5[1]
    lo = _v5[2]
    _eopp_ = (n^2 * _zo_) * lo
    eopp = _q7 * _eopp_
    return eopp + epar_a + epar_a
end

_math_shape(::MathLaplacian{:b94_c}) = _ChannelsAndTotal()
kind(::MathLaplacian{:b94_c}) = :correlation

_math_uses_tau(::MathLaplacian{:b94_c}) = Val(true)
