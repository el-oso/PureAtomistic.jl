# Written by gen/convert.jl from math/gga/gapc_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:gapc_c}) = Val(:gapc_c)
_math_density(::Val{:gapc_c}) = 1.0e-10
_math_external(::Val{:gapc_c}) = ()
_math_defaults(::Val{:gapc_c}, ::Type{Float64}) = (; beta0 = 0.06672455060314922, beta1 = 0.1, beta2 = 0.1778, h0 = 30.0, p1 = 0.0471985, p2 = 1.49676, p3 = 0.00179054, pgap = 0.064535, plog = 0.015545, u1 = 0.04953, u2 = 1.07924, u3 = 0.07928, ugap = 0.23878, ulog = 0.031091, pseries = (-0.0324091, 0.00999978, -0.00193483, 0.000179118, -6.15798e-6), useries = (-0.02504, 0.007026, -0.001268, 0.0001136, -3.841e-6))
_math_defaults(::Val{:gapc_c}, ::Type{Float32}) = (; beta0 = 0.06672455f0, beta1 = 0.1f0, beta2 = 0.1778f0, h0 = 30.0f0, p1 = 0.0471985f0, p2 = 1.49676f0, p3 = 0.00179054f0, pgap = 0.064535f0, plog = 0.015545f0, u1 = 0.04953f0, u2 = 1.07924f0, u3 = 0.07928f0, ugap = 0.23878f0, ulog = 0.031091f0, pseries = (-0.0324091f0, 0.00999978f0, -0.00193483f0, 0.000179118f0, -6.15798f-6), useries = (-0.02504f0, 0.007026f0, -0.001268f0, 0.0001136f0, -3.841f-6))
_math_defaults(::Val{:gapc_c}, ::Type{BigFloat}) = (; beta0 = big"0.066724550603149220", beta1 = big"0.1", beta2 = big"0.1778", h0 = big"30.0", p1 = big"0.0471985", p2 = big"1.49676", p3 = big"0.00179054", pgap = big"0.064535", plog = big"0.015545", u1 = big"0.04953", u2 = big"1.07924", u3 = big"0.07928", ugap = big"0.23878", ulog = big"0.031091", pseries = (big"-0.0324091", big"0.00999978", big"-0.00193483", big"0.000179118", big"-0.00000615798"), useries = (big"-0.02504", big"0.007026", big"-0.001268", big"0.0001136", big"-0.000003841"))
_math_constants(::Val{:gapc_c}, ::Type{Float64}) = (; _c1 = 0.6203504908994, _c2 = 0.7876233178997433, _c3 = 0.238732414637843, _c4 = 0.0634682060977037, _c5 = 0.10074949712602935, _c6 = 1.9236610509315364, _c7 = 0.38483473155912656, _c8 = 0.4886025119029199, _c9 = 0.03937253280921479, _c10 = 0.9772050238058398, _c11 = 0.0625)
_math_constants(::Val{:gapc_c}, ::Type{Float32}) = (; _c1 = 0.6203505f0, _c2 = 0.78762335f0, _c3 = 0.23873241f0, _c4 = 0.0634682f0, _c5 = 0.1007495f0, _c6 = 1.923661f0, _c7 = 0.38483474f0, _c8 = 0.48860252f0, _c9 = 0.039372534f0, _c10 = 0.97720504f0, _c11 = 0.0625f0)
_math_constants(::Val{:gapc_c}, ::Type{BigFloat}) = (; _c1 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01", _c2 = big"7.876233178997432505280115362411661790364128683798459141582596470206836937300677e-01", _c3 = big"2.387324146378430036533256450587715430516894686106846731215010160883451964513407e-01", _c4 = big"6.346820609770370420246162509321621809282043244840840805430262659272008406501258e-02", _c5 = big"1.007494971260293525448104279149553086840383795202413472307682547111844353160712e-01", _c6 = big"1.92366105093153631975945812327526830548087239630068049494513043699025809106909e+00", _c7 = big"3.848347315591265829009327763367651103887188962429795909707867343141382089439326e-01", _c8 = big"4.886025119029199215863846228383470045758856081942277021382431574458410003616367e-01", _c9 = big"3.937253280921478639897533147744463595532035827192212437756172225485311489106113e-02", _c10 = big"9.772050238058398431727692456766940091517712163884554042764863148916820007232733e-01", _c11 = big"6.25e-02")

@inline function _math_construct(::Val{:gapc_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1, _c10, _c11, _c2, _c3, _c4, _c5, _c7, _c8, _c9) = _math_constants(Val(:gapc_c), _R)
    (; beta0, beta1, beta2, p1, p3, pgap, plog, u1, u3, ugap, ulog) = _q
    _q1 = _c2 * u3
    _q2 = _c1 * u1
    _q3 = (ugap / _c7) * (_c8 * u1)
    _q4 = 2 * (_c8 * u1)^2
    _q5 = _c1 * beta1
    _q6 = _c1 * beta2
    _q15 = _c9 * ulog / beta0
    _q17 = _c4 * beta0 / (_c8 * u1)
    _q16 = (ugap / _c7) * _q17
    _q7 = _c10 * u1
    _q8 = _c3 * (ugap / _c7)
    _q18 = _q17^2
    _q9 = _c2 * p3
    _q10 = _c1 * p1
    _q11 = (pgap / _c7) * (_c8 * p1)
    _q12 = 2 * (_c8 * p1)^2
    _q19 = _c11 * plog / beta0
    _q13 = _c10 * p1
    _q21 = _c5 * beta0 / _q13
    _q20 = (pgap / _c7) * _q21
    _q14 = _c3 * (pgap / _c7)
    _q22 = _q21^2
    return MathGGA{:gapc_c, _T, _P}((; _q..., _q1, _q2, _q3, _q4, _q5, _q6, _q15, _q17, _q16, _q7, _q8, _q18, _q9, _q10, _q11, _q12, _q19, _q13, _q21, _q20, _q14, _q22), (; lda_c_pw = lda_c_pw(_P)), _math_thresholds(_T, _d))
end

@inline function _gapc_c_polarized_part1(n, _c1, _c, _eps, _c2, u2, _q1, _q2, _q3, useries, _c3, _q4, _q5, _q6, _q7, _q8, p2, _q9, _q10, _q11, pseries, _q12, _q13, _q14, sigma, h0, _q15, _c4)
    _v13 = _math_through(
        @inline(
            function (_u1)
                local _R = _math_type(_u1)
                local _v2 = fast_invcbrt(_u1)
                local _v3 = _c1 * _v2
                local eu = _component_value(_c.lda_c_pw, _v3, _math_zeta(convert(_R, 0), _eps))
                local _gu_ = _math_rpow(_u1, Val(2), Val(3))
                local _v4 = _math_rpow(_u1, Val(-1), Val(2))
                local _v5 = _math_rpow(_u1, Val(-1), Val(6))
                local _v6 = 1 + _c2 * (_v5 * (u2 + _q1 * _v5 + _q2 * _v2))
                local _du_ = fast_div(_v4, _v6)
                local _Du_ = _q3 * (_gu_ * _du_) - eu^2
                local _v7 = fast_inv(_u1)
                local _v8 = _math_poly(_v3, useries)
                local _ddu_ = _v7 * _v8
                local _v9 = fast_div(_v7, _v6^2)
                local b3u = _c3 * (eu * _ddu_) - _q4 * _v9
                local _beta_ = fast_div(1 + _q5 * _v2, 1 + _q6 * _v2)
                local b2u = _q7 * (eu * _du_) - _q8 * (_v2 * _v8)
                local ep = _component_value(_c.lda_c_pw, _v3, _math_zeta(convert(_R, 1), _eps))
                local _v10 = 1 + _c2 * (_v5 * (p2 + _q9 * _v5 + _q10 * _v2))
                local _dp_ = fast_div(_v4, _v10)
                local _Dp_ = _q11 * (_gu_ * _dp_) - ep^2
                local _v11 = _math_poly(_v3, pseries)
                local _ddp_ = _v7 * _v11
                local _v12 = fast_div(_v7, _v10^2)
                local b3p = _c3 * (ep * _ddp_) - _q12 * _v12
                local b2p = _q13 * (ep * _dp_) - _q14 * (_v2 * _v11)
                return (eu * _Du_, _gu_ * b3u, _beta_, _math_rpow(_u1, Val(-8), Val(3)), fast_cbrt(_u1), _v2 * fast_log(_v3), _du_, _Du_, b2u, b3u, _v9, ep * _Dp_, _gu_ * b3p, _dp_, _Dp_, b2p, b3p, _v12)
            end
        ), n
    )
    _v14 = _v13[1]
    _v15 = _v13[2]
    _beta_ = _v13[3]
    _v16 = _v13[4]
    _v17 = _v13[5]
    _v18 = _v13[6]
    _du_ = _v13[7]
    _Du_ = _v13[8]
    b2u = _v13[9]
    b3u = _v13[10]
    _v19 = _v13[11]
    _v20 = _v13[12]
    _v21 = _v13[13]
    _dp_ = _v13[14]
    _Dp_ = _v13[15]
    b2p = _v13[16]
    b3p = _v13[17]
    _v22 = _v13[18]
    _v23 = (sigma * _v16) * _v17
    _v24 = _beta_ * _v23
    _v25 = fast_div(_v18 * _v23, _beta_)
    Hu = fast_div(h0 + _q15 * _v25, h0 + _c4 * _v23)
    _v26 = _v24 * Hu
    return (_v14, _v15, _du_, _Du_, b2u, b3u, _v19, _v20, _v21, _dp_, _Dp_, b2p, b3p, _v22, _v23, _v24, _v25, _v26)
end
@inline function _gapc_c_polarized_part2(_v26, _du_, _Du_, _v14, _q16, _v15, _q17, b2u, _q18, b3u, _v19, _z, h0, _q19, _v25, _c5, _v23, _v24, _dp_, _Dp_, _v20, _q20, _v21, _q21, b2p, _q22, b3p, _v22)
    _Gu_ = fast_div(_v26, _du_)
    Du = 2 * _Du_
    epsu = fast_div(2 * _v14 - _q16 * (_v15 * _Gu_), Du + _q17 * (b2u * _Gu_) + _q18 * (b3u * fast_div(_v26^2, _v19)))
    _v28 = _math_through(
        @inline(
            function (_u27)
                local _u27_upf = _u27.upf
                local _u27_umf = _u27.umf
                return _math_rpow(_u27_upf, Val(4), Val(3)) + _math_rpow(_u27_umf, Val(4), Val(3))
            end
        ), _z
    )
    _fz_ = -2 + _v28
    Hp = fast_div(h0 + _q19 * _v25, h0 + _c5 * _v23)
    _v29 = _v24 * Hp
    _Gp_ = fast_div(_v29, _dp_)
    Dp = 2 * _Dp_
    epsp = fast_div(2 * _v20 - _q20 * (_v21 * _Gp_), Dp + _q21 * (b2p * _Gp_) + _q22 * (b3p * fast_div(_v29^2, _v22)))
    return (epsu, _fz_, epsp)
end
@inline function _math_total(_f::MathGGA{:gapc_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1, _c2, _c3, _c4, _c5, _c6) = _math_constants(Val(:gapc_c), _R)
    (; _q1, _q10, _q11, _q12, _q13, _q14, _q15, _q16, _q17, _q18, _q19, _q2, _q20, _q21, _q22, _q3, _q4, _q5, _q6, _q7, _q8, _q9, h0, p2, pseries, u2, useries) = _f.params
    _eps = _p.z.threshold
    _z = _p.z
    n = _p.n
    sigma = _p.sigma
    (_v14, _v15, _du_, _Du_, b2u, b3u, _v19, _v20, _v21, _dp_, _Dp_, b2p, b3p, _v22, _v23, _v24, _v25, _v26) = _gapc_c_polarized_part1(n, _c1, _c, _eps, _c2, u2, _q1, _q2, _q3, useries, _c3, _q4, _q5, _q6, _q7, _q8, p2, _q9, _q10, _q11, pseries, _q12, _q13, _q14, sigma, h0, _q15, _c4)
    (epsu, _fz_, epsp) = _gapc_c_polarized_part2(_v26, _du_, _Du_, _v14, _q16, _v15, _q17, b2u, _q18, b3u, _v19, _z, h0, _q19, _v25, _c5, _v23, _v24, _dp_, _Dp_, _v20, _q20, _v21, _q21, b2p, _q22, b3p, _v22)
    return n * (epsu + _c6 * (_fz_ * (epsp - epsu)))
end

@inline function _math_total(_f::MathGGA{:gapc_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1, _c2, _c3, _c4) = _math_constants(Val(:gapc_c), _R)
    (; _q1, _q15, _q16, _q17, _q18, _q2, _q3, _q4, _q5, _q6, _q7, _q8, h0, u2, useries) = _f.params
    _z = _p.z
    n = _p.n
    sigma = _p.sigma
    _v9 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_invcbrt(_u1)
                local _v3 = _c1 * _v2
                local eu = _component_value(_c.lda_c_pw, _v3, _z)
                local _gu_ = _math_rpow(_u1, Val(2), Val(3))
                local _v4 = _math_rpow(_u1, Val(-1), Val(6))
                local _v5 = 1 + _c2 * (_v4 * (u2 + _q1 * _v4 + _q2 * _v2))
                local _du_ = fast_div(_math_rpow(_u1, Val(-1), Val(2)), _v5)
                local _Du_ = _q3 * (_gu_ * _du_) - eu^2
                local _v6 = fast_inv(_u1)
                local _v7 = _math_poly(_v3, useries)
                local _ddu_ = _v6 * _v7
                local _v8 = fast_div(_v6, _v5^2)
                local b3u = _c3 * (eu * _ddu_) - _q4 * _v8
                local _beta_ = fast_div(1 + _q5 * _v2, 1 + _q6 * _v2)
                local b2u = _q7 * (eu * _du_) - _q8 * (_v2 * _v7)
                return (eu * _Du_, _gu_ * b3u, _beta_, _math_rpow(_u1, Val(-8), Val(3)), fast_cbrt(_u1), _v2 * fast_log(_v3), _du_, _Du_, b2u, b3u, _v8)
            end
        ), n
    )
    _v10 = _v9[1]
    _v11 = _v9[2]
    _beta_ = _v9[3]
    _v12 = _v9[4]
    _v13 = _v9[5]
    _v14 = _v9[6]
    _du_ = _v9[7]
    _Du_ = _v9[8]
    b2u = _v9[9]
    b3u = _v9[10]
    _v15 = _v9[11]
    _v16 = (sigma * _v12) * _v13
    Hu = fast_div(h0 + _q15 * fast_div(_v14 * _v16, _beta_), h0 + _c4 * _v16)
    _v17 = (_beta_ * _v16) * Hu
    _Gu_ = fast_div(_v17, _du_)
    Du = 2 * _Du_
    epsu = fast_div(2 * _v10 - _q16 * (_v11 * _Gu_), Du + _q17 * (b2u * _Gu_) + _q18 * (b3u * fast_div(_v17^2, _v15)))
    return n * epsu
end

_math_shape(::MathGGA{:gapc_c}) = _ReducedTotal()
kind(::MathGGA{:gapc_c}) = :correlation
