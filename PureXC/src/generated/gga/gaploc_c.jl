# Written by gen/convert.jl from math/gga/gaploc_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:gaploc_c}) = Val(:gaploc_c)
_math_external(::Val{:gaploc_c}) = ()
_math_defaults(::Val{:gaploc_c}, ::Type{Float64}) = (; g0 = 14.709046, nu0 = 8.54613, nu1 = 3.0, p1 = 0.0471985, p2 = 1.49676, p3 = 0.00179054, pgap = 0.064535, u1 = 0.04953, u2 = 1.07924, u3 = 0.07928, ugap = 0.23878, pseries = (-0.0324091, 0.00999978, -0.00193483, 0.000179118, -6.15798e-6), useries = (-0.02504, 0.007026, -0.001268, 0.0001136, -3.841e-6))
_math_defaults(::Val{:gaploc_c}, ::Type{Float32}) = (; g0 = 14.709046f0, nu0 = 8.54613f0, nu1 = 3.0f0, p1 = 0.0471985f0, p2 = 1.49676f0, p3 = 0.00179054f0, pgap = 0.064535f0, u1 = 0.04953f0, u2 = 1.07924f0, u3 = 0.07928f0, ugap = 0.23878f0, pseries = (-0.0324091f0, 0.00999978f0, -0.00193483f0, 0.000179118f0, -6.15798f-6), useries = (-0.02504f0, 0.007026f0, -0.001268f0, 0.0001136f0, -3.841f-6))
_math_defaults(::Val{:gaploc_c}, ::Type{BigFloat}) = (; g0 = big"14.709046", nu0 = big"8.54613", nu1 = big"3.0", p1 = big"0.0471985", p2 = big"1.49676", p3 = big"0.00179054", pgap = big"0.064535", u1 = big"0.04953", u2 = big"1.07924", u3 = big"0.07928", ugap = big"0.23878", pseries = (big"-0.0324091", big"0.00999978", big"-0.00193483", big"0.000179118", big"-0.00000615798"), useries = (big"-0.02504", big"0.007026", big"-0.001268", big"0.0001136", big"-0.000003841"))
_math_constants(::Val{:gaploc_c}, ::Type{Float64}) = (; _c1 = 0.6203504908994, _c2 = 0.7876233178997433, _c3 = 0.238732414637843, _c4 = 0.0261211729852336, _c5 = 0.1616204596739955, _c6 = 0.015989479811663883, _c7 = 4.785390000313653, _c8 = 22.899957455101905, _c9 = 0.031978959623327766, _c10 = 1.9236610509315364, _c11 = 0.38483473155912656, _c12 = 0.4886025119029199, _c13 = 0.9772050238058398)
_math_constants(::Val{:gaploc_c}, ::Type{Float32}) = (; _c1 = 0.6203505f0, _c2 = 0.78762335f0, _c3 = 0.23873241f0, _c4 = 0.026121173f0, _c5 = 0.16162045f0, _c6 = 0.01598948f0, _c7 = 4.78539f0, _c8 = 22.899958f0, _c9 = 0.03197896f0, _c10 = 1.923661f0, _c11 = 0.38483474f0, _c12 = 0.48860252f0, _c13 = 0.97720504f0)
_math_constants(::Val{:gaploc_c}, ::Type{BigFloat}) = (; _c1 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01", _c2 = big"7.876233178997432505280115362411661790364128683798459141582596470206836937300677e-01", _c3 = big"2.387324146378430036533256450587715430516894686106846731215010160883451964513407e-01", _c4 = big"2.612117298523359956776800581866998980707356005666112861736009821067870851369059e-02", _c5 = big"1.61620459673995481331661411019665660640147525173244087323300644679783123895464e-01", _c6 = big"1.598947981166388263249299413889476344855275683985897632088129095517858198796334e-02", _c7 = big"4.785390000313653026570827765756199453719370641676526179680762552501535388673882e+00", _c8 = big"2.289995745510190411374192518502115899610262476194033285681339309607595580959124e+01", _c9 = big"3.197895962332776526498598827778952689710551367971795264176258191035716397592668e-02", _c10 = big"1.92366105093153631975945812327526830548087239630068049494513043699025809106909e+00", _c11 = big"3.848347315591265829009327763367651103887188962429795909707867343141382089439326e-01", _c12 = big"4.886025119029199215863846228383470045758856081942277021382431574458410003616367e-01", _c13 = big"9.772050238058398431727692456766940091517712163884554042764863148916820007232733e-01")

@inline function _math_construct(::Val{:gaploc_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1, _c11, _c12, _c13, _c2, _c3, _c7) = _math_constants(Val(:gaploc_c), _R)
    (; nu0, nu1, p1, p3, pgap, u1, u3, ugap) = _q
    _q1 = _c2 * u3
    _q2 = _c1 * u1
    _q3 = (ugap / _c11) * (_c12 * u1)
    _q4 = 2 * (_c12 * u1)^2
    _q13 = nu0 - nu1
    _q14 = _c7 * (ugap / _c11)
    _q5 = _c13 * u1
    _q6 = _c3 * (ugap / _c11)
    _q7 = _c2 * p3
    _q8 = _c1 * p1
    _q9 = (pgap / _c11) * (_c12 * p1)
    _q10 = 2 * (_c12 * p1)^2
    _q15 = _c7 * (pgap / _c11)
    _q11 = _c13 * p1
    _q12 = _c3 * (pgap / _c11)
    return MathGGA{:gaploc_c, _T, _P}((; _q..., _q1, _q2, _q3, _q4, _q13, _q14, _q5, _q6, _q7, _q8, _q9, _q10, _q15, _q11, _q12), (; lda_c_pw = lda_c_pw(_P)), _math_thresholds(_T, _d))
end

@inline function _gaploc_c_polarized_part1(n, _c1, _c, _eps, _c2, u2, _q1, _q2, _q3, useries, _c3, _q4, _q5, _q6, p2, _q7, _q8, _q9, pseries, _q10, _q11, _q12, sigma, g0, _c4, _c5, nu1, _q13, _c6)
    _v11 = _math_through(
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
                local b3u = _c3 * (eu * _ddu_) - _q4 * fast_div(_v7, _v6^2)
                local b2u = _q5 * (eu * _du_) - _q6 * (_v2 * _v8)
                local ep = _component_value(_c.lda_c_pw, _v3, _math_zeta(convert(_R, 1), _eps))
                local _v9 = 1 + _c2 * (_v5 * (p2 + _q7 * _v5 + _q8 * _v2))
                local _dp_ = fast_div(_v4, _v9)
                local _Dp_ = _q9 * (_gu_ * _dp_) - ep^2
                local _v10 = _math_poly(_v3, pseries)
                local _ddp_ = _v7 * _v10
                local b3p = _c3 * (ep * _ddp_) - _q10 * fast_div(_v7, _v9^2)
                local b2p = _q11 * (ep * _dp_) - _q12 * (_v2 * _v10)
                return (eu * _Du_, _gu_ * b3u, _math_rpow(_u1, Val(-8), Val(3)), _gu_, fast_cbrt(_u1), _math_rpow(_u1, Val(1), Val(6)), _Du_, b2u, b3u, ep * _Dp_, _gu_ * b3p, _Dp_, b2p, b3p)
            end
        ), n
    )
    _v12 = _v11[1]
    _v13 = _v11[2]
    _v14 = _v11[3]
    _gu_ = _v11[4]
    _v15 = _v11[5]
    _v16 = _v11[6]
    _Du_ = _v11[7]
    b2u = _v11[8]
    b3u = _v11[9]
    _v17 = _v11[10]
    _v18 = _v11[11]
    _Dp_ = _v11[12]
    b2p = _v11[13]
    b3p = _v11[14]
    _v19 = sigma * _v14
    _pref_ = (g0 + _c4 * _v19) * _gu_
    _v20 = fast_sqrt(_v19)
    _v21 = _c5 * _v20
    _tu_ = _v20 * _v16
    _v22 = (_v19 * _v15) * _tu_
    powu = _math_pow(_v21, nu1 + fast_div(_q13, 1 + _c6 * _v22))
    _Gu_ = fast_div(_pref_ * powu, 1 + powu)
    Du = 2 * _Du_
    return (_v12, _v13, b2u, b3u, _v17, _v18, _Dp_, b2p, b3p, _pref_, _v21, _v22, _Gu_, Du)
end
@inline function _gaploc_c_polarized_part2(_v12, _q14, _v13, _Gu_, Du, _c7, b2u, _c8, b3u, _z, _v21, nu1, _q13, _c9, _v22, _pref_, _Dp_, _v17, _q15, _v18, b2p, b3p)
    epsu = fast_div(2 * _v12 - _q14 * (_v13 * _Gu_), Du + _c7 * (b2u * _Gu_) + _c8 * (b3u * _Gu_^2))
    _v24 = _math_through(
        @inline(
            function (_u23)
                local _u23_upf = _u23.upf
                local _u23_umf = _u23.umf
                return _math_rpow(_u23_upf, Val(4), Val(3)) + _math_rpow(_u23_umf, Val(4), Val(3))
            end
        ), _z
    )
    _fz_ = -2 + _v24
    powp = _math_pow(_v21, nu1 + fast_div(_q13, 1 + _c9 * _v22))
    _Gp_ = fast_div(_pref_ * powp, 1 + powp)
    Dp = 2 * _Dp_
    epsp = fast_div(2 * _v17 - _q15 * (_v18 * _Gp_), Dp + _c7 * (b2p * _Gp_) + _c8 * (b3p * _Gp_^2))
    return (epsu, _fz_, epsp)
end
@inline function _math_total(_f::MathGGA{:gaploc_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1, _c10, _c2, _c3, _c4, _c5, _c6, _c7, _c8, _c9) = _math_constants(Val(:gaploc_c), _R)
    (; _q1, _q10, _q11, _q12, _q13, _q14, _q15, _q2, _q3, _q4, _q5, _q6, _q7, _q8, _q9, g0, nu1, p2, pseries, u2, useries) = _f.params
    _eps = _p.z.threshold
    _z = _p.z
    n = _p.n
    sigma = _p.sigma
    (_v12, _v13, b2u, b3u, _v17, _v18, _Dp_, b2p, b3p, _pref_, _v21, _v22, _Gu_, Du) = _gaploc_c_polarized_part1(n, _c1, _c, _eps, _c2, u2, _q1, _q2, _q3, useries, _c3, _q4, _q5, _q6, p2, _q7, _q8, _q9, pseries, _q10, _q11, _q12, sigma, g0, _c4, _c5, nu1, _q13, _c6)
    (epsu, _fz_, epsp) = _gaploc_c_polarized_part2(_v12, _q14, _v13, _Gu_, Du, _c7, b2u, _c8, b3u, _z, _v21, nu1, _q13, _c9, _v22, _pref_, _Dp_, _v17, _q15, _v18, b2p, b3p)
    return n * (epsu + _c10 * (_fz_ * (epsp - epsu)))
end

@inline function _math_total(_f::MathGGA{:gaploc_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1, _c2, _c3, _c4, _c5, _c6, _c7, _c8) = _math_constants(Val(:gaploc_c), _R)
    (; _q1, _q13, _q14, _q2, _q3, _q4, _q5, _q6, g0, nu1, u2, useries) = _f.params
    _z = _p.z
    n = _p.n
    sigma = _p.sigma
    _v8 = _math_through(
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
                local b3u = _c3 * (eu * _ddu_) - _q4 * fast_div(_v6, _v5^2)
                local b2u = _q5 * (eu * _du_) - _q6 * (_v2 * _v7)
                return (eu * _Du_, _gu_ * b3u, _math_rpow(_u1, Val(-8), Val(3)), _gu_, fast_cbrt(_u1), _math_rpow(_u1, Val(1), Val(6)), _Du_, b2u, b3u)
            end
        ), n
    )
    _v9 = _v8[1]
    _v10 = _v8[2]
    _v11 = _v8[3]
    _gu_ = _v8[4]
    _v12 = _v8[5]
    _v13 = _v8[6]
    _Du_ = _v8[7]
    b2u = _v8[8]
    b3u = _v8[9]
    _v14 = sigma * _v11
    _pref_ = (g0 + _c4 * _v14) * _gu_
    _v15 = fast_sqrt(_v14)
    _tu_ = _v15 * _v13
    powu = _math_pow(_c5 * _v15, nu1 + fast_div(_q13, 1 + _c6 * ((_v14 * _v12) * _tu_)))
    _Gu_ = fast_div(_pref_ * powu, 1 + powu)
    Du = 2 * _Du_
    epsu = fast_div(2 * _v9 - _q14 * (_v10 * _Gu_), Du + _c7 * (b2u * _Gu_) + _c8 * (b3u * _Gu_^2))
    return n * epsu
end

_math_shape(::MathGGA{:gaploc_c}) = _ReducedTotal()
kind(::MathGGA{:gaploc_c}) = :correlation
