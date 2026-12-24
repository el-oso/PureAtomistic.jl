# Written by gen/convert.jl from math/gga/pw91_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pw91_c}) = Val(:pw91_c)
_math_density(::Val{:pw91_c}) = 1.0e-12
_math_external(::Val{:pw91_c}) = ()
_math_defaults(::Val{:pw91_c}, ::Type{Float64}) = (; den = (1.0, 8.723, 0.472), num = (2.568, 23.266, 0.007389))
_math_defaults(::Val{:pw91_c}, ::Type{Float32}) = (; den = (1.0f0, 8.723f0, 0.472f0), num = (2.568f0, 23.266f0, 0.007389f0))
_math_defaults(::Val{:pw91_c}, ::Type{BigFloat}) = (; den = (big"1.0", big"8.723", big"0.472"), num = (big"2.568", big"23.266", big"0.007389"))
_math_constants(::Val{:pw91_c}, ::Type{Float64}) = (; _c1 = -323.4209209405098, _c2 = 323.4209209405098, _c3 = 0.6203504908994, _c4 = 0.6848438000915295, _c5 = 0.4690110305238068, _c6 = 0.0030919459294469712, _r1_1000 = 0.001, _c7 = 0.0007144285714285715, Cxc0 = 0.002568, _c9 = -0.65302932463084, _c10 = 0.5, _c11 = -40.427615117563725, _c12 = 40.427615117563725, _c13 = 0.17121095002288236, _c14 = 0.029313189407737927, _c15 = 0.02473556743557577, _c16 = -2.61211729852336, _c17 = 1.0)
_math_constants(::Val{:pw91_c}, ::Type{Float32}) = (; _c1 = -323.42093f0, _c2 = 323.42093f0, _c3 = 0.6203505f0, _c4 = 0.6848438f0, _c5 = 0.46901104f0, _c6 = 0.003091946f0, _r1_1000 = 0.001f0, _c7 = 0.00071442855f0, Cxc0 = 0.002568f0, _c9 = -0.6530293f0, _c10 = 0.5f0, _c11 = -40.427616f0, _c12 = 40.427616f0, _c13 = 0.17121094f0, _c14 = 0.02931319f0, _c15 = 0.024735568f0, _c16 = -2.6121173f0, _c17 = 1.0f0)
_math_constants(::Val{:pw91_c}, ::Type{BigFloat}) = (; _c1 = big"-3.234209209405097996019995435542055115653012051161228816515891722740582738571232e+02", _c2 = big"3.234209209405097996019995435542055115653012051161228816515891722740582738571232e+02", _c3 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01", _c4 = big"6.848438000915295006572340334760301707395253018333902018972400722903183948924546e-01", _c5 = big"4.690110305238068220927829554406660274538558175920301348447031149215638596897037e-01", _c6 = big"3.09194592944697131377775683248552858491166922365364979846724779197542749681924e-03", _r1_1000 = big"9.999999999999999999999999999999999999999999999999999999999999999999999999999961e-04", _c7 = big"7.144285714285714285714285714285714285714285714285714285714285714285714285714266e-04", Cxc0 = big"0.002568", _c9 = big"-6.530293246308399891942001454667497451768390014165282154340024552669677128422604e-01", _c10 = big"5e-01", _c11 = big"-4.04276151175637249502499429442756889456626506395153602064486465342572842321404e+01", _c12 = big"4.04276151175637249502499429442756889456626506395153602064486465342572842321404e+01", _c13 = big"1.712109500228823751643085083690075426848813254583475504743100180725795987231137e-01", _c14 = big"2.931318940773792638079893471504162671586598859950188342779394468259774123060648e-02", _c15 = big"2.473556743557577051022205465988422867929335378922919838773798233580341997455392e-02", _c16 = big"-2.612117298523359956776800581866998980707356005666112861736009821067870851369042e+00", _c17 = big"1e+00")

@inline function _math_construct(::Val{:pw91_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathGGA{:pw91_c, _T, _P}(_q, (; lda_c_pw = lda_c_pw(_P)), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathGGA{:pw91_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; Cxc0, _c1, _c10, _c2, _c3, _c4, _c5, _c6, _c7, _c9, _r1_1000) = _math_constants(Val(:pw91_c), _R)
    (; den, num) = _f.params
    _n = _p.n
    _sigma = _p.sigma
    _z = _p.z
    _v1 = _component_per_particle(_c.lda_c_pw, _p)
    _v3 = _math_through(
        @inline(
            function (_u2)
                local _u2_upf = _u2.upf
                local _u2_umf = _u2.umf
                local _g_ = _math_rpow(_u2_upf, Val(2), Val(3)) + _math_rpow(_u2_umf, Val(2), Val(3))
                return (_g_^3, _g_^2, _math_ipow(_g_, Val(4)))
            end
        ), _z
    )
    _v4 = _v3[1]
    _v5 = _v3[2]
    _v6 = _v3[3]
    _v8 = _math_through(
        @inline(
            function (_u7)
                local _A_ = fast_inv(_math_expm1(_c1 * _u7))
                return (_A_, _math_expm1(_c2 * _u7))
            end
        ), fast_div(_v1, _v4)
    )
    _A_ = _v8[1]
    _v9 = _v8[2]
    _v12 = _math_through(
        @inline(
            function (_u10)
                local _screening_ = fast_invcbrt(_u10)
                local _v11 = _c3 * _screening_
                local _Cxc_ = fast_div(_math_poly(_v11, num), _math_poly(_v11, den))
                return (_math_rpow(_u10, Val(-7), Val(3)), _Cxc_, _screening_)
            end
        ), _n
    )
    _v13 = _v12[1]
    _Cxc_ = _v12[2]
    _screening_ = _v12[3]
    _v14 = fast_div(_sigma * _v13, _v5)
    _y_ = _A_ * _v14
    y = _c4 * _y_
    _v15 = 1 + y + _c5 * _y_^2
    _whole_ = _v4 * _math_log1p(fast_div(_v9, _v15))
    whole = _c6 * _whole_
    _H0_ = _v4 * _math_log1p(_c4 * fast_div(_v14 * (1 + y), _v15))
    H0 = _c6 * _H0_
    Cxc = _r1_1000 * _Cxc_
    _H1_ = (((_c7 + (-Cxc0 + Cxc)) * _v4) * _v14) * _math_exp(_c9 * ((_v6 * _screening_) * _v14))
    H1 = _c10 * _H1_
    return _n * (_math_select(_math_lt(1, y), whole, _v1 + H0) + H1)
end

@inline function _math_total(_f::MathGGA{:pw91_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; Cxc0, _c11, _c12, _c13, _c14, _c15, _c16, _c17, _c3, _c7, _r1_1000) = _math_constants(Val(:pw91_c), _R)
    (; den, num) = _f.params
    _n = _p.n
    _sigma = _p.sigma
    _v1 = _component_per_particle(_c.lda_c_pw, _p)
    _v3 = _math_through(
        @inline(
            function (_u2)
                local _A_ = fast_inv(_math_expm1(_c11 * _u2))
                return (_A_, _math_expm1(_c12 * _u2))
            end
        ), _v1
    )
    _A_ = _v3[1]
    _v4 = _v3[2]
    _v7 = _math_through(
        @inline(
            function (_u5)
                local _screening_ = fast_invcbrt(_u5)
                local _v6 = _c3 * _screening_
                local _Cxc_ = fast_div(_math_poly(_v6, num), _math_poly(_v6, den))
                return (_math_rpow(_u5, Val(-7), Val(3)), _Cxc_, _screening_)
            end
        ), _n
    )
    _v8 = _v7[1]
    _Cxc_ = _v7[2]
    _screening_ = _v7[3]
    _v9 = _sigma * _v8
    _y_ = _A_ * _v9
    y = _c13 * _y_
    _v10 = 1 + y + _c14 * _y_^2
    _whole_ = _math_log1p(fast_div(_v4, _v10))
    whole = _c15 * _whole_
    _H0_ = _math_log1p(_c13 * fast_div(_v9 * (1 + y), _v10))
    H0 = _c15 * _H0_
    Cxc = _r1_1000 * _Cxc_
    _H1_ = ((_c7 + (-Cxc0 + Cxc)) * _v9) * _math_exp(_c16 * (_screening_ * _v9))
    H1 = _c17 * _H1_
    return _n * (_math_select(_math_lt(1, y), whole, _v1 + H0) + H1)
end

_math_shape(::MathGGA{:pw91_c}) = _ReducedTotal()
kind(::MathGGA{:pw91_c}) = :correlation
