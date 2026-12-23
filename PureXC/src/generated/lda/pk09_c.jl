# Written by gen/convert.jl from math/lda/pk09_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pk09_c}) = Val(:pk09_c)
_math_density(::Val{:pk09_c}) = 1.0e-14
_math_external(::Val{:pk09_c}) = ()
_math_defaults(::Val{:pk09_c}, ::Type{Float64}) = (; a12 = 1.0150830754383913, a14 = 0.8985374602634734, a18 = 0.2220173534761558, a2 = 5.939656549519008, a3 = 2.369580128666418, a4 = 0.05118886552595877, c1 = 132.47909028779435, c10 = 0.4822571819944727, c11 = 0.24690398117909756, c15 = 14.565097171165966, c19 = 111.81154810579778, c2 = 32.40147085167714, c20 = 0.16004110557090126, c21 = 0.78125, c22 = 0.3208669506079574, c23 = 13.284449507299843, c24 = 0.26841867131910735, c25 = 0.4710605979349919, c29 = 42.64905448910311, c3 = 22.56644531625038, c4 = 11.28322265812519, c8 = 116.93504264748091, c9 = 29.62400230469013, eta1 = 0.538074483500437, eta10 = 0.46958449007619, eta2 = -2.22609499098519, eta3 = 0.837303782322808, eta4 = 2.619709858963178, eta5 = 1.03665759464352, eta6 = 0.41081146652128, eta7 = 0.599343256903515, eta8 = 1.70939476802168, eta9 = 0.077123208419481, scale = 1.28, den_r = (-109.7426349321691, 16.266312944424243, 54.403433137390834, -25.15400990418799, 1.0), den_z = (-0.5778610319323944, 2.0970850588349075, -2.5218818358694817, 1.0), num_r = (-113.69336978972719, 24.005021512787113, 49.341312958396706, -23.82423721683793, 0.9440807416951048, 0.000293039144178338), num_z = (-0.32481568604919886, 1.1801314654631911, -1.4269304149842164, 0.580344063812248, -0.0109912236729144), p1 = (0.005317361552716548, 0.02262741699796952, 0.028359261614488256), p2 = (0.0346182074034769, 0.1473137771194929, 0.1846304394851914), p3 = (0.01795667349750801, 0.07641254691754473, 0.09576892532004282), p4 = (0.03591334699501599, 0.1528250938350897, 0.1915378506400854), p5 = (0.07519884823893001, 0.32, 0.4010605239409601), p6 = (0.10532352447676886, 0.4107096967781855, 0.5), p7 = (0.146484375, 0.6233473131272386, 0.78125), p8 = (0.07204858311271498, 0.2528829196169895, 0.25))
_math_defaults(::Val{:pk09_c}, ::Type{Float32}) = (; a12 = 1.0150831f0, a14 = 0.89853746f0, a18 = 0.22201735f0, a2 = 5.9396567f0, a3 = 2.36958f0, a4 = 0.051188864f0, c1 = 132.4791f0, c10 = 0.4822572f0, c11 = 0.24690399f0, c15 = 14.565097f0, c19 = 111.81155f0, c2 = 32.40147f0, c20 = 0.16004111f0, c21 = 0.78125f0, c22 = 0.32086694f0, c23 = 13.28445f0, c24 = 0.26841867f0, c25 = 0.4710606f0, c29 = 42.649055f0, c3 = 22.566444f0, c4 = 11.283222f0, c8 = 116.93504f0, c9 = 29.624002f0, eta1 = 0.5380745f0, eta10 = 0.4695845f0, eta2 = -2.226095f0, eta3 = 0.83730376f0, eta4 = 2.61971f0, eta5 = 1.0366576f0, eta6 = 0.41081145f0, eta7 = 0.59934324f0, eta8 = 1.7093948f0, eta9 = 0.07712321f0, scale = 1.28f0, den_r = (-109.74264f0, 16.266314f0, 54.403435f0, -25.15401f0, 1.0f0), den_z = (-0.577861f0, 2.097085f0, -2.5218818f0, 1.0f0), num_r = (-113.69337f0, 24.005022f0, 49.341312f0, -23.824238f0, 0.94408077f0, 0.00029303913f0), num_z = (-0.3248157f0, 1.1801314f0, -1.4269304f0, 0.5803441f0, -0.010991224f0), p1 = (0.0053173616f0, 0.022627417f0, 0.028359262f0), p2 = (0.034618206f0, 0.14731377f0, 0.18463044f0), p3 = (0.017956674f0, 0.07641254f0, 0.09576893f0), p4 = (0.03591335f0, 0.15282509f0, 0.19153786f0), p5 = (0.07519885f0, 0.32f0, 0.40106052f0), p6 = (0.10532352f0, 0.4107097f0, 0.5f0), p7 = (0.14648438f0, 0.62334734f0, 0.78125f0), p8 = (0.07204858f0, 0.25288293f0, 0.25f0))
_math_defaults(::Val{:pk09_c}, ::Type{BigFloat}) = (; a12 = big"1.01508307543839117", a14 = big"0.898537460263473410", a18 = big"0.222017353476155799", a2 = big"5.93965654951900799", a3 = big"2.36958012866641818", a4 = big"0.051188865525958770", c1 = big"132.479090287794355", c10 = big"0.482257181994472723", c11 = big"0.246903981179097557", c15 = big"14.5650971711659670", c19 = big"111.811548105797788", c2 = big"32.4014708516771368", c20 = big"0.160041105570901272", c21 = big"0.78125", c22 = big"0.32086695060795739", c23 = big"13.2844495072998436", c24 = big"0.268418671319107341", c25 = big"0.471060597934991862", c29 = big"42.6490544891031073", c3 = big"22.5664453162503806", c4 = big"11.2832226581251903", c8 = big"116.935042647480910", c9 = big"29.6240023046901289", eta1 = big"0.538074483500437", eta10 = big"0.46958449007619", eta2 = big"-2.226094990985190", eta3 = big"0.837303782322808", eta4 = big"2.619709858963178", eta5 = big"1.036657594643520", eta6 = big"0.41081146652128", eta7 = big"0.599343256903515", eta8 = big"1.70939476802168", eta9 = big"0.077123208419481", scale = big"1.28", den_r = (big"-109.74263493216910", big"16.2663129444242415", big"54.4034331373908366", big"-25.154009904187990", big"1.0"), den_z = (big"-0.57786103193239430", big"2.09708505883490736", big"-2.52188183586948180", big"1.0"), num_r = (big"-113.693369789727190", big"24.00502151278711440", big"49.34131295839670750", big"-23.8242372168379302", big"0.944080741695104794", big"0.000293039144178338"), num_z = (big"-0.32481568604919886", big"1.180131465463191050", big"-1.42693041498421640", big"0.580344063812247980", big"-0.01099122367291440"), p1 = (big"0.00531736155271654809", big"0.0226274169979695208", big"0.0283592616144882565"), p2 = (big"0.03461820740347690", big"0.1473137771194929", big"0.1846304394851914"), p3 = (big"0.01795667349750801", big"0.07641254691754473", big"0.09576892532004281"), p4 = (big"0.03591334699501599", big"0.1528250938350897", big"0.1915378506400854"), p5 = (big"0.0751988482389300153", big"0.32", big"0.401060523940960082"), p6 = (big"0.105323524476768857", big"0.410709696778185459", big"0.5"), p7 = (big"0.146484374999999999", big"0.623347313127238558", big"0.781250000000000000"), p8 = (big"0.0720485831127149779", big"0.252882919616989509", big"0.25"))
_math_constants(::Val{:pk09_c}, ::Type{Float64}) = (; _c1 = 0.6203504908994, _c2 = 3.093667726280136, _c3 = 19.14156000125461, _c4 = 0.0522423459704672, d0 = 4.304288291990972e-20, d1 = -7.015214918789179e-19, d2 = 0.02810191307312794, _r1_4 = 0.25, _c8 = 6.187335452560272, _c9 = 0.1616204596739955, _r1_8 = 0.125, _c10 = 1.0, _c11 = 0.323240919347991, _c12 = -0.852862547766961, _c13 = 0.8874814465101472, _c14 = 0.852862547766961, _c15 = 366.3993192816305, _c16 = 0.7273745253835519, _c17 = 38.28312000250922, _c18 = 9.570780000627305)
_math_constants(::Val{:pk09_c}, ::Type{Float32}) = (; _c1 = 0.6203505f0, _c2 = 3.0936677f0, _c3 = 19.14156f0, _c4 = 0.052242346f0, d0 = 4.3042883f-20, d1 = -7.015215f-19, d2 = 0.028101914f0, _r1_4 = 0.25f0, _c8 = 6.1873355f0, _c9 = 0.16162045f0, _r1_8 = 0.125f0, _c10 = 1.0f0, _c11 = 0.3232409f0, _c12 = -0.85286254f0, _c13 = 0.88748145f0, _c14 = 0.85286254f0, _c15 = 366.39932f0, _c16 = 0.72737455f0, _c17 = 38.28312f0, _c18 = 9.57078f0)
_math_constants(::Val{:pk09_c}, ::Type{BigFloat}) = (; _c1 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01", _c2 = big"3.093667726280135930968945207222386957954015630148701338703799153226131629194177e+00", _c3 = big"1.914156000125461210628331106302479781487748256670610471872305021000614155469553e+01", _c4 = big"5.224234597046719913553601163733997961414712011332225723472019642135741702738118e-02", d0 = big"4.304288291990971900000000000000000000000000000000000000000000000000000000000008e-20", d1 = big"-7.015214918789178839999999999999999999999999999999999999999999999999999999999975e-19", d2 = big"2.81019130731279407180669899937729560000000000000000000000000000000000000000001e-02", _r1_4 = big"2.5e-01", _c8 = big"6.187335452560271861937890414444773915908031260297402677407598306452263258388353e+00", _c9 = big"1.61620459673995481331661411019665660640147525173244087323300644679783123895464e-01", _r1_8 = big"1.25e-01", _c10 = big"1e+00", _c11 = big"3.23240919347990962663322822039331321280295050346488174646601289359566247790928e-01", _c12 = big"-8.528625477669609792673604744238907730751238116336255577056261958625900087038895e-01", _c13 = big"8.874814465101471914421078383338368710813451347324691954401290988425328592864479e-01", _c14 = big"8.528625477669609792673604744238907730751238116336255577056261958625900087038895e-01", _c15 = big"3.663993192816304658198708029603385439376419961910453257090142895372152929534598e+02", _c16 = big"7.273745253835517980433796400873242282408833125580997984185722286535666727207226e-01", _c17 = big"3.828312000250922421256662212604959562975496513341220943744610042001228310939106e+01", _c18 = big"9.570780000627306053141655531512398907438741283353052359361525105003070777347764e+00")

@inline function _math_construct(::Val{:pk09_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c12, _c13, _c14, _c15, _c16, _c17, _c18, _c2, _c3, _c8) = _math_constants(Val(:pk09_c), _R)
    (; a14, a18, a2, a4, c2, c21, c23, c25, c29, eta10, eta2, eta3, eta4, eta5, eta7, eta8, eta9) = _q
    _q2 = _c12 * eta3
    _q1 = _c13 * eta2
    _q4 = _c12 * eta5
    _q3 = _c14 * eta4
    _q9 = _c3 * a2
    _q10 = _c3 * a4
    _q11 = a14 / _c3
    _q12 = a18 / _c15
    _q13 = c2 / _c3
    _q14 = _c3 * c21
    _q16 = _c3 * c25
    _q15 = c23 / 2
    _q17 = c29 / _c3
    _q6 = _c12 * eta8
    _q5 = _c16 * eta7
    _q8 = _c12 * eta10
    _q7 = _c14 * eta9
    _q18 = _c8 * a2
    _q19 = _c8 * a4
    _q20 = a14 / _c8
    _q21 = a18 / _c17
    _q22 = c2 / _c8
    _q23 = _c8 * c21
    _q24 = _c8 * c25
    _q25 = c29 / _c8
    _q26 = _c2 * a2
    _q27 = _c2 * a4
    _q28 = a14 / _c2
    _q29 = a18 / _c18
    _q30 = c2 / _c2
    _q31 = _c2 * c21
    _q32 = _c2 * c25
    _q33 = c29 / _c2
    return MathLDA{:pk09_c, _T, _P}((; _q..., _q2, _q1, _q4, _q3, _q9, _q10, _q11, _q12, _q13, _q14, _q16, _q15, _q17, _q6, _q5, _q8, _q7, _q18, _q19, _q20, _q21, _q22, _q23, _q24, _q25, _q26, _q27, _q28, _q29, _q30, _q31, _q32, _q33), (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:pk09_c}, _p::MathPoint, _a, _b)
    _R = _math_type(_p.n)
    (; _c1, _c10, _c2, _c3, _c4, _c8, _c9, _r1_4, _r1_8, d0, d1, d2) = _math_constants(Val(:pk09_c), _R)
    (; _q1, _q10, _q11, _q12, _q13, _q14, _q15, _q16, _q17, _q18, _q19, _q2, _q20, _q21, _q22, _q23, _q24, _q25, _q3, _q4, _q5, _q6, _q7, _q8, _q9, a12, a3, c1, c10, c11, c15, c19, c20, c22, c24, c3, c4, c8, c9, den_r, den_z, eta1, eta6, num_r, num_z, p1, p2, p3, p4, p5, p6, p7, p8, scale) = _f.params
    _n = _p.n
    _um = _p.z.um
    _umf = _p.z.umf
    _up = _p.z.up
    _upf = _p.z.upf
    zeta = _p.z.zeta
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _cr_ = _math_rpow(_u1, Val(-1), Val(9))
                local beta_r = eta1 + _q1 * (_math_exp(_q2 * _cr_) * _math_rpow(_u1, Val(-1), Val(12))) + _q3 * (_math_exp(_q4 * _cr_) * _cr_)
                local _kF_ = fast_cbrt(_u1)
                local alpha_r = eta6 + _q5 * (_math_exp(_q6 * _cr_) * _math_rpow(_u1, Val(-2), Val(9))) + _q7 * (_math_exp(_q8 * _cr_) * _cr_)
                local _v2 = _c1 * fast_invcbrt(_u1)
                local _fr_ = fast_div(_math_poly(_v2, num_r), _math_poly(_v2, den_r))
                return (_u1^2, beta_r, _kF_, alpha_r, _fr_)
            end
        ), _n
    )
    _v4 = _v3[1]
    beta_r = _v3[2]
    _kF_ = _v3[3]
    alpha_r = _v3[4]
    _fr_ = _v3[5]
    _kup_ = _kF_ * fast_cbrt(_upf)
    _kdn_ = _kF_ * fast_cbrt(_umf)
    kup = _c2 * _kup_
    kdn = _c2 * _kdn_
    _k_ud_ = fast_div((beta_r * _kup_) * _kdn_, kup + kdn)
    _v11 = _math_through(
        @inline(
            function (_u5)
                local at_ud = fast_atan(a3 + _q9 * _u5)
                local k_ud = _c3 * _u5
                local P1_ud = _math_poly(k_ud, p1)
                local _v6 = _math_log(k_ud)
                local _v7 = -at_ud * _math_poly(k_ud, p2) - _math_log(P1_ud) * _math_poly(k_ud, p3) + _v6 * _math_poly(k_ud, p4)
                local _v8 = fast_inv(_u5)
                local Q1_ud = fast_div(a12 + (_c4 * fast_div(_v7, _u5) - _q10 * _u5) + _q11 * _v8 + _q12 * fast_inv(_u5^2), P1_ud)
                local _v9 = -c1 - _q13 * _v8 - c3 * _v6 + c4 * _math_log(_math_poly(k_ud, p5)) + c8 * at_ud + c9 * _math_log(c10 + k_ud)
                local _Q2_ud_ = fast_div(_v9 - c11 * _math_log(_math_poly(k_ud, p6)), _u5)
                local Q2_ud = _c4 * _Q2_ud_
                local r8_ud = fast_sqrt(_math_poly(k_ud, p8))
                local _v10 = c19 * fast_atan(fast_div(c20, c22 + _q14 * _u5)) - _q15 * _math_log(fast_div((c24 + r8_ud + _q16 * _u5)^2, _math_poly(k_ud, (d0, d1, d2))))
                local _Q3_ud_ = fast_div(_v10 - c15 * _math_log(_math_poly(k_ud, p7)) - _q17 * fast_div(r8_ud, _u5), _u5)
                local Q3_ud = _c4 * _Q3_ud_
                return Q1_ud + Q2_ud + Q3_ud
            end
        ), _k_ud_
    )
    _opposite_ = (_up * _um) * _v11
    opposite = _r1_4 * _opposite_
    _mup_ = fast_div(_fr_ * _math_poly(zeta, num_z), _math_poly(zeta, den_z))
    mup = scale * _mup_
    _k_uu_ = fast_div(alpha_r * _kup_, _math_pow(_upf, mup) + _math_pow(_umf, mup))
    _v18 = _math_through(
        @inline(
            function (_u12)
                local at_uu = fast_atan(a3 + _q18 * _u12)
                local k_uu = _c8 * _u12
                local P1_uu = _math_poly(k_uu, p1)
                local _v13 = fast_log(k_uu)
                local _v14 = -at_uu * _math_poly(k_uu, p2) - _math_log(P1_uu) * _math_poly(k_uu, p3) + _v13 * _math_poly(k_uu, p4)
                local _v15 = fast_inv(_u12)
                local Q1_uu = fast_div(a12 + (_c9 * fast_div(_v14, _u12) - _q19 * _u12) + _q20 * _v15 + _q21 * _math_rpow(_u12, Val(-2), Val(1)), P1_uu)
                local _v16 = -c1 - _q22 * _v15 - c3 * _v13 + c4 * _math_log(_math_poly(k_uu, p5)) + c8 * at_uu + c9 * fast_log(c10 + k_uu)
                local _Q2_uu_ = fast_div(_v16 - c11 * _math_log(_math_poly(k_uu, p6)), _u12)
                local Q2_uu = _c9 * _Q2_uu_
                local r8_uu = fast_sqrt(_math_poly(k_uu, p8))
                local _v17 = c19 * fast_atan(fast_div(c20, c22 + _q23 * _u12)) - _q15 * _math_log(fast_div((c24 + r8_uu + _q24 * _u12)^2, _math_poly(k_uu, (d0, d1, d2))))
                local _Q3_uu_ = fast_div(_v17 - c15 * _math_log(_math_poly(k_uu, p7)) - _q25 * fast_div(r8_uu, _u12), _u12)
                local Q3_uu = _c9 * _Q3_uu_
                return Q1_uu + Q2_uu + Q3_uu
            end
        ), _k_uu_
    )
    _v19 = -zeta
    _mdn_ = fast_div(_fr_ * _math_poly(_v19, num_z), _math_poly(_v19, den_z))
    mdn = scale * _mdn_
    _k_dd_ = fast_div(alpha_r * _kdn_, _math_pow(_upf, mdn) + _math_pow(_umf, mdn))
    _v26 = _math_through(
        @inline(
            function (_u20)
                local at_dd = fast_atan(a3 + _q18 * _u20)
                local k_dd = _c8 * _u20
                local P1_dd = _math_poly(k_dd, p1)
                local _v21 = fast_log(k_dd)
                local _v22 = -at_dd * _math_poly(k_dd, p2) - _math_log(P1_dd) * _math_poly(k_dd, p3) + _v21 * _math_poly(k_dd, p4)
                local _v23 = fast_inv(_u20)
                local Q1_dd = fast_div(a12 + (_c9 * fast_div(_v22, _u20) - _q19 * _u20) + _q20 * _v23 + _q21 * _math_rpow(_u20, Val(-2), Val(1)), P1_dd)
                local _v24 = -c1 - _q22 * _v23 - c3 * _v21 + c4 * _math_log(_math_poly(k_dd, p5)) + c8 * at_dd + c9 * fast_log(c10 + k_dd)
                local _Q2_dd_ = fast_div(_v24 - c11 * _math_log(_math_poly(k_dd, p6)), _u20)
                local Q2_dd = _c9 * _Q2_dd_
                local r8_dd = fast_sqrt(_math_poly(k_dd, p8))
                local _v25 = c19 * fast_atan(fast_div(c20, c22 + _q23 * _u20)) - _q15 * _math_log(fast_div((c24 + r8_dd + _q24 * _u20)^2, _math_poly(k_dd, (d0, d1, d2))))
                local _Q3_dd_ = fast_div(_v25 - c15 * _math_log(_math_poly(k_dd, p7)) - _q25 * fast_div(r8_dd, _u20), _u20)
                local Q3_dd = _c9 * _Q3_dd_
                return Q1_dd + Q2_dd + Q3_dd
            end
        ), _k_dd_
    )
    parallel = _r1_8 * (_up^2 * _v18) + _r1_8 * (_um^2 * _v26)
    return _c10 * (_v4 * (opposite + parallel))
end

@inline function _math_total(_f::MathLDA{:pk09_c}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _c10, _c11, _c2, _c3, _c4, _r1_4, _r1_8, d0, d1, d2) = _math_constants(Val(:pk09_c), _R)
    (; _q1, _q10, _q11, _q12, _q13, _q14, _q15, _q16, _q17, _q2, _q26, _q27, _q28, _q29, _q3, _q30, _q31, _q32, _q33, _q4, _q5, _q6, _q7, _q8, _q9, a12, a3, c1, c10, c11, c15, c19, c20, c22, c24, c3, c4, c8, c9, eta1, eta6, p1, p2, p3, p4, p5, p6, p7, p8) = _f.params
    _n = _p.n
    _v13 = _math_through(
        @inline(
            function (_u1)
                local _cr_ = _math_rpow(_u1, Val(-1), Val(9))
                local beta_r = eta1 + _q1 * (_math_exp(_q2 * _cr_) * _math_rpow(_u1, Val(-1), Val(12))) + _q3 * (_math_exp(_q4 * _cr_) * _cr_)
                local _kF_ = fast_cbrt(_u1)
                local kF = _c2 * _kF_
                local _k_ud_ = fast_div((beta_r * _kF_) * _kF_, kF + kF)
                local at_ud = fast_atan(a3 + _q9 * _k_ud_)
                local k_ud = _c3 * _k_ud_
                local P1_ud = _math_poly(k_ud, p1)
                local _v2 = _math_log(k_ud)
                local _v3 = -at_ud * _math_poly(k_ud, p2) - _math_log(P1_ud) * _math_poly(k_ud, p3) + _v2 * _math_poly(k_ud, p4)
                local _v4 = fast_inv(_k_ud_)
                local Q1_ud = fast_div(a12 + (_c4 * fast_div(_v3, _k_ud_) - _q10 * _k_ud_) + _q11 * _v4 + _q12 * fast_inv(_k_ud_^2), P1_ud)
                local _v5 = -c1 - _q13 * _v4 - c3 * _v2 + c4 * _math_log(_math_poly(k_ud, p5)) + c8 * at_ud + c9 * _math_log(c10 + k_ud)
                local _Q2_ud_ = fast_div(_v5 - c11 * _math_log(_math_poly(k_ud, p6)), _k_ud_)
                local Q2_ud = _c4 * _Q2_ud_
                local r8_ud = fast_sqrt(_math_poly(k_ud, p8))
                local _v6 = c19 * fast_atan(fast_div(c20, c22 + _q14 * _k_ud_)) - _q15 * _math_log(fast_div((c24 + r8_ud + _q16 * _k_ud_)^2, _math_poly(k_ud, (d0, d1, d2))))
                local _Q3_ud_ = fast_div(_v6 - c15 * _math_log(_math_poly(k_ud, p7)) - _q17 * fast_div(r8_ud, _k_ud_), _k_ud_)
                local Q3_ud = _c4 * _Q3_ud_
                local _opposite_ = Q1_ud + Q2_ud + Q3_ud
                local opposite = _r1_4 * _opposite_
                local alpha_r = eta6 + _q5 * (_math_exp(_q6 * _cr_) * _math_rpow(_u1, Val(-2), Val(9))) + _q7 * (_math_exp(_q8 * _cr_) * _cr_)
                local _k_uu_ = alpha_r * _kF_
                local at_uu = fast_atan(a3 + _q26 * _k_uu_)
                local k_uu = _c2 * _k_uu_
                local P1_uu = _math_poly(k_uu, p1)
                local _v7 = fast_log(k_uu)
                local _v8 = -at_uu * _math_poly(k_uu, p2) - _math_log(P1_uu) * _math_poly(k_uu, p3) + _v7 * _math_poly(k_uu, p4)
                local _v9 = fast_inv(_k_uu_)
                local Q1_uu = fast_div(a12 + (_c11 * fast_div(_v8, _k_uu_) - _q27 * _k_uu_) + _q28 * _v9 + _q29 * _math_rpow(_k_uu_, Val(-2), Val(1)), P1_uu)
                local _v10 = -c1 - _q30 * _v9 - c3 * _v7 + c4 * _math_log(_math_poly(k_uu, p5)) + c8 * at_uu + c9 * fast_log(c10 + k_uu)
                local _Q2_uu_ = fast_div(_v10 - c11 * _math_log(_math_poly(k_uu, p6)), _k_uu_)
                local Q2_uu = _c11 * _Q2_uu_
                local r8_uu = fast_sqrt(_math_poly(k_uu, p8))
                local _v11 = c19 * fast_atan(fast_div(c20, c22 + _q31 * _k_uu_)) - _q15 * _math_log(fast_div((c24 + r8_uu + _q32 * _k_uu_)^2, _math_poly(k_uu, (d0, d1, d2))))
                local _Q3_uu_ = fast_div(_v11 - c15 * _math_log(_math_poly(k_uu, p7)) - _q33 * fast_div(r8_uu, _k_uu_), _k_uu_)
                local Q3_uu = _c11 * _Q3_uu_
                local _v12 = _r1_8 * (Q1_uu + Q2_uu + Q3_uu)
                local parallel = _v12 + _v12
                return _u1^2 * (opposite + parallel)
            end
        ), _n
    )
    return _c10 * _v13
end

_math_shape(::MathLDA{:pk09_c}) = _JointTotal()
kind(::MathLDA{:pk09_c}) = :correlation
