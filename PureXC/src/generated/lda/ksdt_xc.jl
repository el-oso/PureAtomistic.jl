# Written by gen/convert.jl from math/lda/ksdt_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:ksdt_xc}) = Val(:ksdt_xc)
_math_external(::Val{:ksdt_xc}) = (:temperature,)
_math_defaults(::Val{:ksdt_xc}, ::Type{Float64}) = (; cF1 = 0.84893, cF2 = 0.167952, cF3 = 0.08882, cP1 = 0.870089, cP2 = 0.193077, cP3 = 2.414644, temperature = 0.0, bF = (0.329001, 111.598308, 0.537053), bFd = (1.0, 105.086663, 1.262331946799138), bP = (0.283997, 48.932154, 0.370919), bPd = (1.0, 61.095357, 0.8718374227027677), dF = (0.55133, 180.213159, 134.486231), dFd = (1.0, 103.861695, 17.75071), dP = (0.579824, 94.537454, 97.839603), dPd = (1.0, 59.939999, 24.388037), eF = (0.153124, 19.543945, 43.400337), eFd = (1.0, 120.255145, 15.662836), eP = (0.212036, 16.731249, 28.485792), ePd = (1.0, 34.028876, 17.235515))
_math_defaults(::Val{:ksdt_xc}, ::Type{Float32}) = (; cF1 = 0.84893f0, cF2 = 0.167952f0, cF3 = 0.08882f0, cP1 = 0.870089f0, cP2 = 0.193077f0, cP3 = 2.414644f0, temperature = 0.0f0, bF = (0.329001f0, 111.598305f0, 0.537053f0), bFd = (1.0f0, 105.08666f0, 1.262332f0), bP = (0.283997f0, 48.932156f0, 0.370919f0), bPd = (1.0f0, 61.095356f0, 0.87183744f0), dF = (0.55133f0, 180.21317f0, 134.48624f0), dFd = (1.0f0, 103.861694f0, 17.75071f0), dP = (0.579824f0, 94.53745f0, 97.8396f0), dPd = (1.0f0, 59.94f0, 24.388037f0), eF = (0.153124f0, 19.543945f0, 43.400337f0), eFd = (1.0f0, 120.25514f0, 15.662836f0), eP = (0.212036f0, 16.731249f0, 28.485792f0), ePd = (1.0f0, 34.028877f0, 17.235516f0))
_math_defaults(::Val{:ksdt_xc}, ::Type{BigFloat}) = (; cF1 = big"0.8489300", cF2 = big"0.1679520", cF3 = big"0.0888200", cP1 = big"0.8700890", cP2 = big"0.1930770", cP3 = big"2.4146440", temperature = big"0.0", bF = (big"0.3290010", big"111.5983080", big"0.5370530"), bFd = (big"1.0", big"105.0866630", big"1.26233194679913807935662124247"), bP = (big"0.2839970", big"48.9321540", big"0.3709190"), bPd = (big"1.0", big"61.0953570", big"0.871837422702767684673873513724"), dF = (big"0.5513300", big"180.2131590", big"134.4862310"), dFd = (big"1.0", big"103.8616950", big"17.7507100"), dP = (big"0.5798240", big"94.5374540", big"97.8396030"), dPd = (big"1.0", big"59.9399990", big"24.3880370"), eF = (big"0.1531240", big"19.5439450", big"43.4003370"), eFd = (big"1.0", big"120.2551450", big"15.6628360"), eP = (big"0.2120360", big"16.7312490", big"28.4857920"), ePd = (big"1.0", big"34.0288760", big"17.2355150"))
_math_file(::Val{:corrksdt_xc}) = Val(:ksdt_xc)
_math_external(::Val{:corrksdt_xc}) = (:temperature,)
_math_defaults(::Val{:corrksdt_xc}, ::Type{Float64}) = (; cF1 = 0.84893, cF2 = 0.167952, cF3 = 0.08882, cP1 = 0.87513, cP2 = -0.25632, cP3 = 0.953988, temperature = 0.0, bF = (0.329001, 111.598308, 0.537053), bFd = (1.0, 105.086663, 1.262331946799138), bP = (0.342554, 9.141315, 0.448483), bPd = (1.0, 18.553096, 1.054149997293224), dF = (0.55133, 180.213159, 134.486231), dFd = (1.0, 103.861695, 17.75071), dP = (0.725917, 2.237347, 0.280748), dPd = (1.0, 4.185911, 0.692183), eF = (0.153124, 19.543945, 43.400337), eFd = (1.0, 120.255145, 15.662836), eP = (0.255415, 0.931933, 0.115398), ePd = (1.0, 17.234117, 0.451437))
_math_defaults(::Val{:corrksdt_xc}, ::Type{Float32}) = (; cF1 = 0.84893f0, cF2 = 0.167952f0, cF3 = 0.08882f0, cP1 = 0.87513f0, cP2 = -0.25632f0, cP3 = 0.953988f0, temperature = 0.0f0, bF = (0.329001f0, 111.598305f0, 0.537053f0), bFd = (1.0f0, 105.08666f0, 1.262332f0), bP = (0.342554f0, 9.141315f0, 0.448483f0), bPd = (1.0f0, 18.553097f0, 1.05415f0), dF = (0.55133f0, 180.21317f0, 134.48624f0), dFd = (1.0f0, 103.861694f0, 17.75071f0), dP = (0.725917f0, 2.237347f0, 0.280748f0), dPd = (1.0f0, 4.185911f0, 0.692183f0), eF = (0.153124f0, 19.543945f0, 43.400337f0), eFd = (1.0f0, 120.25514f0, 15.662836f0), eP = (0.255415f0, 0.931933f0, 0.115398f0), ePd = (1.0f0, 17.234118f0, 0.451437f0))
_math_defaults(::Val{:corrksdt_xc}, ::Type{BigFloat}) = (; cF1 = big"0.8489300", cF2 = big"0.1679520", cF3 = big"0.0888200", cP1 = big"0.875130", cP2 = big"-0.256320", cP3 = big"0.953988", temperature = big"0.0", bF = (big"0.3290010", big"111.5983080", big"0.5370530"), bFd = (big"1.0", big"105.0866630", big"1.26233194679913807935662124247"), bP = (big"0.342554", big"9.141315", big"0.448483"), bPd = (big"1.0", big"18.553096", big"1.05414999729322402165649834296"), dF = (big"0.5513300", big"180.2131590", big"134.4862310"), dFd = (big"1.0", big"103.8616950", big"17.7507100"), dP = (big"0.725917", big"2.237347", big"0.280748"), dPd = (big"1.0", big"4.185911", big"0.692183"), eF = (big"0.1531240", big"19.5439450", big"43.4003370"), eFd = (big"1.0", big"120.2551450", big"15.6628360"), eP = (big"0.255415", big"0.931933", big"0.115398"), ePd = (big"1.0", big"17.234117", big"0.451437"))
_math_file(::Val{:gdsmfb_xc}) = Val(:ksdt_xc)
_math_external(::Val{:gdsmfb_xc}) = (:temperature,)
_math_defaults(::Val{:gdsmfb_xc}, ::Type{Float64}) = (; cF1 = 0.91126873, cF2 = -0.0307957123308, cF3 = 1.0, cP1 = 0.8759442, cP2 = -0.230130843551, cP3 = 1.0, temperature = 0.0, bF = (0.84987704, 3.04033012073, 0.0775730131248), bFd = (1.0, 7.57703592489, 0.22972614201992675), bP = (0.3436902, 7.82159531356, 0.300483986662), bPd = (1.0, 15.8443467125, 0.7062813835226853), dF = (1.48658718, 4.92684905511, 0.0849387225179), dFd = (1.0, 8.3269821188, 0.218864952126), dP = (0.72700876, 2.38264734144, 0.30221237251), dPd = (1.0, 4.39347718395, 0.729951339845), eF = (0.27454097, 0.400994856555, 2.88773194962), eFd = (1.0, 6.33499237092, 24.823008753), eP = (0.25388214, 0.815795138599, 0.0646844410481), ePd = (1.0, 15.0984620477, 0.230761357474))
_math_defaults(::Val{:gdsmfb_xc}, ::Type{Float32}) = (; cF1 = 0.9112687f0, cF2 = -0.030795712f0, cF3 = 1.0f0, cP1 = 0.8759442f0, cP2 = -0.23013084f0, cP3 = 1.0f0, temperature = 0.0f0, bF = (0.84987706f0, 3.0403302f0, 0.07757302f0), bFd = (1.0f0, 7.577036f0, 0.22972614f0), bP = (0.3436902f0, 7.821595f0, 0.30048397f0), bPd = (1.0f0, 15.844347f0, 0.70628136f0), dF = (1.4865872f0, 4.926849f0, 0.08493872f0), dFd = (1.0f0, 8.3269825f0, 0.21886495f0), dP = (0.72700876f0, 2.3826473f0, 0.3022124f0), dPd = (1.0f0, 4.393477f0, 0.7299513f0), eF = (0.27454096f0, 0.40099487f0, 2.887732f0), eFd = (1.0f0, 6.3349924f0, 24.82301f0), eP = (0.25388214f0, 0.8157951f0, 0.06468444f0), ePd = (1.0f0, 15.098462f0, 0.23076136f0))
_math_defaults(::Val{:gdsmfb_xc}, ::Type{BigFloat}) = (; cF1 = big"0.91126873", cF2 = big"-0.0307957123308", cF3 = big"1.0", cP1 = big"0.87594420", cP2 = big"-0.2301308435510", cP3 = big"1.0", temperature = big"0.0", bF = (big"0.84987704", big"3.04033012073", big"0.0775730131248"), bFd = (big"1.0", big"7.57703592489", big"0.22972614201992673860"), bP = (big"0.34369020", big"7.82159531356", big"0.300483986662"), bPd = (big"1.0", big"15.8443467125", big"0.70628138352268528131"), dF = (big"1.48658718", big"4.92684905511", big"0.0849387225179"), dFd = (big"1.0", big"8.3269821188", big"0.218864952126"), dP = (big"0.72700876", big"2.38264734144", big"0.302212372510"), dPd = (big"1.0", big"4.39347718395", big"0.729951339845"), eF = (big"0.27454097", big"0.400994856555", big"2.88773194962"), eFd = (big"1.0", big"6.33499237092", big"24.823008753"), eP = (big"0.25388214", big"0.815795138599", big"0.0646844410481"), ePd = (big"1.0", big"15.0984620477", big"0.230761357474"))
_math_constants(::Val{:ksdt_xc}, ::Type{Float64}) = (; a0 = 0.75, a2 = 3.04363, a3 = -0.09227, a4 = 1.7035, h2 = 8.31051, h4 = 5.1105, _c7 = 0.7876233178997433, aexch = 0.6108870577108572, _c9 = 0.7696694631182531, _c10 = 1.6119919540164696, g0 = 0.6666666666666666, _c11 = 0.008639062971314134, _c12 = 0.11365317273669728, l0 = 1.064009, _c14 = 0.2089693838818688, temperature_floor = 1.0e-8, _c16 = 1.5874010519681996, _c17 = -0.2089693838818688, _c18 = 0.09423799209337347)
_math_constants(::Val{:ksdt_xc}, ::Type{Float32}) = (; a0 = 0.75f0, a2 = 3.04363f0, a3 = -0.09227f0, a4 = 1.7035f0, h2 = 8.31051f0, h4 = 5.1105f0, _c7 = 0.78762335f0, aexch = 0.61088705f0, _c9 = 0.7696695f0, _c10 = 1.611992f0, g0 = 0.6666667f0, _c11 = 0.008639063f0, _c12 = 0.113653176f0, l0 = 1.064009f0, _c14 = 0.20896938f0, temperature_floor = 1.0f-8, _c16 = 1.587401f0, _c17 = -0.20896938f0, _c18 = 0.09423799f0)
_math_constants(::Val{:ksdt_xc}, ::Type{BigFloat}) = (; a0 = big"0.750", a2 = big"3.043630", a3 = big"-0.0922700", a4 = big"1.703500", h2 = big"8.310510", h4 = big"5.11050", _c7 = big"7.876233178997432505280115362411661790364128683798459141582596470206836937300677e-01", aexch = big"6.108870577108571913007393134022697649003242441708752327800527812699259336781177e-01", _c9 = big"7.696694631182531658018655526735302207774377924859591819415734686282764178878652e-01", _c10 = big"1.611991954016469640716966846639284938944614072323861555692292075378950965057139e+00", g0 = big"6.666666666666666666666666666666666666666666666666666666666666666666666666666695e-01", _c11 = big"8.639062971314134572120329665258563536343783702410277161660083544619475128482621e-03", _c12 = big"1.136531727366972782537121920216493424840028381636769848150896938872078183654462e-01", l0 = big"1.064009", _c14 = big"2.089693838818687965421440465493599184565884804532890289388807856854296681095247e-01", temperature_floor = big"1e-8", _c16 = big"1.587401051968199474751705639272308260391493327899853009808285761825216505624223e+00", _c17 = big"-2.089693838818687965421440465493599184565884804532890289388807856854296681095247e-01", _c18 = big"9.423799209337346857842863377993695131855902239415866701880272755489658449522817e-02")

@inline function _math_construct(::Val{:ksdt_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c14, _c16, _c17, _c18, temperature_floor) = _math_constants(Val(:ksdt_xc), _R)
    (; cF3, cP3, temperature) = _q
    _q1 = _c14 * max(temperature, temperature_floor)
    _q2 = (-2) / _q1
    _q3 = (-2) / sqrt(_q1)
    _q4 = _q1^2
    _q5 = (-cP3) / _q1
    _q6 = _q1 / _c16
    _q7 = (-2) / _q6
    _q8 = (-2) / sqrt(_q6)
    _q9 = _q6^2
    _q10 = (-cF3) / _q6
    _q11 = _c17 * max(temperature, temperature_floor)
    _q12 = _c18 * max(temperature, temperature_floor)
    return MathLDA{:ksdt_xc, _T, _P}((; _q..., _q1, _q2, _q3, _q4, _q5, _q6, _q7, _q8, _q9, _q10, _q11, _q12), (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:ksdt_xc}, _p::MathPoint, _a, _b)
    _R = _math_type(_p.n)
    (; _c10, _c11, _c12, _c7, _c9, a0, a2, a3, a4, aexch, g0, h2, h4, l0) = _math_constants(Val(:ksdt_xc), _R)
    (; _q1, _q10, _q11, _q12, _q2, _q3, _q4, _q5, _q6, _q7, _q8, _q9, bF, bFd, bP, bPd, cF1, cF2, cP1, cP2, dF, dFd, dP, dPd, eF, eFd, eP, ePd) = _f.params
    _n = _p.n
    _umf = _p.z.umf
    _upf = _p.z.upf
    _v12 = _math_through(
        @inline(
            function (_u1)
                local _thP_ = _math_rpow(_u1, Val(-2), Val(3))
                local thP = _q1 * _thP_
                local aNP = _math_poly(thP, (a0, 0, a2, a3, a4))
                local _v2 = _math_rpow(_u1, Val(2), Val(3))
                local k1P = _math_expm1(_q2 * _v2)
                local _v3 = fast_cbrt(_u1)
                local k2P = _math_expm1(_q3 * _v3)
                local v2P = 2 + k2P
                local _v4 = _math_rpow(_u1, Val(-4), Val(3))
                local _v5 = _q4 * _v4
                local dDP = _math_poly(_v5, dPd)
                local secondP = v2P * dDP
                local bDP = _math_poly(_v5, bPd)
                local thirdP = (k1P * secondP) * bDP
                local eDP = _math_poly(_v5, ePd)
                local bNP = _math_poly(_v5, bP)
                local v1P = 2 + k1P
                local aDP = _math_poly(_v5, (1, h2, h4))
                local firstP = v1P * aDP
                local fourthP = (k2P * firstP) * eDP
                local eNP = _math_poly(_v5, eP)
                local _v6 = _math_rpow(_u1, Val(-1), Val(6))
                local _v7 = (bNP * dDP) * fourthP + _c7 * (((((cP1 + cP2 * _math_exp(_q5 * _v2)) * eNP) * aDP) * thirdP) * _v6)
                local topP = aexch * ((aNP * thirdP) * eDP) + _c7 * (_v7 * _v6)
                local _v8 = fast_invcbrt(_u1)
                local dNP = _math_poly(_v5, dP)
                local lowP = ((firstP * secondP) * bDP) * eDP - _c7 * (((dNP * bDP) * fourthP + _c7 * (((eNP * aDP) * thirdP) * _v6)) * _v6)
                local _fP_ = fast_div(topP, _v8 * lowP)
                local thF = _q6 * _thP_
                local aNF = _math_poly(thF, (a0, 0, a2, a3, a4))
                local k1F = _math_expm1(_q7 * _v2)
                local k2F = _math_expm1(_q8 * _v3)
                local v2F = 2 + k2F
                local _v9 = _q9 * _v4
                local dDF = _math_poly(_v9, dFd)
                local secondF = v2F * dDF
                local bDF = _math_poly(_v9, bFd)
                local thirdF = (k1F * secondF) * bDF
                local eDF = _math_poly(_v9, eFd)
                local bNF = _math_poly(_v9, bF)
                local v1F = 2 + k1F
                local aDF = _math_poly(_v9, (1, h2, h4))
                local firstF = v1F * aDF
                local fourthF = (k2F * firstF) * eDF
                local eNF = _math_poly(_v9, eF)
                local _v10 = (bNF * dDF) * fourthF + _c7 * (((((cF1 + cF2 * _math_exp(_q10 * _v2)) * eNF) * aDF) * thirdF) * _v6)
                local topF = _c9 * ((aNF * thirdF) * eDF) + _c7 * (_v10 * _v6)
                local dNF = _math_poly(_v9, dF)
                local lowF = ((firstF * secondF) * bDF) * eDF - _c7 * (((dNF * bDF) * fourthF + _c7 * (((eNF * aDF) * thirdF) * _v6)) * _v6)
                local _fF_ = fast_div(topF, _v8 * lowF)
                local fF = _c10 * _fF_
                local _v11 = fast_div(g0 - _c11 * _v8, 1 + _c12 * _v8) * _math_exp(_q11 * (_thP_ * (l0 + _q12 * _math_rpow(_u1, Val(-5), Val(6)))))
                local expo = 2 - _v11
                return (_fP_, fF - _c10 * _fP_, _v11, _math_pow(2, expo))
            end
        ), _n
    )
    _fP_ = _v12[1]
    _v13 = _v12[2]
    _v14 = _v12[3]
    _v15 = _v12[4]
    fP = _c10 * _fP_
    expo = 2 - _v14
    interp = fast_div(-2 + (_math_pow(_upf, expo) + _math_pow(_umf, expo)), -2 + _v15)
    return _n * (fP + _v13 * interp)
end

@inline function _math_total(_f::MathLDA{:ksdt_xc}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _c10, _c7, a0, a2, a3, a4, aexch, h2, h4) = _math_constants(Val(:ksdt_xc), _R)
    (; _q1, _q2, _q3, _q4, _q5, bP, bPd, cP1, cP2, dP, dPd, eP, ePd) = _f.params
    _n = _p.n
    _v6 = _math_through(
        @inline(
            function (_u1)
                local _thP_ = _math_rpow(_u1, Val(-2), Val(3))
                local thP = _q1 * _thP_
                local aNP = _math_poly(thP, (a0, 0, a2, a3, a4))
                local _v2 = _math_rpow(_u1, Val(2), Val(3))
                local k1P = _math_expm1(_q2 * _v2)
                local k2P = _math_expm1(_q3 * fast_cbrt(_u1))
                local v2P = 2 + k2P
                local _v3 = _q4 * _math_rpow(_u1, Val(-4), Val(3))
                local dDP = _math_poly(_v3, dPd)
                local secondP = v2P * dDP
                local bDP = _math_poly(_v3, bPd)
                local thirdP = (k1P * secondP) * bDP
                local eDP = _math_poly(_v3, ePd)
                local bNP = _math_poly(_v3, bP)
                local v1P = 2 + k1P
                local aDP = _math_poly(_v3, (1, h2, h4))
                local firstP = v1P * aDP
                local fourthP = (k2P * firstP) * eDP
                local eNP = _math_poly(_v3, eP)
                local _v4 = _math_rpow(_u1, Val(-1), Val(6))
                local _v5 = (bNP * dDP) * fourthP + _c7 * (((((cP1 + cP2 * _math_exp(_q5 * _v2)) * eNP) * aDP) * thirdP) * _v4)
                local topP = aexch * ((aNP * thirdP) * eDP) + _c7 * (_v5 * _v4)
                local dNP = _math_poly(_v3, dP)
                local lowP = ((firstP * secondP) * bDP) * eDP - _c7 * (((dNP * bDP) * fourthP + _c7 * (((eNP * aDP) * thirdP) * _v4)) * _v4)
                local _fP_ = fast_div(topP, fast_invcbrt(_u1) * lowP)
                return _u1 * _fP_
            end
        ), _n
    )
    return _c10 * _v6
end

_math_shape(::MathLDA{:ksdt_xc}) = _JointTotal()
kind(::MathLDA{:ksdt_xc}) = :exchange_correlation
