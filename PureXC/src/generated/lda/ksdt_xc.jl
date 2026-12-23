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
_math_constants(::Val{:ksdt_xc}, ::Type{Float64}) = (; a0 = 0.75, a2 = 3.04363, a3 = -0.09227, a4 = 1.7035, h2 = 8.31051, h4 = 5.1105, aexch = 0.6108870577108572, _c8 = 0.7876233178997433, _c9 = 0.6203504908994, _c10 = 0.7696694631182531, _c11 = -1.6119919540164696, g0 = 0.6666666666666666, _c12 = 0.008639062971314134, _c13 = 0.11365317273669728, l0 = 1.064009, _c15 = 1.6119919540164696, _c16 = 0.2089693838818688, temperature_floor = 1.0e-8, _c18 = 1.5874010519681996, _c19 = -0.2089693838818688, _c20 = 0.09423799209337347)
_math_constants(::Val{:ksdt_xc}, ::Type{Float32}) = (; a0 = 0.75f0, a2 = 3.04363f0, a3 = -0.09227f0, a4 = 1.7035f0, h2 = 8.31051f0, h4 = 5.1105f0, aexch = 0.61088705f0, _c8 = 0.78762335f0, _c9 = 0.6203505f0, _c10 = 0.7696695f0, _c11 = -1.611992f0, g0 = 0.6666667f0, _c12 = 0.008639063f0, _c13 = 0.113653176f0, l0 = 1.064009f0, _c15 = 1.611992f0, _c16 = 0.20896938f0, temperature_floor = 1.0f-8, _c18 = 1.587401f0, _c19 = -0.20896938f0, _c20 = 0.09423799f0)
_math_constants(::Val{:ksdt_xc}, ::Type{BigFloat}) = (; a0 = big"0.750", a2 = big"3.043630", a3 = big"-0.0922700", a4 = big"1.703500", h2 = big"8.310510", h4 = big"5.11050", aexch = big"6.108870577108571913007393134022697649003242441708752327800527812699259336781177e-01", _c8 = big"7.876233178997432505280115362411661790364128683798459141582596470206836937300677e-01", _c9 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01", _c10 = big"7.696694631182531658018655526735302207774377924859591819415734686282764178878652e-01", _c11 = big"-1.611991954016469640716966846639284938944614072323861555692292075378950965057139e+00", g0 = big"6.666666666666666666666666666666666666666666666666666666666666666666666666666695e-01", _c12 = big"8.639062971314134572120329665258563536343783702410277161660083544619475128482621e-03", _c13 = big"1.136531727366972782537121920216493424840028381636769848150896938872078183654462e-01", l0 = big"1.064009", _c15 = big"1.611991954016469640716966846639284938944614072323861555692292075378950965057139e+00", _c16 = big"2.089693838818687965421440465493599184565884804532890289388807856854296681095247e-01", temperature_floor = big"1e-8", _c18 = big"1.587401051968199474751705639272308260391493327899853009808285761825216505624223e+00", _c19 = big"-2.089693838818687965421440465493599184565884804532890289388807856854296681095247e-01", _c20 = big"9.423799209337346857842863377993695131855902239415866701880272755489658449522817e-02")

@inline function _math_construct(::Val{:ksdt_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple) where {_T, _P}
    _R = _P
    (; _c16, _c18, _c19, _c20, temperature_floor) = _math_constants(Val(:ksdt_xc), _R)
    (; cF3, cP3, temperature) = _q
    _q2 = _c16 * max(temperature, temperature_floor)
    _q1 = 1 / _q2
    _q3 = _q2^2
    _q4 = 1 / sqrt(_q2)
    _q5 = (-cP3) / _q2
    _q7 = _q2 / _c18
    _q6 = 1 / _q7
    _q8 = _q7^2
    _q9 = 1 / sqrt(_q7)
    _q10 = (-cF3) / _q7
    _q11 = _c19 * max(temperature, temperature_floor)
    _q12 = _c20 * max(temperature, temperature_floor)
    return MathLDA{:ksdt_xc, _T, _P}((; _q..., _q2, _q1, _q3, _q4, _q5, _q7, _q6, _q8, _q9, _q10, _q11, _q12), (;), _math_thresholds(_T))
end

@inline function _math_total(_f::MathLDA{:ksdt_xc}, _p::MathPoint, _a, _b)
    _R = _math_type(_p.n)
    (; _c10, _c11, _c12, _c13, _c15, _c8, _c9, a0, a2, a3, a4, aexch, g0, h2, h4, l0) = _math_constants(Val(:ksdt_xc), _R)
    (; _q1, _q10, _q11, _q12, _q2, _q3, _q4, _q5, _q6, _q7, _q8, _q9, bF, bFd, bP, bPd, cF1, cF2, cP1, cP2, dF, dFd, dP, dPd, eF, eFd, eP, ePd) = _f.params
    _n = _p.n
    _umf = _p.z.umf
    _upf = _p.z.upf
    _v14 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _math_rpow(_u1, Val(2), Val(3))
                local _v3 = _math_tanh(_q1 * _v2)
                local _thP_ = _math_rpow(_u1, Val(-2), Val(3))
                local thP = _q2 * _thP_
                local _v4 = _math_rpow(_u1, Val(-4), Val(3))
                local _v5 = _q3 * _v4
                local _aP_ = _v3 * _math_poly(thP, (a0, 0, a2, a3, a4)) / _math_poly(_v5, (1, h2, h4))
                local aP = aexch * _aP_
                local _v6 = fast_cbrt(_u1)
                local _v7 = _math_tanh(_q4 * _v6)
                local BP = _v7 * _math_poly(_v5, bP) / _math_poly(_v5, bPd)
                local _v8 = _math_rpow(_u1, Val(-1), Val(6))
                local EP = _v3 * _math_poly(_v5, eP) / _math_poly(_v5, ePd)
                local CP = (cP1 + cP2 * _math_exp(_q5 * _v2)) * EP
                local _v9 = fast_invcbrt(_u1)
                local DP = _v7 * _math_poly(_v5, dP) / _math_poly(_v5, dPd)
                local _fP_ = (aP + _c8 * (BP * _v8) + _c9 * (CP * _v9)) / (_v9 * (1 + _c8 * (DP * _v8) + _c9 * (EP * _v9)))
                local _v10 = _math_tanh(_q6 * _v2)
                local thF = _q7 * _thP_
                local _v11 = _q8 * _v4
                local _aF_ = _v10 * _math_poly(thF, (a0, 0, a2, a3, a4)) / _math_poly(_v11, (1, h2, h4))
                local _v12 = _math_tanh(_q9 * _v6)
                local BF = _v12 * _math_poly(_v11, bF) / _math_poly(_v11, bFd)
                local EF = _v10 * _math_poly(_v11, eF) / _math_poly(_v11, eFd)
                local CF = (cF1 + cF2 * _math_exp(_q10 * _v2)) * EF
                local DF = _v12 * _math_poly(_v11, dF) / _math_poly(_v11, dFd)
                local _fF_ = (_c10 * _aF_ + _c8 * (BF * _v8) + _c9 * (CF * _v9)) / (_v9 * (1 + _c8 * (DF * _v8) + _c9 * (EF * _v9)))
                local fF = _c11 * _fF_
                local _v13 = ((g0 - _c12 * _v9) / (1 + _c13 * _v9)) * _math_exp(_q11 * (_thP_ * (l0 + _q12 * _math_rpow(_u1, Val(-5), Val(6)))))
                local expo = 2 - _v13
                return (_fP_, fF + _c15 * _fP_, _v13, _math_pow(2, expo))
            end
        ), _n
    )
    _fP_ = _v14[1]
    _v15 = _v14[2]
    _v16 = _v14[3]
    _v17 = _v14[4]
    fP = _c11 * _fP_
    expo = 2 - _v16
    interp = (-2 + (_math_pow(_upf, expo) + _math_pow(_umf, expo))) / (-2 + _v17)
    return _n * (fP + _v15 * interp)
end

@inline function _math_total(_f::MathLDA{:ksdt_xc}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _c10, _c11, _c12, _c13, _c15, _c8, _c9, a0, a2, a3, a4, aexch, g0, h2, h4, l0) = _math_constants(Val(:ksdt_xc), _R)
    (; _q1, _q10, _q11, _q12, _q2, _q3, _q4, _q5, _q6, _q7, _q8, _q9, bF, bFd, bP, bPd, cF1, cF2, cP1, cP2, dF, dFd, dP, dPd, eF, eFd, eP, ePd) = _f.params
    _n = _p.n
    _v15 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _math_rpow(_u1, Val(2), Val(3))
                local _v3 = _math_tanh(_q1 * _v2)
                local _thP_ = _math_rpow(_u1, Val(-2), Val(3))
                local thP = _q2 * _thP_
                local _v4 = _math_rpow(_u1, Val(-4), Val(3))
                local _v5 = _q3 * _v4
                local _aP_ = _v3 * _math_poly(thP, (a0, 0, a2, a3, a4)) / _math_poly(_v5, (1, h2, h4))
                local aP = aexch * _aP_
                local _v6 = fast_cbrt(_u1)
                local _v7 = _math_tanh(_q4 * _v6)
                local BP = _v7 * _math_poly(_v5, bP) / _math_poly(_v5, bPd)
                local _v8 = _math_rpow(_u1, Val(-1), Val(6))
                local EP = _v3 * _math_poly(_v5, eP) / _math_poly(_v5, ePd)
                local CP = (cP1 + cP2 * _math_exp(_q5 * _v2)) * EP
                local _v9 = fast_invcbrt(_u1)
                local DP = _v7 * _math_poly(_v5, dP) / _math_poly(_v5, dPd)
                local _fP_ = (aP + _c8 * (BP * _v8) + _c9 * (CP * _v9)) / (_v9 * (1 + _c8 * (DP * _v8) + _c9 * (EP * _v9)))
                local fP = _c11 * _fP_
                local _v10 = _math_tanh(_q6 * _v2)
                local thF = _q7 * _thP_
                local _v11 = _q8 * _v4
                local _aF_ = _v10 * _math_poly(thF, (a0, 0, a2, a3, a4)) / _math_poly(_v11, (1, h2, h4))
                local _v12 = _math_tanh(_q9 * _v6)
                local BF = _v12 * _math_poly(_v11, bF) / _math_poly(_v11, bFd)
                local EF = _v10 * _math_poly(_v11, eF) / _math_poly(_v11, eFd)
                local CF = (cF1 + cF2 * _math_exp(_q10 * _v2)) * EF
                local DF = _v12 * _math_poly(_v11, dF) / _math_poly(_v11, dFd)
                local _fF_ = (_c10 * _aF_ + _c8 * (BF * _v8) + _c9 * (CF * _v9)) / (_v9 * (1 + _c8 * (DF * _v8) + _c9 * (EF * _v9)))
                local fF = _c11 * _fF_
                local _v13 = ((g0 - _c12 * _v9) / (1 + _c13 * _v9)) * _math_exp(_q11 * (_thP_ * (l0 + _q12 * _math_rpow(_u1, Val(-5), Val(6)))))
                local expo = 2 - _v13
                local _v14 = _math_pow(1, expo)
                local interp = (-2 + (_v14 + _v14)) / (-2 + _math_pow(2, expo))
                return _u1 * (fP + (fF + _c15 * _fP_) * interp)
            end
        ), _n
    )
    return _v15
end

_math_shape(::MathLDA{:ksdt_xc}) = _JointTotal()
kind(::MathLDA{:ksdt_xc}) = :exchange_correlation
