# Written by gen/convert.jl from math/lda/pw_erf_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pw_erf_c}) = Val(:pw_erf_c)
_math_density(::Val{:pw_erf_c}) = 1.0e-13
_math_external(::Val{:pw_erf_c}) = (:omega,)
_math_defaults(::Val{:pw_erf_c}, ::Type{Float64}) = (; b00 = 0.784949, d21 = -0.388, d22 = 0.676, d2e = 0.547, d31 = -4.95, d3e = 0.31, g01 = 0.0207, g02 = 0.08193, g03 = -0.01277, g04 = 0.001859, g0d = 0.7524, h1 = 0.02267, h2 = 0.4319, h3 = 0.04, omega = 0.5, qa = 5.84605, qc = 3.91744, qd = 3.44851)
_math_defaults(::Val{:pw_erf_c}, ::Type{Float32}) = (; b00 = 0.784949f0, d21 = -0.388f0, d22 = 0.676f0, d2e = 0.547f0, d31 = -4.95f0, d3e = 0.31f0, g01 = 0.0207f0, g02 = 0.08193f0, g03 = -0.01277f0, g04 = 0.001859f0, g0d = 0.7524f0, h1 = 0.02267f0, h2 = 0.4319f0, h3 = 0.04f0, omega = 0.5f0, qa = 5.84605f0, qc = 3.91744f0, qd = 3.44851f0)
_math_defaults(::Val{:pw_erf_c}, ::Type{BigFloat}) = (; b00 = big"0.784949", d21 = big"-0.388", d22 = big"0.676", d2e = big"0.547", d31 = big"-4.95", d3e = big"0.31", g01 = big"0.0207", g02 = big"0.08193", g03 = big"-0.01277", g04 = big"0.001859", g0d = big"0.7524", h1 = big"0.02267", h2 = big"0.4319", h3 = big"0.04", omega = big"0.5", qa = big"5.84605", qc = big"3.91744", qd = big"3.44851")
_math_constants(::Val{:pw_erf_c}, ::Type{Float64}) = (; _c1 = 0.6203504908994, _c2 = 1.6119919540164696, _r1_2 = 0.5, _c3 = 4.001015382634055, _c4 = 0.7937005259840998, _c5 = 0.6299605249474366, _c6 = 0.125, _c7 = 6.077066496460796, _c8 = 0.0077726727174137235, _c9 = 0.15749013123685915, _c10 = 3.7699111843077517, _c11 = 1.519266624115199, _c12 = 1.1874476143358619, _c13 = 0.06218138173930979, _c14 = 0.7876233178997433, _c15 = -0.6203504908994, _c16 = 0.49237251092134826, _c17 = 0.38483473155912656, _c18 = -0.8355427582103335, _c19 = -1.5707963267948966, _c20 = 3.342171032841334, _c21 = 0.3759942411946501, _c22 = 6.283185307179586, _c23 = 0.5890486225480862)
_math_constants(::Val{:pw_erf_c}, ::Type{Float32}) = (; _c1 = 0.6203505f0, _c2 = 1.611992f0, _r1_2 = 0.5f0, _c3 = 4.001015f0, _c4 = 0.7937005f0, _c5 = 0.62996054f0, _c6 = 0.125f0, _c7 = 6.0770664f0, _c8 = 0.007772673f0, _c9 = 0.15749013f0, _c10 = 3.7699113f0, _c11 = 1.5192666f0, _c12 = 1.1874477f0, _c13 = 0.062181383f0, _c14 = 0.78762335f0, _c15 = -0.6203505f0, _c16 = 0.4923725f0, _c17 = 0.38483474f0, _c18 = -0.83554274f0, _c19 = -1.5707964f0, _c20 = 3.342171f0, _c21 = 0.37599424f0, _c22 = 6.2831855f0, _c23 = 0.5890486f0)
_math_constants(::Val{:pw_erf_c}, ::Type{BigFloat}) = (; _c1 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01", _c2 = big"1.611991954016469640716966846639284938944614072323861555692292075378950965057139e+00", _r1_2 = big"5e-01", _c3 = big"4.001015382634054618214216235658633427807007770228414413755601603468759476739301e+00", _c4 = big"7.937005259840997373758528196361541301957466639499265049041428809126082528121116e-01", _c5 = big"6.299605249474365823836053036391141752851257323507539900409875560776498382569781e-01", _c6 = big"1.25e-01", _c7 = big"6.07706649646079618305088501279907381135397517586676545963471049832557667064075e+00", _c8 = big"7.772672717413723758735215928182657317870560557246001867043663416480869906316734e-03", _c9 = big"1.574901312368591455959013259097785438212814330876884975102468890194124595642445e-01", _c10 = big"3.769911184307751886155172059935403461036603279250126985169933510769379687543465e+00", _c11 = big"1.519266624115199045762721253199768452838493793966691364908677624581394167660187e+00", _c12 = big"1.187447614335861861907283471929421596773763372054237644202123557976725964680036e+00", _c13 = big"6.218138173930979006988172742546125854296448445796801493634930733184695925053387e-02", _c14 = big"7.876233178997432505280115362411661790364128683798459141582596470206836937300677e-01", _c15 = big"-6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01", _c16 = big"4.923725109213482705894866884538908451882134137926740247079838404555666377409313e-01", _c17 = big"3.848347315591265829009327763367651103887188962429795909707867343141382089439326e-01", _c18 = big"-8.355427582103335008052550949370150843356622468699794388766411921140978848692826e-01", _c19 = big"-1.570796326794896619231321691639751442098584699687552910487472296153908203143099e+00", _c20 = big"3.342171032841334003221020379748060337342648987479917755506564768456391539477131e+00", _c21 = big"3.759942411946500753623647927216567879510480110914907474944885364513440481911746e-01", _c22 = big"6.283185307179586476925286766559005768394338798750211641949889184615632812572396e+00", _c23 = big"5.890486225480862322117456343649067907869692623828323414328021110577155761786664e-01")

@inline function _math_construct(::Val{:pw_erf_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1, _c14, _c15, _c16, _c17, _c18, _c19, _c20, _c21, _c22, _c23, _c4, _r1_2) = _math_constants(Val(:pw_erf_c), _R)
    (; b00, d21, d2e, d31, d3e, g0d, h1, h2, h3, omega, qc) = _q
    _q6 = (_c1 * b00)^2 * omega^2
    _q15 = 4 * _q6
    _q24 = _c14 * omega
    _q7 = _q24 / _r1_2
    _q8 = _q7^2
    _q9 = qc * _q7
    _q1 = _c15 * g0d
    _q27 = _c1 * h1
    _q10 = _c15 * h1
    _q12 = _c16 * h2
    _q11 = _c17 * h3
    _q2 = d31 / _c17
    _q3 = _c15 * d3e
    _q16 = omega^3
    _q4 = d21 / _c1
    _q5 = _c15 * d2e
    _q18 = _c4 * (h1 + h2)
    _q17 = _c1 * h3
    _q21 = omega^4
    _q22 = (_c18 * (_c1 * b00)^8) * omega^5
    _q23 = (_c19 * (_c1 * b00)^8) * omega^6
    _q25 = _q24^2
    _q26 = qc * _q24
    _q13 = _c20 * (_c1 * b00)^6
    _q14 = _c21 * (_c1 * b00)^8
    _q19 = _c22 * (_c1 * b00)^6
    _q20 = _c23 * (_c1 * b00)^8
    return MathLDA{:pw_erf_c, _T, _P}((; _q..., _q6, _q15, _q24, _q7, _q8, _q9, _q1, _q27, _q10, _q12, _q11, _q2, _q3, _q16, _q4, _q5, _q18, _q17, _q21, _q22, _q23, _q25, _q26, _q13, _q14, _q19, _q20), (; lda_c_pw = lda_c_pw(_P)), _math_thresholds(_T, _d))
end

@inline function _pw_erf_c_polarized_part1(_n, _c1, g01, g02, g03, g04, _q1, _q2, _c2, _q3, _r1_2, d22, _q4, _q5, _q6, _upf, _umf, _q7, _q8, _c3, _q9, qa, qd, _up, _um, _c4, _q10)
    _v7 = _math_through(
        @inline(
            function (_u1)
                local _B_ = _math_rpow(_u1, Val(-2), Val(3))
                local _b0_ = fast_invcbrt(_u1)
                local _v2 = _c1 * _b0_
                local _v3 = _math_poly(_v2, (1, g01, g02, g03, g04))
                local _v4 = _q1 * _b0_
                local _g0_ = _v3 * _math_exp(_v4)
                local _v5 = _math_rpow(_u1, Val(2), Val(3))
                local _v6 = fast_cbrt(_u1)
                local D3 = (_q2 * _v5 + _c2 * _v6) * _math_exp(_q3 * _b0_)
                local g0 = _r1_2 * _g0_
                local g0m = _math_select(_math_lt(_v2, 5), _r1_2 * (_v3 * _math_expm1(_v4) + _c1 * (_b0_ * _math_poly(_v2, (g01, g02, g03, g04)))), -_r1_2 + g0)
                local D2 = (d22 + _q4 * _v6) * _math_exp(_q5 * _b0_)
                local B = _q6 * _B_
                return (_B_, _b0_, _math_rpow(_u1, Val(-1), Val(6)), _math_rpow(_u1, Val(-2), Val(1)), _g0_, _math_rpow(_u1, Val(-8), Val(3)), _v5, D3, g0m, D2, _v6, _math_ipow(1 + B, Val(4)))
            end
        ), _n
    )
    _B_ = _v7[1]
    _b0_ = _v7[2]
    _v8 = _v7[3]
    _v9 = _v7[4]
    _g0_ = _v7[5]
    _v10 = _v7[6]
    _v11 = _v7[7]
    D3 = _v7[8]
    g0m = _v7[9]
    D2 = _v7[10]
    _v12 = _v7[11]
    _v13 = _v7[12]
    _v14 = _math_rpow(_upf, Val(2), Val(3))
    _v15 = _math_rpow(_umf, Val(2), Val(3))
    _phi2_ = _v14 + _v15
    _v_ = fast_div(_v8, _phi2_)
    v = _q7 * _v_
    _Q_ = _math_log1p(_q8 * fast_div(fast_div(_b0_, _phi2_^2) * (_c3 + _q9 * _v_), _math_poly(v, (1, qa, qd))))
    _v16 = _up * _um
    _C3_ = (_v16 * _g0_) * _n
    _up_ = fast_cbrt(_upf)
    up = _c4 * _up_
    _v17 = _q10 * _b0_
    return (_B_, _b0_, _v9, _v10, _v11, D3, g0m, D2, _v12, _v13, _v14, _v15, _phi2_, _Q_, _v16, _C3_, _up_, up, _v17)
end
@inline function _pw_erf_c_polarized_part2(_q11, _B_, _c5, _v14, _q12, _b0_, _up_, _upf, up, _v17, _c6, _umf, _c4, _v15, _v11, _c7, _v16, D3, _n, _q13, _v9, _C3_, _q14, _v10, _c, _p, _q15, _c8, _phi2_, _Q_, _q16, g0m, _q17, _q18, _c9, D2, _c10, _v12, _q19, _q20)
    _v18 = _q11 * _B_
    _v19 = _c5 * _v14 + _q12 * (_b0_ * _up_) + _v18
    _curv_up_ = fast_div(_upf^3 * (up + _v17), _v19)
    curv_up = _c6 * _curv_up_
    _dn_ = fast_cbrt(_umf)
    dn = _c4 * _dn_
    _v20 = _c5 * _v15 + _q12 * (_b0_ * _dn_) + _v18
    _curv_dn_ = fast_div(_umf^3 * (dn + _v17), _v20)
    curv_dn = _c6 * _curv_dn_
    _curv_ = (curv_up + curv_dn) * _v11
    curv = _c7 * _curv_
    _C5_ = (curv + _v16 * D3) * _n
    a1 = -_q13 * (_v9 * _C3_) - _q14 * (_v10 * _C5_)
    _v21 = _component_per_particle(_c.lda_c_pw, _p) * (1 + _q15 * _B_) + _c8 * (_phi2_^3 * _Q_) - _q16 * a1
    _C2_ = (_v16 * g0m) * _n
    _v22 = _q17 * _b0_
    _drop_up_ = fast_div(_math_rpow(_upf, Val(8), Val(3)) * (_q18 * _up_ + _v22), _v19)
    drop_up = _c9 * _drop_up_
    _drop_dn_ = fast_div(_math_rpow(_umf, Val(8), Val(3)) * (_q18 * _dn_ + _v22), _v20)
    drop_dn = _c9 * _drop_dn_
    _C4_ = (_v16 * D2 - _c10 * ((drop_up + drop_dn) * _v12)) * _n
    a2 = -_q19 * (_v9 * _C2_) - _q20 * (_v10 * _C4_)
    _a3_ = _v10 * _C3_
    _a4_ = _v10 * _C2_
    return (_v21, a2, _a3_, _a4_)
end
@inline function _math_total(_f::MathLDA{:pw_erf_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1, _c10, _c2, _c3, _c4, _c5, _c6, _c7, _c8, _c9, _r1_2) = _math_constants(Val(:pw_erf_c), _R)
    (; _q1, _q10, _q11, _q12, _q13, _q14, _q15, _q16, _q17, _q18, _q19, _q2, _q20, _q21, _q22, _q23, _q3, _q4, _q5, _q6, _q7, _q8, _q9, d22, g01, g02, g03, g04, qa, qd) = _f.params
    _n = _p.n
    _um = _p.z.um
    _umf = _p.z.umf
    _up = _p.z.up
    _upf = _p.z.upf
    (_B_, _b0_, _v9, _v10, _v11, D3, g0m, D2, _v12, _v13, _v14, _v15, _phi2_, _Q_, _v16, _C3_, _up_, up, _v17) = _pw_erf_c_polarized_part1(_n, _c1, g01, g02, g03, g04, _q1, _q2, _c2, _q3, _r1_2, d22, _q4, _q5, _q6, _upf, _umf, _q7, _q8, _c3, _q9, qa, qd, _up, _um, _c4, _q10)
    (_v21, a2, _a3_, _a4_) = _pw_erf_c_polarized_part2(_q11, _B_, _c5, _v14, _q12, _b0_, _up_, _upf, up, _v17, _c6, _umf, _c4, _v15, _v11, _c7, _v16, D3, _n, _q13, _v9, _C3_, _q14, _v10, _c, _p, _q15, _c8, _phi2_, _Q_, _q16, g0m, _q17, _q18, _c9, D2, _c10, _v12, _q19, _q20)
    return _n * fast_div(_v21 - _q21 * a2 - _q22 * _a3_ - _q23 * _a4_, _v13)
end

@inline function _math_total(_f::MathLDA{:pw_erf_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1, _c11, _c12, _c13, _c2, _c3, _c4, _c5, _r1_2) = _math_constants(Val(:pw_erf_c), _R)
    (; _q1, _q11, _q12, _q13, _q14, _q15, _q16, _q17, _q18, _q19, _q2, _q20, _q21, _q22, _q23, _q24, _q25, _q26, _q27, _q3, _q4, _q5, _q6, d22, g01, g02, g03, g04, qa, qd) = _f.params
    _n = _p.n
    _v10 = _math_through(
        @inline(
            function (_u1)
                local _B_ = _math_rpow(_u1, Val(-2), Val(3))
                local _b0_ = fast_invcbrt(_u1)
                local _v_ = _math_rpow(_u1, Val(-1), Val(6))
                local v = _q24 * _v_
                local _Q_ = _math_log1p(_q25 * fast_div(_b0_ * (_c3 + _q26 * _v_), _math_poly(v, (1, qa, qd))))
                local _v2 = _math_rpow(_u1, Val(-2), Val(1))
                local _v3 = _c1 * _b0_
                local _v4 = _math_poly(_v3, (1, g01, g02, g03, g04))
                local _v5 = _q1 * _b0_
                local _g0_ = _v4 * _math_exp(_v5)
                local _C3_ = _g0_ * _u1
                local _v6 = _math_rpow(_u1, Val(-8), Val(3))
                local _v7 = _c5 + _q12 * _b0_ + _q11 * _B_
                local _curv_up_ = fast_div(_c4 - _q27 * _b0_, _v7)
                local _v8 = _math_rpow(_u1, Val(2), Val(3))
                local _curv_ = _curv_up_ * _v8
                local curv = _c11 * _curv_
                local _v9 = fast_cbrt(_u1)
                local D3 = (_q2 * _v8 + _c2 * _v9) * _math_exp(_q3 * _b0_)
                local _C5_ = (curv + D3) * _u1
                local a1 = -_q13 * (_v2 * _C3_) - _q14 * (_v6 * _C5_)
                local g0 = _r1_2 * _g0_
                local g0m = _math_select(_math_lt(_v3, 5), _r1_2 * (_v4 * _math_expm1(_v5) + _c1 * (_b0_ * _math_poly(_v3, (g01, g02, g03, g04)))), -_r1_2 + g0)
                local _C2_ = g0m * _u1
                local D2 = (d22 + _q4 * _v9) * _math_exp(_q5 * _b0_)
                local _drop_up_ = fast_div(_q18 + _q17 * _b0_, _v7)
                local _C4_ = (D2 - _c12 * (_drop_up_ * _v9)) * _u1
                local a2 = -_q19 * (_v2 * _C2_) - _q20 * (_v6 * _C4_)
                local _a3_ = _v6 * _C3_
                local _a4_ = _v6 * _C2_
                local B = _q6 * _B_
                return (_B_, _Q_, a1, a2, _a3_, _a4_, _math_ipow(1 + B, Val(4)))
            end
        ), _n
    )
    _B_ = _v10[1]
    _Q_ = _v10[2]
    a1 = _v10[3]
    a2 = _v10[4]
    _a3_ = _v10[5]
    _a4_ = _v10[6]
    _v11 = _v10[7]
    _v12 = _component_per_particle(_c.lda_c_pw, _p) * (1 + _q15 * _B_) + _c13 * _Q_ - _q16 * a1 - _q21 * a2
    return _n * fast_div(_v12 - _q22 * _a3_ - _q23 * _a4_, _v11)
end

_math_shape(::MathLDA{:pw_erf_c}) = _JointTotal()
kind(::MathLDA{:pw_erf_c}) = :correlation
