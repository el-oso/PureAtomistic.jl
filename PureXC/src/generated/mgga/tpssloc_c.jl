# Written by gen/convert.jl from math/mgga/tpssloc_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:tpssloc_c}) = Val(:tpssloc_c)
_math_density(::Val{:tpssloc_c}) = 1.0e-14
_math_external(::Val{:tpssloc_c}) = ()
_math_defaults(::Val{:tpssloc_c}, ::Type{Float64}) = (; c0 = 0.35, c1 = 0.87, c2 = 0.5, c3 = 2.26, d = 4.5)
_math_defaults(::Val{:tpssloc_c}, ::Type{Float32}) = (; c0 = 0.35f0, c1 = 0.87f0, c2 = 0.5f0, c3 = 2.26f0, d = 4.5f0)
_math_defaults(::Val{:tpssloc_c}, ::Type{BigFloat}) = (; c0 = big"0.35", c1 = big"0.87", c2 = big"0.50", c3 = big"2.26", d = big"4.5")
_math_constants(::Val{:tpssloc_c}, ::Type{Float64}) = (; b0l = 0.0375, _c2 = 0.008059959770082349, _c3 = -0.38483473155912656, _c4 = -64.32793688582964, _c5 = 3.2405036462011454, _c6 = 1.5874010519681996, _r1_2 = 0.5, phm = 0.7937005259840998, _c8 = 0.6299605249474366, _c9 = 10.50086388104292, ct = 0.0634682060977037, _c11 = 0.10074949712602935, _c12 = 32.16396844291482, al = 0.08, gam = 0.031090690869654894, _r1_8 = 0.125, _c15 = 0.0130605864926168, _c16 = -1.0e-12, _c17 = 0.015545345434827447, _c18 = -0.6108870577108572, _c19 = -0.2260523261517306, _c20 = 0.010154912975632592, _c21 = -128.6558737716593, _c22 = 4.082778756109912, _c23 = 16.669082371342398, _c24 = 0.1269364121954074, _c25 = 2.0, _c26 = 0.031090690869654894, _c27 = 0.5)
_math_constants(::Val{:tpssloc_c}, ::Type{Float32}) = (; b0l = 0.0375f0, _c2 = 0.00805996f0, _c3 = -0.38483474f0, _c4 = -64.327934f0, _c5 = 3.2405035f0, _c6 = 1.587401f0, _r1_2 = 0.5f0, phm = 0.7937005f0, _c8 = 0.62996054f0, _c9 = 10.500864f0, ct = 0.0634682f0, _c11 = 0.1007495f0, _c12 = 32.163967f0, al = 0.08f0, gam = 0.031090692f0, _r1_8 = 0.125f0, _c15 = 0.0130605865f0, _c16 = -1.0f-12, _c17 = 0.015545346f0, _c18 = -0.61088705f0, _c19 = -0.22605233f0, _c20 = 0.010154913f0, _c21 = -128.65587f0, _c22 = 4.082779f0, _c23 = 16.669083f0, _c24 = 0.1269364f0, _c25 = 2.0f0, _c26 = 0.031090692f0, _c27 = 0.5f0)
_math_constants(::Val{:tpssloc_c}, ::Type{BigFloat}) = (; b0l = big"0.0375", _c2 = big"8.059959770082348203584834233196424694723070361619307778461460376894754825285726e-03", _c3 = big"-3.848347315591265829009327763367651103887188962429795909707867343141382089439326e-01", _c4 = big"-6.432793688582964224144018074169032147673636160296624566408650120704964551030682e+01", _c5 = big"3.240503646201145559889794690525002666692728528070595232468059657632244406478557e+00", _c6 = big"1.587401051968199474751705639272308260391493327899853009808285761825216505624223e+00", _r1_2 = big"5e-01", phm = big"7.937005259840997373758528196361541301957466639499265049041428809126082528121116e-01", _c8 = big"6.299605249474365823836053036391141752851257323507539900409875560776498382569781e-01", _c9 = big"1.050086388104291915643964164193880457378852103482523878482763114901258444223464e+01", ct = big"6.346820609770370420246162509321621809282043244840840805430262659272008406501258e-02", _c11 = big"1.007494971260293525448104279149553086840383795202413472307682547111844353160712e-01", _c12 = big"3.216396844291482112072009037084516073836818080148312283204325060352482275515341e+01", al = big"0.08", gam = big"3.109069086965489503494086371273062927148224222898400746817465366592347962526694e-02", _r1_8 = big"1.25e-01", _c15 = big"1.306058649261679978388400290933499490353678002833056430868004910533935425684529e-02", _c16 = big"-9.999999999999999999999999999999999999999999999999999999999999999999999999999957e-13", _c17 = big"1.554534543482744751747043185636531463574112111449200373408732683296173981263347e-02", _c18 = big"-6.108870577108571913007393134022697649003242441708752327800527812699259336781177e-01", _c19 = big"-2.26052326151730608399806537065504654511605347927895641809266046955787724734183e-01", _c20 = big"1.015491297563259267239386001491459489485126919174534528868842025483521345040195e-02", _c21 = big"-1.286558737716592844828803614833806429534727232059324913281730024140992910206136e+02", _c22 = big"4.082778756109911932133746928773317900165644530688498349525728062259947071165101e+00", _c23 = big"1.666908237134239973910523205577726831556061650375625542238297457256206113336243e+01", _c24 = big"1.269364121954074084049232501864324361856408648968168161086052531854401681300252e-01", _c25 = big"2e+00", _c26 = big"3.109069086965489503494086371273062927148224222898400746817465366592347962526694e-02", _c27 = big"5e-01")

@inline function _math_construct(::Val{:tpssloc_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; c0) = _q
    _q1 = 1 + c0
    return MathMGGA{:tpssloc_c, _T, _P}((; _q..., _q1), (; lda_c_pw_mod = lda_c_pw_mod(_P), plain = _math_construct(Val(:tpssloc_c_plain), _P, _P, _q, _d)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:tpssloc_c}, _s::MathChannel)
    _c = _f.components
    n_s = _s.n
    _v2 = _math_through(@inline((_u1) -> _component_same(_c.lda_c_pw_mod, _u1)), n_s)
    return (; energy = nothing, lda_c_pw_mod = _component_channel_of(_s, _v2), _same_lda_c_pw_mod = _v2)
end

@inline function _tpssloc_c_polarized_part1(zeta, sigma_b, sigma_a, n_a, n_b, b0l, _c2, _c3, lda_c_pw_mod_b, lda_c_pw_mod_a, _c4, _c5, n, _z, c0, c1, c2, c3)
    sm = _math_select(_math_lt(zeta, 0), sigma_b, sigma_a)
    nm = _math_max(n_a, n_b)
    _tm2_ = sm * _math_rpow(nm, Val(-7), Val(3))
    _v1 = _math_rpow(nm, Val(-2), Val(3))
    bm = b0l - _c2 * (_tm2_ * _math_expm1(_c3 * _v1))
    em = fast_div(_math_select(_math_lt(zeta, 0), lda_c_pw_mod_b, lda_c_pw_mod_a), nm)
    Em = _math_expm1(_c4 * em)
    _ym_ = fast_div(bm * _tm2_, Em)
    ym = _c5 * _ym_
    no = _math_select(_math_lt(n_a, n_b), n_a, n_b)
    v = fast_div(no, n)
    _v4 = _math_through(
        @inline(
            function (_u2)
                local _v3 = _c3 * _math_rpow(_u2, Val(-2), Val(3))
                return (fast_invcbrt(_u2), _math_rpow(_u2, Val(-7), Val(3)), _math_expm1(_v3), _math_exp(_v3), _math_rpow(_u2, Val(-8), Val(3)))
            end
        ), n
    )
    _v5 = _v4[1]
    _v6 = _v4[2]
    _v7 = _v4[3]
    _v8 = _v4[4]
    _v9 = _v4[5]
    cr = fast_cbrt(nm) * _v5
    _dcr_ = fast_div(v, 1 + cr + cr^2)
    dcr = -_dcr_
    _v10 = 2 + dcr
    _v12 = _math_through(
        @inline(
            function (_u11)
                local _u11_zeta = _u11.zeta
                local _u11_upf = _u11.upf
                local _u11_umf = _u11.umf
                local _u11_um = _u11.um
                local _u11_up = _u11.up
                return (_math_rpow(_math_select(_math_lt(_u11_zeta, 0), _u11_upf, _u11_umf), Val(2), Val(3)), _math_poly(_u11_zeta^2, (c0, c1, c2, c3)), _u11_um^2, _u11_up^2, _u11_up * _u11_um, _math_rpow(_u11_upf, Val(-4), Val(3)) + _math_rpow(_u11_umf, Val(-4), Val(3)))
            end
        ), _z
    )
    _v13 = _v12[1]
    _v14 = _v12[2]
    return (nm, _tm2_, _v1, bm, em, Em, _ym_, ym, no, v, _v6, _v7, _v8, _v9, cr, _dcr_, dcr, _v10, _v12, _v13, _v14)
end
@inline function _tpssloc_c_polarized_part2(_v12, _c6, _dcr_, _v10, _v13, _r1_2, phm, _c8, Em, _c9, _ym_, ym, zeta, sigma_a, sigma_b, dcr, cr, v, ct, sigma_ab, _v6, _c11, _tm2_, _v7, _v8, _c3, _v1, _c, _p, _same_lda_c_pw_mod_a, _same_lda_c_pw_mod_b, _c12, em, al, bm)
    _v15 = _v12[3]
    _v16 = _v12[4]
    _v17 = _v12[5]
    _v18 = _v12[6]
    _dph_ = -_c6 * (_dcr_ * _v10) + _v13
    dph = _r1_2 * _dph_
    ph = phm + dph
    _v19 = ph^2
    _dp3_ = _dph_ * (_c8 + _v19 + phm * ph)
    dp3 = _r1_2 * _dp3_
    _v20 = 1 + Em
    _v21 = _c9 * _ym_^2
    Dm = 1 + ym + _v21
    Xm = _math_select(_math_lt(1, ym), -fast_div(Em, _v20 * Dm), fast_div(Em * (ym + _v21), Dm))
    lm = _math_log1p(Xm)
    so = _math_select(_math_lt(zeta, 0), sigma_a, sigma_b)
    _v22 = _c8 * (dcr - (cr * v) * (2 - v)) - _r1_2 * (_dph_ * (phm + ph))
    dt2 = fast_div(ct * ((2 * sigma_ab + so) * _v6) + _c11 * (_tm2_ * _v22), _v19)
    _db_ = dt2 * _v7 - _c11 * ((_tm2_ * _v8) * _math_expm1(_c3 * ((_v1 * _dcr_) * _v10)))
    dl = _component_major_difference(_c.lda_c_pw_mod, _p, _same_lda_c_pw_mod_a, _same_lda_c_pw_mod_b)
    dE = _v20 * _math_expm1(_c12 * fast_div(em * _dp3_ - dl, ph^3))
    tm2 = _c11 * _tm2_
    Ee = Em + dE
    _v23 = fast_div((-al * (_db_ * Em) - bm * dE) * (tm2 + dt2), Ee) + bm * dt2
    return (_v15, _v16, _v17, _v18, _dp3_, dp3, _v20, Dm, Xm, lm, so, dl, dE, Ee, _v23)
end
@inline function _tpssloc_c_polarized_part3(_v23, Em, _c12, ym, Dm, _v20, dE, Ee, Xm, lm, _c, _p, gam, _r1_2, dp3, _r1_8, sigma, n, tau, _v15, sigma_a, _v16, sigma_b, _v17, sigma_ab, _v9, _v14, _c15, _v18, dl, _dp3_, no, _c3, so, b0l, _c2, zeta, lda_c_pw_mod_a, lda_c_pw_mod_b, _c4, _c16, _c5)
    _dy_ = fast_div(_v23, Em)
    dy = _c12 * _dy_
    yy = ym + dy
    _v24 = yy^2
    Dy = 1 + yy + _v24
    _dD_ = fast_div(_dy_ * (1 + yy + ym), Dy * Dm)
    dX = _math_select(_math_lt(1, ym), _c12 * (fast_div(Em, _v20) * _dD_) - fast_div(dE, ((1 + Ee) * _v20) * Dy), _c12 * (Em * _dD_) + fast_div(dE * (yy + _v24), Dy))
    ld = _math_log1p(fast_div(dX, 1 + Xm))
    _v25 = lm + ld
    P = _math_select(_math_lt(1, ym), 0, _component_per_particle(_c.lda_c_pw_mod, _p)) + gam * ((_r1_2 + dp3) * _v25)
    z = _math_min(_r1_8 * fast_div(fast_div(sigma, n), tau), 1)
    _v26 = z^2
    _xi2_ = (_v15 * sigma_a + _v16 * sigma_b - 2 * (_v17 * sigma_ab)) * _v9
    C = fast_div(_v14, _math_ipow(1 + _c15 * (_xi2_ * _v18), Val(4)))
    dP = _math_select(_math_lt(1, ym), 0, dl) + gam * (_r1_2 * (_dp3_ * _v25) + _r1_2 * ld)
    _v28 = _math_through(@inline((_u27) -> (_math_rpow(_u27, Val(-7), Val(3)), _math_expm1(_c3 * _math_rpow(_u27, Val(-2), Val(3))))), no)
    _v29 = _v28[1]
    _v30 = _v28[2]
    _to2_ = so * _v29
    bo = b0l - _c2 * (_to2_ * _v30)
    eo = fast_div(_math_select(_math_lt(zeta, 0), lda_c_pw_mod_a, lda_c_pw_mod_b), no)
    Eo = _math_expm1(_c4 * _math_min(eo, _c16))
    _yo_ = fast_div(bo * _to2_, Eo)
    yo = _c5 * _yo_
    return (P, z, _v26, C, dP, eo, Eo, _yo_, yo)
end
@inline function _tpssloc_c_polarized_part4(_c9, _yo_, yo, Eo, eo, _c17, C, _v26, nm, dP, no, P, n)
    _v31 = _c9 * _yo_^2
    Do = 1 + yo + _v31
    Xo = _math_select(_math_lt(1, yo), -fast_div(Eo, (1 + Eo) * Do), fast_div(Eo * (yo + _v31), Do))
    Po = _math_select(_math_lt(1, yo), 0, eo) + _c17 * _math_log1p(Xo)
    _v32 = ((1 + C) * _v26) * (nm * _math_min(dP, 0) + no * _math_min(P - Po, 0))
    e_pkzb = P * (1 - _v26) + fast_div(_v32, n)
    return e_pkzb
end
@inline function _math_total(_f::MathMGGA{:tpssloc_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c11, _c12, _c15, _c16, _c17, _c2, _c3, _c4, _c5, _c6, _c8, _c9, _r1_2, _r1_8, al, b0l, ct, gam, phm) = _math_constants(Val(:tpssloc_c), _R)
    (; c0, c1, c2, c3, d) = _f.params
    _same_lda_c_pw_mod_a = _a._same_lda_c_pw_mod
    _same_lda_c_pw_mod_b = _b._same_lda_c_pw_mod
    _z = _p.z
    lda_c_pw_mod_a = _a.lda_c_pw_mod
    lda_c_pw_mod_b = _b.lda_c_pw_mod
    n = _p.n
    n_a = _p.a.n
    n_b = _p.b.n
    sigma = _p.sigma
    sigma_a = _p.a.sigma
    sigma_ab = _p.sigma_ab
    sigma_b = _p.b.sigma
    tau = _p.tau
    zeta = _p.z.zeta
    (nm, _tm2_, _v1, bm, em, Em, _ym_, ym, no, v, _v6, _v7, _v8, _v9, cr, _dcr_, dcr, _v10, _v12, _v13, _v14) = _tpssloc_c_polarized_part1(zeta, sigma_b, sigma_a, n_a, n_b, b0l, _c2, _c3, lda_c_pw_mod_b, lda_c_pw_mod_a, _c4, _c5, n, _z, c0, c1, c2, c3)
    (_v15, _v16, _v17, _v18, _dp3_, dp3, _v20, Dm, Xm, lm, so, dl, dE, Ee, _v23) = _tpssloc_c_polarized_part2(_v12, _c6, _dcr_, _v10, _v13, _r1_2, phm, _c8, Em, _c9, _ym_, ym, zeta, sigma_a, sigma_b, dcr, cr, v, ct, sigma_ab, _v6, _c11, _tm2_, _v7, _v8, _c3, _v1, _c, _p, _same_lda_c_pw_mod_a, _same_lda_c_pw_mod_b, _c12, em, al, bm)
    (P, z, _v26, C, dP, eo, Eo, _yo_, yo) = _tpssloc_c_polarized_part3(_v23, Em, _c12, ym, Dm, _v20, dE, Ee, Xm, lm, _c, _p, gam, _r1_2, dp3, _r1_8, sigma, n, tau, _v15, sigma_a, _v16, sigma_b, _v17, sigma_ab, _v9, _v14, _c15, _v18, dl, _dp3_, no, _c3, so, b0l, _c2, zeta, lda_c_pw_mod_a, lda_c_pw_mod_b, _c4, _c16, _c5)
    e_pkzb = _tpssloc_c_polarized_part4(_c9, _yo_, yo, Eo, eo, _c17, C, _v26, nm, dP, no, P, n)
    return n * (e_pkzb * (1 + d * (e_pkzb * z^3)))
end

@inline function _tpssloc_c_restricted_part1(n, _c18, _c19, _c3, sigma, b0l, _c20, lda_c_pw_mod_a, _c21, _c22, _c23, ct, _c24, _c, _p, _same_lda_c_pw_mod_a, _c12, _c25, al)
    _v4 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _math_rpow(_u1, Val(-2), Val(3))
                local _v3 = _c3 * _v2
                return (_math_rpow(_u1, Val(-7), Val(3)), _math_expm1(_c18 * _v2), _math_expm1(_v3), _math_exp(_v3), _math_expm1(_c19 * _v2))
            end
        ), n
    )
    _v5 = _v4[1]
    _v6 = _v4[2]
    _v7 = _v4[3]
    _v8 = _v4[4]
    _v9 = _v4[5]
    _tm2_ = sigma * _v5
    bm = b0l - _c20 * (_tm2_ * _v6)
    _v10 = bm * _tm2_
    _em_ = fast_div(lda_c_pw_mod_a, n)
    Em = _math_expm1(_c21 * _em_)
    _ym_ = fast_div(_v10, Em)
    ym = _c22 * _ym_
    _v11 = 1 + Em
    _v12 = _c23 * _ym_^2
    Dm = 1 + ym + _v12
    Xm = _math_select(_math_lt(1, ym), -fast_div(Em, _v11 * Dm), fast_div(Em * (ym + _v12), Dm))
    lm = _math_log1p(Xm)
    _db_ = -ct * (_tm2_ * _v7) - _c24 * ((_tm2_ * _v8) * _v9)
    dl = _component_major_difference(_c.lda_c_pw_mod, _p, _same_lda_c_pw_mod_a, _same_lda_c_pw_mod_a)
    dE = _v11 * _math_expm1(_c12 * (_c25 * _em_ - dl))
    Ee = Em + dE
    _v13 = ct * fast_div((-al * (_db_ * Em) - bm * dE) * _tm2_, Ee) - ct * _v10
    _dy_ = fast_div(_v13, Em)
    return (_v10, _em_, Em, ym, _v11, Dm, Xm, lm, dl, dE, Ee, _dy_)
end
@inline function _tpssloc_c_restricted_part2(_c12, _dy_, ym, Dm, Em, _v11, dE, Ee, Xm, lm, _c, _p, _c26, _r1_8, sigma, n, tau, dl, gam, _c27, _r1_2, _em_, _c4, _c16, _v10, _c22, _c23, _c17, _q1)
    dy = _c12 * _dy_
    yy = ym + dy
    _v14 = yy^2
    Dy = 1 + yy + _v14
    _dD_ = fast_div(_dy_ * (1 + yy + ym), Dy * Dm)
    dX = _math_select(_math_lt(1, ym), _c12 * (fast_div(Em, _v11) * _dD_) - fast_div(dE, ((1 + Ee) * _v11) * Dy), _c12 * (Em * _dD_) + fast_div(dE * (yy + _v14), Dy))
    ld = _math_log1p(fast_div(dX, 1 + Xm))
    _v15 = lm + ld
    P = _math_select(_math_lt(1, ym), 0, _component_per_particle(_c.lda_c_pw_mod, _p)) + _c26 * _v15
    z = _math_min(_r1_8 * fast_div(fast_div(sigma, n), tau), 1)
    _v16 = z^2
    dP = _math_select(_math_lt(1, ym), 0, dl) + gam * (_c27 * _v15 + _r1_2 * ld)
    em = 2 * _em_
    Eo = _math_expm1(_c4 * _math_min(em, _c16))
    _yo_ = fast_div(_v10, Eo)
    yo = _c22 * _yo_
    _v17 = _c23 * _yo_^2
    Do = 1 + yo + _v17
    Xo = _math_select(_math_lt(1, yo), -fast_div(Eo, (1 + Eo) * Do), fast_div(Eo * (yo + _v17), Do))
    Po = _math_select(_math_lt(1, yo), 0, em) + _c17 * _math_log1p(Xo)
    _v18 = _v16 * (_r1_2 * (n * _math_min(dP, 0)) + _r1_2 * (n * _math_min(P - Po, 0)))
    e_pkzb = P * (1 - _v16) + _q1 * fast_div(_v18, n)
    return (z, e_pkzb)
end
@inline function _math_total(_f::MathMGGA{:tpssloc_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c12, _c16, _c17, _c18, _c19, _c20, _c21, _c22, _c23, _c24, _c25, _c26, _c27, _c3, _c4, _r1_2, _r1_8, al, b0l, ct, gam) = _math_constants(Val(:tpssloc_c), _R)
    (; _q1, d) = _f.params
    _same_lda_c_pw_mod_a = _a._same_lda_c_pw_mod
    lda_c_pw_mod_a = _a.lda_c_pw_mod
    n = _p.n
    sigma = _p.sigma
    tau = _p.tau
    (_v10, _em_, Em, ym, _v11, Dm, Xm, lm, dl, dE, Ee, _dy_) = _tpssloc_c_restricted_part1(n, _c18, _c19, _c3, sigma, b0l, _c20, lda_c_pw_mod_a, _c21, _c22, _c23, ct, _c24, _c, _p, _same_lda_c_pw_mod_a, _c12, _c25, al)
    (z, e_pkzb) = _tpssloc_c_restricted_part2(_c12, _dy_, ym, Dm, Em, _v11, dE, Ee, Xm, lm, _c, _p, _c26, _r1_8, sigma, n, tau, dl, gam, _c27, _r1_2, _em_, _c4, _c16, _v10, _c22, _c23, _c17, _q1)
    return n * (e_pkzb * (1 + d * (e_pkzb * z^3)))
end

_math_shape(::MathMGGA{:tpssloc_c}) = _ChannelsAndTotal()
kind(::MathMGGA{:tpssloc_c}) = :correlation

# The formula without the hints, at restricted points (`_math_plain_form`).
_math_constants(::Val{:tpssloc_c_plain}, ::Type{Float64}) = (; _r1_8 = 0.125, _r1_2 = 0.5)
_math_constants(::Val{:tpssloc_c_plain}, ::Type{Float32}) = (; _r1_8 = 0.125f0, _r1_2 = 0.5f0)
_math_constants(::Val{:tpssloc_c_plain}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01", _r1_2 = big"5e-01")

@inline function _math_construct(::Val{:tpssloc_c_plain}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; c0) = _q
    _q1 = 2 * (1 + c0)
    return MathMGGA{:tpssloc_c_plain, _T, _P}((; _q..., _q1), (; pbeloc_c = _math_build(Val(:pbeloc_c), _P, _P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:tpssloc_c_plain}, _s::MathChannel)
    _c = _f.components
    return (; energy = nothing, pbeloc_c = _component_alone(_c.pbeloc_c, _s))
end

@inline function _math_total(_f::MathMGGA{:tpssloc_c_plain}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _r1_2, _r1_8) = _math_constants(Val(:tpssloc_c_plain), _R)
    (; _q1, c0, d) = _f.params
    n = _p.n
    pbeloc_c_a = _a.pbeloc_c
    sigma = _p.sigma
    tau = _p.tau
    _v1 = _component_per_particle(_c.pbeloc_c, _p)
    z = _math_min(_r1_8 * fast_div(fast_div(sigma, n), tau), 1)
    _v2 = z^2
    e_a = _math_max(pbeloc_c_a, _r1_2 * (n * _v1))
    e_pkzb = _v1 * (1 + c0 * _v2) - _q1 * fast_div(_v2 * e_a, n)
    return n * (e_pkzb * (1 + d * (e_pkzb * z^3)))
end

_math_shape(::MathMGGA{:tpssloc_c_plain}) = _ChannelsAndTotal()
@inline _math_form(f::MathMGGA{:tpssloc_c}, p::_MathRestricted) = _math_plain_form(f, p)
