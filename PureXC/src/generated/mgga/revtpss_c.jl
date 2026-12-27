# Written by gen/convert.jl from math/mgga/revtpss_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:revtpss_c}) = Val(:revtpss_c)
_math_density(::Val{:revtpss_c}) = 1.0e-13
_math_external(::Val{:revtpss_c}) = ()
_math_defaults(::Val{:revtpss_c}, ::Type{Float64}) = (; c0 = 0.59, c1 = 0.9269, c2 = 0.6225, c3 = 2.154, d = 2.8)
_math_defaults(::Val{:revtpss_c}, ::Type{Float32}) = (; c0 = 0.59f0, c1 = 0.9269f0, c2 = 0.6225f0, c3 = 2.154f0, d = 2.8f0)
_math_defaults(::Val{:revtpss_c}, ::Type{BigFloat}) = (; c0 = big"0.59", c1 = big"0.9269", c2 = big"0.6225", c3 = big"2.1540", d = big"2.8")
_math_constants(::Val{:revtpss_c}, ::Type{Float64}) = (; _c1 = 0.11029831728191332, _c2 = 0.06203504908994, _c3 = -64.32793688582964, _c4 = 0.2162211495206379, _c5 = 1.5874010519681996, _r1_2 = 0.5, phm = 0.7937005259840998, _c7 = 0.6299605249474366, _c8 = 0.04675158550002605, _c9 = 32.16396844291482, _c10 = 0.10074949712602935, ct = 0.0634682060977037, _c12 = 0.003220344880748686, b0r = 0.06672455060314922, gam = 0.031090690869654894, _r1_8 = 0.125, _c15 = 0.0130605864926168, _c16 = -1.0e-12, _c17 = 0.015545345434827447, _c18 = 0.13896717171146605, _c19 = 0.07815926417967721, _c20 = -128.6558737716593, _c21 = 0.27242157771351844, _c22 = 0.07421351600392256, _c23 = 2.0, _c24 = 0.0008370354224277786, _c25 = 0.004234887529457334, _c26 = 0.031090690869654894, _c27 = 0.5)
_math_constants(::Val{:revtpss_c}, ::Type{Float32}) = (; _c1 = 0.11029832f0, _c2 = 0.06203505f0, _c3 = -64.327934f0, _c4 = 0.21622115f0, _c5 = 1.587401f0, _r1_2 = 0.5f0, phm = 0.7937005f0, _c7 = 0.62996054f0, _c8 = 0.046751585f0, _c9 = 32.163967f0, _c10 = 0.1007495f0, ct = 0.0634682f0, _c12 = 0.003220345f0, b0r = 0.06672455f0, gam = 0.031090692f0, _r1_8 = 0.125f0, _c15 = 0.0130605865f0, _c16 = -1.0f-12, _c17 = 0.015545346f0, _c18 = 0.13896717f0, _c19 = 0.078159265f0, _c20 = -128.65587f0, _c21 = 0.27242157f0, _c22 = 0.07421352f0, _c23 = 2.0f0, _c24 = 0.0008370354f0, _c25 = 0.0042348877f0, _c26 = 0.031090692f0, _c27 = 0.5f0)
_math_constants(::Val{:revtpss_c}, ::Type{BigFloat}) = (; _c1 = big"1.102983172819133229635716111820949581549697863930710880535945350265575198974737e-01", _c2 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600353e-02", _c3 = big"-6.432793688582964224144018074169032147673636160296624566408650120704964551030682e+01", _c4 = big"2.16221149520637893581521507871663020234169048221312026496104289427494430926654e-01", _c5 = big"1.587401051968199474751705639272308260391493327899853009808285761825216505624223e+00", _r1_2 = big"5e-01", phm = big"7.937005259840997373758528196361541301957466639499265049041428809126082528121116e-01", _c7 = big"6.299605249474365823836053036391141752851257323507539900409875560776498382569781e-01", _c8 = big"4.675158550002604839733642743345076007482292397209790106181818578124609391525193e-02", _c9 = big"3.216396844291482112072009037084516073836818080148312283204325060352482275515341e+01", _c10 = big"1.007494971260293525448104279149553086840383795202413472307682547111844353160712e-01", ct = big"6.346820609770370420246162509321621809282043244840840805430262659272008406501258e-02", _c12 = big"3.220344880748686040171975756774771403022050665348753512001452793155506826257005e-03", b0r = big"0.066724550603149220", gam = big"3.109069086965489503494086371273062927148224222898400746817465366592347962526694e-02", _r1_8 = big"1.25e-01", _c15 = big"1.306058649261679978388400290933499490353678002833056430868004910533935425684529e-02", _c16 = big"-9.999999999999999999999999999999999999999999999999999999999999999999999999999957e-13", _c17 = big"1.554534543482744751747043185636531463574112111449200373408732683296173981263347e-02", _c18 = big"1.389671717114660668499026274249538236556095535665268894337350192732518627268662e-01", _c19 = big"7.815926417967720295270114028400102567807061505428958910783746865762197003760814e-02", _c20 = big"-1.286558737716592844828803614833806429534727232059324913281730024140992910206136e+02", _c21 = big"2.724215777135184463915184197714440846625198050670976120298807608643972020315076e-01", _c22 = big"7.421351600392257027824338801833569928684990612913847441869518475793030668199865e-02", _c23 = big"2e+00", _c24 = big"8.370354224277785960106181963193277651758552713281381287428027642454741837097769e-04", _c25 = big"4.23488752945733469887159380743901145985109081995998067495993988261162775855047e-03", _c26 = big"3.109069086965489503494086371273062927148224222898400746817465366592347962526694e-02", _c27 = big"5e-01")

@inline function _math_construct(::Val{:revtpss_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; c0) = _q
    _q1 = 1 + c0
    return MathMGGA{:revtpss_c, _T, _P}((; _q..., _q1), (; lda_c_pw_mod = lda_c_pw_mod(_P), plain = _math_construct(Val(:revtpss_c_plain), _P, _P, _q, _d)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:revtpss_c}, _s::MathChannel)
    _c = _f.components
    n_s = _s.n
    _v2 = _math_through(@inline((_u1) -> _component_same(_c.lda_c_pw_mod, _u1)), n_s)
    return (; energy = nothing, lda_c_pw_mod = _component_channel_of(_s, _v2), _same_lda_c_pw_mod = _v2)
end

@inline function _revtpss_c_polarized_part1(n_a, n_b, _c1, _c2, zeta, sigma_b, sigma_a, lda_c_pw_mod_b, lda_c_pw_mod_a, _c3, _c4, n, _z, c0, c1, c2, c3, _c5)
    nm = _math_max(n_a, n_b)
    _rm_ = fast_invcbrt(nm)
    _v1 = 1 + _c1 * _rm_
    _bm_ = fast_div(1 + _c2 * _rm_, _v1)
    sm = _math_select(_math_lt(zeta, 0), sigma_b, sigma_a)
    _tm2_ = sm * _math_rpow(nm, Val(-7), Val(3))
    em = fast_div(_math_select(_math_lt(zeta, 0), lda_c_pw_mod_b, lda_c_pw_mod_a), nm)
    Em = _math_expm1(_c3 * em)
    _ym_ = fast_div(_bm_ * _tm2_, Em)
    ym = _c4 * _ym_
    no = _math_select(_math_lt(n_a, n_b), n_a, n_b)
    v = fast_div(no, n)
    _v2 = fast_invcbrt(n)
    cr = fast_cbrt(nm) * _v2
    _dcr_ = fast_div(v, 1 + cr + cr^2)
    dcr = -_dcr_
    _v4 = _math_through(
        @inline(
            function (_u3)
                local _u3_zeta = _u3.zeta
                local _u3_upf = _u3.upf
                local _u3_umf = _u3.umf
                local _u3_um = _u3.um
                local _u3_up = _u3.up
                return (_math_rpow(_math_select(_math_lt(_u3_zeta, 0), _u3_upf, _u3_umf), Val(2), Val(3)), _math_poly(_u3_zeta^2, (c0, c1, c2, c3)), _u3_um^2, _u3_up^2, _u3_up * _u3_um, _math_rpow(_u3_upf, Val(-4), Val(3)) + _math_rpow(_u3_umf, Val(-4), Val(3)))
            end
        ), _z
    )
    _v5 = _v4[1]
    _v6 = _v4[2]
    _v7 = _v4[3]
    _v8 = _v4[4]
    _v9 = _v4[5]
    _v10 = _v4[6]
    _dph_ = -_c5 * (_dcr_ * (2 + dcr)) + _v5
    return (nm, _rm_, _v1, _bm_, _tm2_, em, Em, _ym_, ym, no, v, _v2, cr, _dcr_, dcr, _v6, _v7, _v8, _v9, _v10, _dph_)
end
@inline function _revtpss_c_polarized_part2(_r1_2, _dph_, phm, _c7, Em, _c8, _ym_, ym, _rm_, _dcr_, _c1, _v2, _v1, _c, _p, _same_lda_c_pw_mod_a, _same_lda_c_pw_mod_b, _c9, em, _c10, _tm2_, zeta, sigma_a, sigma_b, dcr, cr, v, ct, sigma_ab, n, _c12, b0r, _bm_)
    dph = _r1_2 * _dph_
    ph = phm + dph
    _v11 = ph^2
    _dp3_ = _dph_ * (_c7 + _v11 + phm * ph)
    dp3 = _r1_2 * _dp3_
    _v12 = 1 + Em
    _v13 = _c8 * _ym_^2
    Dm = 1 + ym + _v13
    Xm = _math_select(_math_lt(1, ym), -fast_div(Em, _v12 * Dm), fast_div(Em * (ym + _v13), Dm))
    lm = _math_log1p(Xm)
    _db_ = fast_div(_rm_ * _dcr_, (1 + _c1 * _v2) * _v1)
    dl = _component_major_difference(_c.lda_c_pw_mod, _p, _same_lda_c_pw_mod_a, _same_lda_c_pw_mod_b)
    dE = _v12 * _math_expm1(_c9 * fast_div(em * _dp3_ - dl, ph^3))
    tm2 = _c10 * _tm2_
    so = _math_select(_math_lt(zeta, 0), sigma_a, sigma_b)
    _v14 = _c7 * (dcr - (cr * v) * (2 - v)) - _r1_2 * (_dph_ * (phm + ph))
    dt2 = fast_div(ct * ((2 * sigma_ab + so) * _math_rpow(n, Val(-7), Val(3))) + _c10 * (_tm2_ * _v14), _v11)
    Ee = Em + dE
    _v15 = fast_div((_c12 * (_db_ * Em) - b0r * (_bm_ * dE)) * (tm2 + dt2), Ee) + b0r * (_bm_ * dt2)
    _dy_ = fast_div(_v15, Em)
    dy = _c9 * _dy_
    yy = ym + dy
    _v16 = yy^2
    Dy = 1 + yy + _v16
    return (_dp3_, dp3, _v12, Dm, Xm, lm, dl, dE, so, Ee, _dy_, yy, _v16, Dy)
end
@inline function _revtpss_c_polarized_part3(_dy_, yy, ym, Dy, Dm, _c9, Em, _v12, dE, Ee, _v16, Xm, lm, _c, _p, gam, _r1_2, dp3, _r1_8, sigma, n, tau, _v7, sigma_a, _v8, sigma_b, _v9, sigma_ab, _v6, _c15, _v10, dl, _dp3_, no, _c2, _c1, so, zeta, lda_c_pw_mod_a, lda_c_pw_mod_b, _c3, _c16, _c4, _c8, _c17, nm)
    _dD_ = fast_div(_dy_ * (1 + yy + ym), Dy * Dm)
    dX = _math_select(_math_lt(1, ym), _c9 * (fast_div(Em, _v12) * _dD_) - fast_div(dE, ((1 + Ee) * _v12) * Dy), _c9 * (Em * _dD_) + fast_div(dE * (yy + _v16), Dy))
    ld = _math_log1p(fast_div(dX, 1 + Xm))
    _v17 = lm + ld
    P = _math_select(_math_lt(1, ym), 0, _component_per_particle(_c.lda_c_pw_mod, _p)) + gam * ((_r1_2 + dp3) * _v17)
    z = _math_min(_r1_8 * fast_div(fast_div(sigma, n), tau), 1)
    _v18 = z^2
    _xi2_ = (_v7 * sigma_a + _v8 * sigma_b - 2 * (_v9 * sigma_ab)) * _math_rpow(n, Val(-8), Val(3))
    C = fast_div(_v6, _math_ipow(1 + _c15 * (_xi2_ * _v10), Val(4)))
    dP = _math_select(_math_lt(1, ym), 0, dl) + gam * (_r1_2 * (_dp3_ * _v17) + _r1_2 * ld)
    _v20 = _math_through(
        @inline(
            function (_u19)
                local _ro_ = fast_invcbrt(_u19)
                local _bo_ = fast_div(1 + _c2 * _ro_, 1 + _c1 * _ro_)
                return (_bo_, _math_rpow(_u19, Val(-7), Val(3)))
            end
        ), no
    )
    _bo_ = _v20[1]
    _v21 = _v20[2]
    _to2_ = so * _v21
    eo = fast_div(_math_select(_math_lt(zeta, 0), lda_c_pw_mod_a, lda_c_pw_mod_b), no)
    Eo = _math_expm1(_c3 * _math_min(eo, _c16))
    _yo_ = fast_div(_bo_ * _to2_, Eo)
    yo = _c4 * _yo_
    _v22 = _c8 * _yo_^2
    Do = 1 + yo + _v22
    Xo = _math_select(_math_lt(1, yo), -fast_div(Eo, (1 + Eo) * Do), fast_div(Eo * (yo + _v22), Do))
    Po = _math_select(_math_lt(1, yo), 0, eo) + _c17 * _math_log1p(Xo)
    _v23 = ((1 + C) * _v18) * (nm * _math_min(dP, 0) + no * _math_min(P - Po, 0))
    e_pkzb = P * (1 - _v18) + fast_div(_v23, n)
    return (z, e_pkzb)
end
@inline function _math_total(_f::MathMGGA{:revtpss_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1, _c10, _c12, _c15, _c16, _c17, _c2, _c3, _c4, _c5, _c7, _c8, _c9, _r1_2, _r1_8, b0r, ct, gam, phm) = _math_constants(Val(:revtpss_c), _R)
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
    (nm, _rm_, _v1, _bm_, _tm2_, em, Em, _ym_, ym, no, v, _v2, cr, _dcr_, dcr, _v6, _v7, _v8, _v9, _v10, _dph_) = _revtpss_c_polarized_part1(n_a, n_b, _c1, _c2, zeta, sigma_b, sigma_a, lda_c_pw_mod_b, lda_c_pw_mod_a, _c3, _c4, n, _z, c0, c1, c2, c3, _c5)
    (_dp3_, dp3, _v12, Dm, Xm, lm, dl, dE, so, Ee, _dy_, yy, _v16, Dy) = _revtpss_c_polarized_part2(_r1_2, _dph_, phm, _c7, Em, _c8, _ym_, ym, _rm_, _dcr_, _c1, _v2, _v1, _c, _p, _same_lda_c_pw_mod_a, _same_lda_c_pw_mod_b, _c9, em, _c10, _tm2_, zeta, sigma_a, sigma_b, dcr, cr, v, ct, sigma_ab, n, _c12, b0r, _bm_)
    (z, e_pkzb) = _revtpss_c_polarized_part3(_dy_, yy, ym, Dy, Dm, _c9, Em, _v12, dE, Ee, _v16, Xm, lm, _c, _p, gam, _r1_2, dp3, _r1_8, sigma, n, tau, _v7, sigma_a, _v8, sigma_b, _v9, sigma_ab, _v6, _c15, _v10, dl, _dp3_, no, _c2, _c1, so, zeta, lda_c_pw_mod_a, lda_c_pw_mod_b, _c3, _c16, _c4, _c8, _c17, nm)
    return n * (e_pkzb * (1 + d * (e_pkzb * z^3)))
end

@inline function _revtpss_c_restricted_part1(n, _c18, _c19, _c1, sigma, lda_c_pw_mod_a, _c20, _c21, _c22, _c, _p, _same_lda_c_pw_mod_a, _c9, _c23, ct, _c24, b0r, _c25)
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _rm_ = fast_invcbrt(_u1)
                local _v2 = 1 + _c18 * _rm_
                local _bm_ = fast_div(1 + _c19 * _rm_, _v2)
                local _db_ = fast_div(_rm_, (1 + _c1 * _rm_) * _v2)
                return (_bm_, _math_rpow(_u1, Val(-7), Val(3)), _db_)
            end
        ), n
    )
    _bm_ = _v3[1]
    _v4 = _v3[2]
    _db_ = _v3[3]
    _tm2_ = sigma * _v4
    _v5 = _bm_ * _tm2_
    _em_ = fast_div(lda_c_pw_mod_a, n)
    Em = _math_expm1(_c20 * _em_)
    _ym_ = fast_div(_v5, Em)
    ym = _c21 * _ym_
    _v6 = 1 + Em
    _v7 = _c22 * _ym_^2
    Dm = 1 + ym + _v7
    Xm = _math_select(_math_lt(1, ym), -fast_div(Em, _v6 * Dm), fast_div(Em * (ym + _v7), Dm))
    lm = _math_log1p(Xm)
    dl = _component_major_difference(_c.lda_c_pw_mod, _p, _same_lda_c_pw_mod_a, _same_lda_c_pw_mod_a)
    dE = _v6 * _math_expm1(_c9 * (_c23 * _em_ - dl))
    Ee = Em + dE
    _v8 = ct * fast_div((_c24 * (_db_ * Em) - b0r * (_bm_ * dE)) * _tm2_, Ee) - _c25 * _v5
    _dy_ = fast_div(_v8, Em)
    dy = _c9 * _dy_
    yy = ym + dy
    _v9 = yy^2
    Dy = 1 + yy + _v9
    return (_v5, _em_, Em, ym, _v6, Dm, Xm, lm, dl, dE, Ee, _dy_, yy, _v9, Dy)
end
@inline function _revtpss_c_restricted_part2(_dy_, yy, ym, Dy, Dm, _c9, Em, _v6, dE, Ee, _v9, Xm, lm, _c, _p, _c26, _r1_8, sigma, n, tau, dl, gam, _c27, _r1_2, _em_, _c3, _c16, _v5, _c21, _c22, _c17, _q1)
    _dD_ = fast_div(_dy_ * (1 + yy + ym), Dy * Dm)
    dX = _math_select(_math_lt(1, ym), _c9 * (fast_div(Em, _v6) * _dD_) - fast_div(dE, ((1 + Ee) * _v6) * Dy), _c9 * (Em * _dD_) + fast_div(dE * (yy + _v9), Dy))
    ld = _math_log1p(fast_div(dX, 1 + Xm))
    _v10 = lm + ld
    P = _math_select(_math_lt(1, ym), 0, _component_per_particle(_c.lda_c_pw_mod, _p)) + _c26 * _v10
    z = _math_min(_r1_8 * fast_div(fast_div(sigma, n), tau), 1)
    _v11 = z^2
    dP = _math_select(_math_lt(1, ym), 0, dl) + gam * (_c27 * _v10 + _r1_2 * ld)
    em = 2 * _em_
    Eo = _math_expm1(_c3 * _math_min(em, _c16))
    _yo_ = fast_div(_v5, Eo)
    yo = _c21 * _yo_
    _v12 = _c22 * _yo_^2
    Do = 1 + yo + _v12
    Xo = _math_select(_math_lt(1, yo), -fast_div(Eo, (1 + Eo) * Do), fast_div(Eo * (yo + _v12), Do))
    Po = _math_select(_math_lt(1, yo), 0, em) + _c17 * _math_log1p(Xo)
    _v13 = _v11 * (_r1_2 * (n * _math_min(dP, 0)) + _r1_2 * (n * _math_min(P - Po, 0)))
    e_pkzb = P * (1 - _v11) + _q1 * fast_div(_v13, n)
    return (z, e_pkzb)
end
@inline function _math_total(_f::MathMGGA{:revtpss_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1, _c16, _c17, _c18, _c19, _c20, _c21, _c22, _c23, _c24, _c25, _c26, _c27, _c3, _c9, _r1_2, _r1_8, b0r, ct, gam) = _math_constants(Val(:revtpss_c), _R)
    (; _q1, d) = _f.params
    _same_lda_c_pw_mod_a = _a._same_lda_c_pw_mod
    lda_c_pw_mod_a = _a.lda_c_pw_mod
    n = _p.n
    sigma = _p.sigma
    tau = _p.tau
    (_v5, _em_, Em, ym, _v6, Dm, Xm, lm, dl, dE, Ee, _dy_, yy, _v9, Dy) = _revtpss_c_restricted_part1(n, _c18, _c19, _c1, sigma, lda_c_pw_mod_a, _c20, _c21, _c22, _c, _p, _same_lda_c_pw_mod_a, _c9, _c23, ct, _c24, b0r, _c25)
    (z, e_pkzb) = _revtpss_c_restricted_part2(_dy_, yy, ym, Dy, Dm, _c9, Em, _v6, dE, Ee, _v9, Xm, lm, _c, _p, _c26, _r1_8, sigma, n, tau, dl, gam, _c27, _r1_2, _em_, _c3, _c16, _v5, _c21, _c22, _c17, _q1)
    return n * (e_pkzb * (1 + d * (e_pkzb * z^3)))
end

_math_shape(::MathMGGA{:revtpss_c}) = _ChannelsAndTotal()
kind(::MathMGGA{:revtpss_c}) = :correlation

# The formula without the hints, at restricted points (`_math_plain_form`).
_math_constants(::Val{:revtpss_c_plain}, ::Type{Float64}) = (; _r1_8 = 0.125, _r1_2 = 0.5)
_math_constants(::Val{:revtpss_c_plain}, ::Type{Float32}) = (; _r1_8 = 0.125f0, _r1_2 = 0.5f0)
_math_constants(::Val{:revtpss_c_plain}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01", _r1_2 = big"5e-01")

@inline function _math_construct(::Val{:revtpss_c_plain}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; c0) = _q
    _q1 = 2 * (1 + c0)
    return MathMGGA{:revtpss_c_plain, _T, _P}((; _q..., _q1), (; regtpss_c = _math_build(Val(:regtpss_c), _P, _P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:revtpss_c_plain}, _s::MathChannel)
    _c = _f.components
    return (; energy = nothing, regtpss_c = _component_alone(_c.regtpss_c, _s))
end

@inline function _math_total(_f::MathMGGA{:revtpss_c_plain}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _r1_2, _r1_8) = _math_constants(Val(:revtpss_c_plain), _R)
    (; _q1, c0, d) = _f.params
    n = _p.n
    regtpss_c_a = _a.regtpss_c
    sigma = _p.sigma
    tau = _p.tau
    _v1 = _component_per_particle(_c.regtpss_c, _p)
    z = _math_min(_r1_8 * fast_div(fast_div(sigma, n), tau), 1)
    _v2 = z^2
    e_a = _math_max(regtpss_c_a, _r1_2 * (n * _v1))
    e_pkzb = _v1 * (1 + c0 * _v2) - _q1 * fast_div(_v2 * e_a, n)
    return n * (e_pkzb * (1 + d * (e_pkzb * z^3)))
end

_math_shape(::MathMGGA{:revtpss_c_plain}) = _ChannelsAndTotal()
@inline _math_form(f::MathMGGA{:revtpss_c}, p::_MathRestricted) = _math_plain_form(f, p)
