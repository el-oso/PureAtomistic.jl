# Written by gen/convert.jl from math/mgga/tm_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:tm_c}) = Val(:tm_c)
_math_external(::Val{:tm_c}) = ()
_math_defaults(::Val{:tm_c}, ::Type{Float64}) = (; d = 2.8, c = (0.0, 0.1, 0.32, 0.0))
_math_defaults(::Val{:tm_c}, ::Type{Float32}) = (; d = 2.8f0, c = (0.0f0, 0.1f0, 0.32f0, 0.0f0))
_math_defaults(::Val{:tm_c}, ::Type{BigFloat}) = (; d = big"2.8", c = (big"0.0", big"0.1", big"0.32", big"0.0"))
_math_constants(::Val{:tm_c}, ::Type{Float64}) = (; _c1 = -64.32793688582964, _c2 = 0.2162211495206379, _c3 = 1.5874010519681996, _r1_2 = 0.5, phm = 0.7937005259840998, _c5 = 0.6299605249474366, _c6 = 0.04675158550002605, _c7 = 32.16396844291482, _c8 = 0.10074949712602935, ct = 0.0634682060977037, bpbe = 0.06672455060314922, gam = 0.031090690869654894, _r1_8 = 0.125, _c12 = 0.0522423459704672, _c13 = -1.0e-12, _c14 = 0.015545345434827447, _c15 = -128.6558737716593, _c16 = 0.27242157771351844, _c17 = 0.07421351600392256, _c18 = 2.0, _c19 = 0.004234887529457334, _c20 = 0.031090690869654894, _c21 = 0.5)
_math_constants(::Val{:tm_c}, ::Type{Float32}) = (; _c1 = -64.327934f0, _c2 = 0.21622115f0, _c3 = 1.587401f0, _r1_2 = 0.5f0, phm = 0.7937005f0, _c5 = 0.62996054f0, _c6 = 0.046751585f0, _c7 = 32.163967f0, _c8 = 0.1007495f0, ct = 0.0634682f0, bpbe = 0.06672455f0, gam = 0.031090692f0, _r1_8 = 0.125f0, _c12 = 0.052242346f0, _c13 = -1.0f-12, _c14 = 0.015545346f0, _c15 = -128.65587f0, _c16 = 0.27242157f0, _c17 = 0.07421352f0, _c18 = 2.0f0, _c19 = 0.0042348877f0, _c20 = 0.031090692f0, _c21 = 0.5f0)
_math_constants(::Val{:tm_c}, ::Type{BigFloat}) = (; _c1 = big"-6.432793688582964224144018074169032147673636160296624566408650120704964551030682e+01", _c2 = big"2.16221149520637893581521507871663020234169048221312026496104289427494430926654e-01", _c3 = big"1.587401051968199474751705639272308260391493327899853009808285761825216505624223e+00", _r1_2 = big"5e-01", phm = big"7.937005259840997373758528196361541301957466639499265049041428809126082528121116e-01", _c5 = big"6.299605249474365823836053036391141752851257323507539900409875560776498382569781e-01", _c6 = big"4.675158550002604839733642743345076007482292397209790106181818578124609391525193e-02", _c7 = big"3.216396844291482112072009037084516073836818080148312283204325060352482275515341e+01", _c8 = big"1.007494971260293525448104279149553086840383795202413472307682547111844353160712e-01", ct = big"6.346820609770370420246162509321621809282043244840840805430262659272008406501258e-02", bpbe = big"0.06672455060314922", gam = big"3.109069086965489503494086371273062927148224222898400746817465366592347962526694e-02", _r1_8 = big"1.25e-01", _c12 = big"5.224234597046719913553601163733997961414712011332225723472019642135741702738118e-02", _c13 = big"-9.999999999999999999999999999999999999999999999999999999999999999999999999999957e-13", _c14 = big"1.554534543482744751747043185636531463574112111449200373408732683296173981263347e-02", _c15 = big"-1.286558737716592844828803614833806429534727232059324913281730024140992910206136e+02", _c16 = big"2.724215777135184463915184197714440846625198050670976120298807608643972020315076e-01", _c17 = big"7.421351600392257027824338801833569928684990612913847441869518475793030668199865e-02", _c18 = big"2e+00", _c19 = big"4.23488752945733469887159380743901145985109081995998067495993988261162775855047e-03", _c20 = big"3.109069086965489503494086371273062927148224222898400746817465366592347962526694e-02", _c21 = big"5e-01")

@inline function _math_construct(::Val{:tm_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; c) = _q
    _q1 = 1 + _math_poly(0, c)
    return MathMGGA{:tm_c, _T, _P}((; _q..., _q1), (; lda_c_pw_mod = lda_c_pw_mod(_P), plain = _math_construct(Val(:tm_c_plain), _P, _P, _q, _d)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:tm_c}, _s::MathChannel)
    _c = _f.components
    n_s = _s.n
    _v2 = _math_through(@inline((_u1) -> _component_same(_c.lda_c_pw_mod, _u1)), n_s)
    return (; energy = nothing, lda_c_pw_mod = _component_channel_of(_s, _v2), _same_lda_c_pw_mod = _v2)
end

@inline function _tm_c_polarized_part1(zeta, sigma_b, sigma_a, n_a, n_b, lda_c_pw_mod_b, lda_c_pw_mod_a, _c1, _c2, n, _z, c, _c3, _r1_2, phm, _c5, _c6)
    sm = _math_select(_math_lt(zeta, 0), sigma_b, sigma_a)
    nm = _math_max(n_a, n_b)
    _tm2_ = sm * _math_rpow(nm, Val(-7), Val(3))
    em = fast_div(_math_select(_math_lt(zeta, 0), lda_c_pw_mod_b, lda_c_pw_mod_a), nm)
    Em = _math_expm1(_c1 * em)
    _ym_ = fast_div(_tm2_, Em)
    ym = _c2 * _ym_
    no = _math_select(_math_lt(n_a, n_b), n_a, n_b)
    v = fast_div(no, n)
    cr = fast_cbrt(nm) * fast_invcbrt(n)
    _dcr_ = fast_div(v, 1 + cr + cr^2)
    dcr = -_dcr_
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _u1_zeta = _u1.zeta
                local _u1_upf = _u1.upf
                local _u1_umf = _u1.umf
                return (_math_rpow(_math_select(_math_lt(_u1_zeta, 0), _u1_upf, _u1_umf), Val(2), Val(3)), _math_poly(_u1_zeta^2, c), _math_rpow(_u1_upf, Val(-4), Val(3)) + _math_rpow(_u1_umf, Val(-4), Val(3)))
            end
        ), _z
    )
    _v3 = _v2[1]
    _v4 = _v2[2]
    _v5 = _v2[3]
    _dph_ = -_c3 * (_dcr_ * (2 + dcr)) + _v3
    dph = _r1_2 * _dph_
    ph = phm + dph
    _v6 = ph^2
    _dp3_ = _dph_ * (_c5 + _v6 + phm * ph)
    dp3 = _r1_2 * _dp3_
    _v7 = 1 + Em
    _v8 = _c6 * _ym_^2
    return (nm, _tm2_, em, Em, ym, no, v, cr, dcr, _v4, _v5, _dph_, ph, _v6, _dp3_, dp3, _v7, _v8)
end
@inline function _tm_c_polarized_part2(ym, _v8, Em, _v7, _c, _p, _same_lda_c_pw_mod_a, _same_lda_c_pw_mod_b, _c7, em, _dp3_, ph, _c8, _tm2_, zeta, sigma_a, sigma_b, _c5, dcr, cr, v, _r1_2, _dph_, phm, ct, sigma_ab, n, _v6, bpbe, gam, dp3, _r1_8, sigma, tau, n_b, n_a, _v4, _c12, _v5)
    Dm = 1 + ym + _v8
    Xm = _math_select(_math_lt(1, ym), -fast_div(Em, _v7 * Dm), fast_div(Em * (ym + _v8), Dm))
    lm = _math_log1p(Xm)
    dl = _component_major_difference(_c.lda_c_pw_mod, _p, _same_lda_c_pw_mod_a, _same_lda_c_pw_mod_b)
    dE = _v7 * _math_expm1(_c7 * fast_div(em * _dp3_ - dl, ph^3))
    tm2 = _c8 * _tm2_
    so = _math_select(_math_lt(zeta, 0), sigma_a, sigma_b)
    _v9 = _c5 * (dcr - (cr * v) * (2 - v)) - _r1_2 * (_dph_ * (phm + ph))
    dt2 = fast_div(ct * ((2 * sigma_ab + so) * _math_rpow(n, Val(-7), Val(3))) + _c8 * (_tm2_ * _v9), _v6)
    Ee = Em + dE
    _dy_ = fast_div(-bpbe * fast_div(dE * (tm2 + dt2), Ee) + bpbe * dt2, Em)
    dy = _c7 * _dy_
    yy = ym + dy
    _v10 = yy^2
    Dy = 1 + yy + _v10
    _dD_ = fast_div(_dy_ * (1 + yy + ym), Dy * Dm)
    dX = _math_select(_math_lt(1, ym), _c7 * (fast_div(Em, _v7) * _dD_) - fast_div(dE, ((1 + Ee) * _v7) * Dy), _c7 * (Em * _dD_) + fast_div(dE * (yy + _v10), Dy))
    ld = _math_log1p(fast_div(dX, 1 + Xm))
    _v11 = lm + ld
    P = _math_select(_math_lt(1, ym), 0, _component_per_particle(_c.lda_c_pw_mod, _p)) + gam * ((_r1_2 + dp3) * _v11)
    zw = _math_min(_r1_8 * fast_div(fast_div(sigma, n), tau), 1)
    _v12 = zw^2
    _xi2_ = (n_b^2 * sigma_a - 2 * ((n_a * n_b) * sigma_ab) + n_a^2 * sigma_b) * _math_rpow(n, Val(-14), Val(3))
    C0 = fast_div(_v4, _math_ipow(1 + _c12 * (_xi2_ * _v5), Val(4)))
    return (dl, so, ld, _v11, P, zw, _v12, C0)
end
@inline function _tm_c_polarized_part3(ym, dl, gam, _r1_2, _dp3_, _v11, ld, so, no, zeta, lda_c_pw_mod_a, lda_c_pw_mod_b, _c1, _c13, _c2, _c6, _c14, C0, _v12, nm, P, n)
    dP = _math_select(_math_lt(1, ym), 0, dl) + gam * (_r1_2 * (_dp3_ * _v11) + _r1_2 * ld)
    _to2_ = so * _math_rpow(no, Val(-7), Val(3))
    eo = fast_div(_math_select(_math_lt(zeta, 0), lda_c_pw_mod_a, lda_c_pw_mod_b), no)
    Eo = _math_expm1(_c1 * _math_min(eo, _c13))
    _yo_ = fast_div(_to2_, Eo)
    yo = _c2 * _yo_
    _v13 = _c6 * _yo_^2
    Do = 1 + yo + _v13
    Xo = _math_select(_math_lt(1, yo), -fast_div(Eo, (1 + Eo) * Do), fast_div(Eo * (yo + _v13), Do))
    Po = _math_select(_math_lt(1, yo), 0, eo) + _c14 * _math_log1p(Xo)
    _v14 = ((1 + C0) * _v12) * (nm * _math_min(dP, 0) + no * _math_min(P - Po, 0))
    erev = P * (1 - _v12) + fast_div(_v14, n)
    return erev
end
@inline function _math_total(_f::MathMGGA{:tm_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1, _c12, _c13, _c14, _c2, _c3, _c5, _c6, _c7, _c8, _r1_2, _r1_8, bpbe, ct, gam, phm) = _math_constants(Val(:tm_c), _R)
    (; c, d) = _f.params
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
    (nm, _tm2_, em, Em, ym, no, v, cr, dcr, _v4, _v5, _dph_, ph, _v6, _dp3_, dp3, _v7, _v8) = _tm_c_polarized_part1(zeta, sigma_b, sigma_a, n_a, n_b, lda_c_pw_mod_b, lda_c_pw_mod_a, _c1, _c2, n, _z, c, _c3, _r1_2, phm, _c5, _c6)
    (dl, so, ld, _v11, P, zw, _v12, C0) = _tm_c_polarized_part2(ym, _v8, Em, _v7, _c, _p, _same_lda_c_pw_mod_a, _same_lda_c_pw_mod_b, _c7, em, _dp3_, ph, _c8, _tm2_, zeta, sigma_a, sigma_b, _c5, dcr, cr, v, _r1_2, _dph_, phm, ct, sigma_ab, n, _v6, bpbe, gam, dp3, _r1_8, sigma, tau, n_b, n_a, _v4, _c12, _v5)
    erev = _tm_c_polarized_part3(ym, dl, gam, _r1_2, _dp3_, _v11, ld, so, no, zeta, lda_c_pw_mod_a, lda_c_pw_mod_b, _c1, _c13, _c2, _c6, _c14, C0, _v12, nm, P, n)
    return n * (erev * (1 + d * (erev * zw^3)))
end

@inline function _tm_c_restricted_part1(sigma, n, lda_c_pw_mod_a, _c15, _c16, _c17, _c, _p, _same_lda_c_pw_mod_a, _c7, _c18, _c19, _c20, _r1_8, tau)
    _tm2_ = sigma * _math_rpow(n, Val(-7), Val(3))
    _em_ = fast_div(lda_c_pw_mod_a, n)
    Em = _math_expm1(_c15 * _em_)
    _ym_ = fast_div(_tm2_, Em)
    ym = _c16 * _ym_
    _v1 = 1 + Em
    _v2 = _c17 * _ym_^2
    Dm = 1 + ym + _v2
    Xm = _math_select(_math_lt(1, ym), -fast_div(Em, _v1 * Dm), fast_div(Em * (ym + _v2), Dm))
    lm = _math_log1p(Xm)
    dl = _component_major_difference(_c.lda_c_pw_mod, _p, _same_lda_c_pw_mod_a, _same_lda_c_pw_mod_a)
    dE = _v1 * _math_expm1(_c7 * (_c18 * _em_ - dl))
    Ee = Em + dE
    _dy_ = fast_div(-_c19 * fast_div(dE * _tm2_, Ee) - _c19 * _tm2_, Em)
    dy = _c7 * _dy_
    yy = ym + dy
    _v3 = yy^2
    Dy = 1 + yy + _v3
    _dD_ = fast_div(_dy_ * (1 + yy + ym), Dy * Dm)
    dX = _math_select(_math_lt(1, ym), _c7 * (fast_div(Em, _v1) * _dD_) - fast_div(dE, ((1 + Ee) * _v1) * Dy), _c7 * (Em * _dD_) + fast_div(dE * (yy + _v3), Dy))
    ld = _math_log1p(fast_div(dX, 1 + Xm))
    _v4 = lm + ld
    P = _math_select(_math_lt(1, ym), 0, _component_per_particle(_c.lda_c_pw_mod, _p)) + _c20 * _v4
    zw = _math_min(_r1_8 * fast_div(fast_div(sigma, n), tau), 1)
    return (_tm2_, _em_, ym, dl, ld, _v4, P, zw)
end
@inline function _tm_c_restricted_part2(zw, ym, dl, gam, _c21, _v4, _r1_2, ld, _em_, _c1, _c13, _tm2_, _c16, _c17, _c14, n, P, _q1)
    _v5 = zw^2
    dP = _math_select(_math_lt(1, ym), 0, dl) + gam * (_c21 * _v4 + _r1_2 * ld)
    em = 2 * _em_
    Eo = _math_expm1(_c1 * _math_min(em, _c13))
    _yo_ = fast_div(_tm2_, Eo)
    yo = _c16 * _yo_
    _v6 = _c17 * _yo_^2
    Do = 1 + yo + _v6
    Xo = _math_select(_math_lt(1, yo), -fast_div(Eo, (1 + Eo) * Do), fast_div(Eo * (yo + _v6), Do))
    Po = _math_select(_math_lt(1, yo), 0, em) + _c14 * _math_log1p(Xo)
    _v7 = _v5 * (_r1_2 * (n * _math_min(dP, 0)) + _r1_2 * (n * _math_min(P - Po, 0)))
    erev = P * (1 - _v5) + _q1 * fast_div(_v7, n)
    return erev
end
@inline function _math_total(_f::MathMGGA{:tm_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1, _c13, _c14, _c15, _c16, _c17, _c18, _c19, _c20, _c21, _c7, _r1_2, _r1_8, gam) = _math_constants(Val(:tm_c), _R)
    (; _q1, d) = _f.params
    _same_lda_c_pw_mod_a = _a._same_lda_c_pw_mod
    lda_c_pw_mod_a = _a.lda_c_pw_mod
    n = _p.n
    sigma = _p.sigma
    tau = _p.tau
    (_tm2_, _em_, ym, dl, ld, _v4, P, zw) = _tm_c_restricted_part1(sigma, n, lda_c_pw_mod_a, _c15, _c16, _c17, _c, _p, _same_lda_c_pw_mod_a, _c7, _c18, _c19, _c20, _r1_8, tau)
    erev = _tm_c_restricted_part2(zw, ym, dl, gam, _c21, _v4, _r1_2, ld, _em_, _c1, _c13, _tm2_, _c16, _c17, _c14, n, P, _q1)
    return n * (erev * (1 + d * (erev * zw^3)))
end

_math_shape(::MathMGGA{:tm_c}) = _ChannelsAndTotal()
kind(::MathMGGA{:tm_c}) = :correlation

# The formula without the hints, at restricted points (`_math_plain_form`).
_math_constants(::Val{:tm_c_plain}, ::Type{Float64}) = (; _r1_8 = 0.125, _r1_2 = 0.5)
_math_constants(::Val{:tm_c_plain}, ::Type{Float32}) = (; _r1_8 = 0.125f0, _r1_2 = 0.5f0)
_math_constants(::Val{:tm_c_plain}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01", _r1_2 = big"5e-01")

@inline function _math_construct(::Val{:tm_c_plain}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; c) = _q
    _C0_p = _math_poly(0, c)
    _q2 = 2 * (1 + _C0_p)
    return MathMGGA{:tm_c_plain, _T, _P}((; _q..., _C0_p, _q2), (; pbe_c = _math_build(Val(:pbe_c), _P, _P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:tm_c_plain}, _s::MathChannel)
    _c = _f.components
    return (; energy = nothing, pbe_c = _component_alone(_c.pbe_c, _s))
end

@inline function _math_total(_f::MathMGGA{:tm_c_plain}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _r1_2, _r1_8) = _math_constants(Val(:tm_c_plain), _R)
    (; _C0_p, _q2, d) = _f.params
    n = _p.n
    pbe_c_a = _a.pbe_c
    sigma = _p.sigma
    tau = _p.tau
    _v1 = _component_per_particle(_c.pbe_c, _p)
    zw = _math_min(_r1_8 * fast_div(fast_div(sigma, n), tau), 1)
    _v2 = zw^2
    _epar_ = fast_div(_math_max(pbe_c_a, _r1_2 * (n * _v1)), n)
    erev = _v1 * (1 + _C0_p * _v2) - _q2 * (_v2 * _epar_)
    return n * (erev * (1 + d * (erev * zw^3)))
end

_math_shape(::MathMGGA{:tm_c_plain}) = _ChannelsAndTotal()
@inline _math_form(f::MathMGGA{:tm_c}, p::_MathRestricted) = _math_plain_form(f, p)
