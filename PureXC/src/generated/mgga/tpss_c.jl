# Written by gen/convert.jl from math/mgga/tpss_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:tpss_c}) = Val(:tpss_c)
_math_external(::Val{:tpss_c}) = ()
_math_defaults(::Val{:tpss_c}, ::Type{Float64}) = (; beta = 0.06672455060314922, c0 = 0.53, c1 = 0.87, c2 = 0.5, c3 = 2.26, d = 2.8)
_math_defaults(::Val{:tpss_c}, ::Type{Float32}) = (; beta = 0.06672455f0, c0 = 0.53f0, c1 = 0.87f0, c2 = 0.5f0, c3 = 2.26f0, d = 2.8f0)
_math_defaults(::Val{:tpss_c}, ::Type{BigFloat}) = (; beta = big"0.06672455060314922", c0 = big"0.53", c1 = big"0.87", c2 = big"0.50", c3 = big"2.26", d = big"2.8")
_math_file(::Val{:tpss_gaussian_c}) = Val(:tpss_c)
_math_external(::Val{:tpss_gaussian_c}) = ()
_math_defaults(::Val{:tpss_gaussian_c}, ::Type{Float64}) = (; beta = 0.0667263212, c0 = 0.53, c1 = 0.87, c2 = 0.5, c3 = 2.26, d = 2.8)
_math_defaults(::Val{:tpss_gaussian_c}, ::Type{Float32}) = (; beta = 0.06672632f0, c0 = 0.53f0, c1 = 0.87f0, c2 = 0.5f0, c3 = 2.26f0, d = 2.8f0)
_math_defaults(::Val{:tpss_gaussian_c}, ::Type{BigFloat}) = (; beta = big"6.672632120000000000000000000000000000000000000000000000000000000000000000000013e-02", c0 = big"0.53", c1 = big"0.87", c2 = big"0.50", c3 = big"2.26", d = big"2.8")
_math_constants(::Val{:tpss_c}, ::Type{Float64}) = (; _c1 = -64.32793688582964, _c2 = 1.5874010519681996, _r1_2 = 0.5, phm = 0.7937005259840998, _c4 = 0.6299605249474366, _c5 = 32.16396844291482, _c6 = 0.10074949712602935, ct = 0.0634682060977037, gam = 0.031090690869654894, _r1_8 = 0.125, _c9 = 0.0130605864926168, _c10 = -1.0e-12, _c11 = 0.015545345434827447, _c12 = -128.6558737716593, _c13 = 2.0, _c14 = 0.031090690869654894, _c15 = 0.5, _c16 = 0.1269364121954074)
_math_constants(::Val{:tpss_c}, ::Type{Float32}) = (; _c1 = -64.327934f0, _c2 = 1.587401f0, _r1_2 = 0.5f0, phm = 0.7937005f0, _c4 = 0.62996054f0, _c5 = 32.163967f0, _c6 = 0.1007495f0, ct = 0.0634682f0, gam = 0.031090692f0, _r1_8 = 0.125f0, _c9 = 0.0130605865f0, _c10 = -1.0f-12, _c11 = 0.015545346f0, _c12 = -128.65587f0, _c13 = 2.0f0, _c14 = 0.031090692f0, _c15 = 0.5f0, _c16 = 0.1269364f0)
_math_constants(::Val{:tpss_c}, ::Type{BigFloat}) = (; _c1 = big"-6.432793688582964224144018074169032147673636160296624566408650120704964551030682e+01", _c2 = big"1.587401051968199474751705639272308260391493327899853009808285761825216505624223e+00", _r1_2 = big"5e-01", phm = big"7.937005259840997373758528196361541301957466639499265049041428809126082528121116e-01", _c4 = big"6.299605249474365823836053036391141752851257323507539900409875560776498382569781e-01", _c5 = big"3.216396844291482112072009037084516073836818080148312283204325060352482275515341e+01", _c6 = big"1.007494971260293525448104279149553086840383795202413472307682547111844353160712e-01", ct = big"6.346820609770370420246162509321621809282043244840840805430262659272008406501258e-02", gam = big"3.109069086965489503494086371273062927148224222898400746817465366592347962526694e-02", _r1_8 = big"1.25e-01", _c9 = big"1.306058649261679978388400290933499490353678002833056430868004910533935425684529e-02", _c10 = big"-9.999999999999999999999999999999999999999999999999999999999999999999999999999957e-13", _c11 = big"1.554534543482744751747043185636531463574112111449200373408732683296173981263347e-02", _c12 = big"-1.286558737716592844828803614833806429534727232059324913281730024140992910206136e+02", _c13 = big"2e+00", _c14 = big"3.109069086965489503494086371273062927148224222898400746817465366592347962526694e-02", _c15 = big"5e-01", _c16 = big"1.269364121954074084049232501864324361856408648968168161086052531854401681300252e-01")

@inline function _math_construct(::Val{:tpss_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c16, _c6, ct, gam) = _math_constants(Val(:tpss_c), _R)
    (; beta, c0) = _q
    _q1 = _c6 * beta / gam
    _q2 = _q1^2
    _q3 = _c16 * beta / gam
    _q4 = _q3^2
    _q6 = 1 + c0
    _q5 = ct * beta
    return MathMGGA{:tpss_c, _T, _P}((; _q..., _q1, _q2, _q3, _q4, _q6, _q5), (; lda_c_pw_mod = lda_c_pw_mod(_P), plain = _math_construct(Val(:tpss_c_plain), _P, _P, _q, _d)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:tpss_c}, _s::MathChannel)
    _c = _f.components
    n_s = _s.n
    _v2 = _math_through(@inline((_u1) -> _component_same(_c.lda_c_pw_mod, _u1)), n_s)
    return (; energy = nothing, lda_c_pw_mod = _component_channel_of(_s, _v2), _same_lda_c_pw_mod = _v2)
end

@inline function _tpss_c_polarized_part1(zeta, sigma_b, sigma_a, n_a, n_b, lda_c_pw_mod_b, lda_c_pw_mod_a, _c1, _q1, n, _z, c0, c1, c2, c3, _c2, _r1_2, phm, _c4)
    sm = _math_select(_math_lt(zeta, 0), sigma_b, sigma_a)
    nm = _math_max(n_a, n_b)
    _tm2_ = sm * _math_rpow(nm, Val(-7), Val(3))
    em = fast_div(_math_select(_math_lt(zeta, 0), lda_c_pw_mod_b, lda_c_pw_mod_a), nm)
    Em = _math_expm1(_c1 * em)
    _ym_ = fast_div(_tm2_, Em)
    ym = _q1 * _ym_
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
                local _u1_um = _u1.um
                local _u1_up = _u1.up
                return (_math_rpow(_math_select(_math_lt(_u1_zeta, 0), _u1_upf, _u1_umf), Val(2), Val(3)), _math_poly(_u1_zeta^2, (c0, c1, c2, c3)), _u1_um^2, _u1_up^2, _u1_up * _u1_um, _math_rpow(_u1_upf, Val(-4), Val(3)) + _math_rpow(_u1_umf, Val(-4), Val(3)))
            end
        ), _z
    )
    _v3 = _v2[1]
    _v4 = _v2[2]
    _v5 = _v2[3]
    _v6 = _v2[4]
    _v7 = _v2[5]
    _v8 = _v2[6]
    _dph_ = -_c2 * (_dcr_ * (2 + dcr)) + _v3
    dph = _r1_2 * _dph_
    ph = phm + dph
    _v9 = ph^2
    _dp3_ = _dph_ * (_c4 + _v9 + phm * ph)
    return (nm, _tm2_, em, Em, _ym_, ym, no, v, cr, dcr, _v4, _v5, _v6, _v7, _v8, _dph_, ph, _v9, _dp3_)
end
@inline function _tpss_c_polarized_part2(_r1_2, _dp3_, Em, _q2, _ym_, ym, _c, _p, _same_lda_c_pw_mod_a, _same_lda_c_pw_mod_b, _c5, em, ph, _c6, _tm2_, zeta, sigma_a, sigma_b, _c4, dcr, cr, v, _dph_, phm, ct, sigma_ab, n, _v9, beta, gam, _r1_8, sigma, tau)
    dp3 = _r1_2 * _dp3_
    _v10 = 1 + Em
    _v11 = _q2 * _ym_^2
    Dm = 1 + ym + _v11
    Xm = _math_select(_math_lt(1, ym), -fast_div(Em, _v10 * Dm), fast_div(Em * (ym + _v11), Dm))
    lm = _math_log1p(Xm)
    dl = _component_major_difference(_c.lda_c_pw_mod, _p, _same_lda_c_pw_mod_a, _same_lda_c_pw_mod_b)
    dE = _v10 * _math_expm1(_c5 * fast_div(em * _dp3_ - dl, ph^3))
    tm2 = _c6 * _tm2_
    so = _math_select(_math_lt(zeta, 0), sigma_a, sigma_b)
    _v12 = _c4 * (dcr - (cr * v) * (2 - v)) - _r1_2 * (_dph_ * (phm + ph))
    dt2 = fast_div(ct * ((2 * sigma_ab + so) * _math_rpow(n, Val(-7), Val(3))) + _c6 * (_tm2_ * _v12), _v9)
    Ee = Em + dE
    _dy_ = fast_div(-beta * fast_div(dE * (tm2 + dt2), Ee) + beta * dt2, Em)
    dy = _c5 * _dy_
    yy = ym + dy
    _v13 = yy^2
    Dy = 1 + yy + _v13
    _dD_ = fast_div(_dy_ * (1 + yy + ym), Dy * Dm)
    dX = _math_select(_math_lt(1, ym), _c5 * (fast_div(Em, _v10) * _dD_) - fast_div(dE, ((1 + Ee) * _v10) * Dy), _c5 * (Em * _dD_) + fast_div(dE * (yy + _v13), Dy))
    ld = _math_log1p(fast_div(dX, 1 + Xm))
    _v14 = lm + ld
    P = _math_select(_math_lt(1, ym), 0, _component_per_particle(_c.lda_c_pw_mod, _p)) + gam * ((_r1_2 + dp3) * _v14)
    z = _math_min(_r1_8 * fast_div(fast_div(sigma, n), tau), 1)
    return (dl, so, ld, _v14, P, z)
end
@inline function _tpss_c_polarized_part3(z, _v5, sigma_a, _v6, sigma_b, _v7, sigma_ab, n, _v4, _c9, _v8, ym, dl, gam, _r1_2, _dp3_, _v14, ld, so, no, zeta, lda_c_pw_mod_a, lda_c_pw_mod_b, _c1, _c10, _q1, _q2, _c11, nm, P)
    _v15 = z^2
    _xi2_ = (_v5 * sigma_a + _v6 * sigma_b - 2 * (_v7 * sigma_ab)) * _math_rpow(n, Val(-8), Val(3))
    C = fast_div(_v4, _math_ipow(1 + _c9 * (_xi2_ * _v8), Val(4)))
    dP = _math_select(_math_lt(1, ym), 0, dl) + gam * (_r1_2 * (_dp3_ * _v14) + _r1_2 * ld)
    _to2_ = so * _math_rpow(no, Val(-7), Val(3))
    eo = fast_div(_math_select(_math_lt(zeta, 0), lda_c_pw_mod_a, lda_c_pw_mod_b), no)
    Eo = _math_expm1(_c1 * _math_min(eo, _c10))
    _yo_ = fast_div(_to2_, Eo)
    yo = _q1 * _yo_
    _v16 = _q2 * _yo_^2
    Do = 1 + yo + _v16
    Xo = _math_select(_math_lt(1, yo), -fast_div(Eo, (1 + Eo) * Do), fast_div(Eo * (yo + _v16), Do))
    Po = _math_select(_math_lt(1, yo), 0, eo) + _c11 * _math_log1p(Xo)
    _v17 = ((1 + C) * _v15) * (nm * _math_min(dP, 0) + no * _math_min(P - Po, 0))
    e_pkzb = P * (1 - _v15) + fast_div(_v17, n)
    return e_pkzb
end
@inline function _math_total(_f::MathMGGA{:tpss_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1, _c10, _c11, _c2, _c4, _c5, _c6, _c9, _r1_2, _r1_8, ct, gam, phm) = _math_constants(Val(:tpss_c), _R)
    (; _q1, _q2, beta, c0, c1, c2, c3, d) = _f.params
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
    (nm, _tm2_, em, Em, _ym_, ym, no, v, cr, dcr, _v4, _v5, _v6, _v7, _v8, _dph_, ph, _v9, _dp3_) = _tpss_c_polarized_part1(zeta, sigma_b, sigma_a, n_a, n_b, lda_c_pw_mod_b, lda_c_pw_mod_a, _c1, _q1, n, _z, c0, c1, c2, c3, _c2, _r1_2, phm, _c4)
    (dl, so, ld, _v14, P, z) = _tpss_c_polarized_part2(_r1_2, _dp3_, Em, _q2, _ym_, ym, _c, _p, _same_lda_c_pw_mod_a, _same_lda_c_pw_mod_b, _c5, em, ph, _c6, _tm2_, zeta, sigma_a, sigma_b, _c4, dcr, cr, v, _dph_, phm, ct, sigma_ab, n, _v9, beta, gam, _r1_8, sigma, tau)
    e_pkzb = _tpss_c_polarized_part3(z, _v5, sigma_a, _v6, sigma_b, _v7, sigma_ab, n, _v4, _c9, _v8, ym, dl, gam, _r1_2, _dp3_, _v14, ld, so, no, zeta, lda_c_pw_mod_a, lda_c_pw_mod_b, _c1, _c10, _q1, _q2, _c11, nm, P)
    return n * (e_pkzb * (1 + d * (e_pkzb * z^3)))
end

@inline function _tpss_c_restricted_part1(sigma, n, lda_c_pw_mod_a, _c12, _q3, _q4, _c, _p, _same_lda_c_pw_mod_a, _c5, _c13, _q5, _c14, _r1_8, tau)
    _tm2_ = sigma * _math_rpow(n, Val(-7), Val(3))
    _em_ = fast_div(lda_c_pw_mod_a, n)
    Em = _math_expm1(_c12 * _em_)
    _ym_ = fast_div(_tm2_, Em)
    ym = _q3 * _ym_
    _v1 = 1 + Em
    _v2 = _q4 * _ym_^2
    Dm = 1 + ym + _v2
    Xm = _math_select(_math_lt(1, ym), -fast_div(Em, _v1 * Dm), fast_div(Em * (ym + _v2), Dm))
    lm = _math_log1p(Xm)
    dl = _component_major_difference(_c.lda_c_pw_mod, _p, _same_lda_c_pw_mod_a, _same_lda_c_pw_mod_a)
    dE = _v1 * _math_expm1(_c5 * (_c13 * _em_ - dl))
    Ee = Em + dE
    _dy_ = fast_div(-_q5 * fast_div(dE * _tm2_, Ee) - _q5 * _tm2_, Em)
    dy = _c5 * _dy_
    yy = ym + dy
    _v3 = yy^2
    Dy = 1 + yy + _v3
    _dD_ = fast_div(_dy_ * (1 + yy + ym), Dy * Dm)
    dX = _math_select(_math_lt(1, ym), _c5 * (fast_div(Em, _v1) * _dD_) - fast_div(dE, ((1 + Ee) * _v1) * Dy), _c5 * (Em * _dD_) + fast_div(dE * (yy + _v3), Dy))
    ld = _math_log1p(fast_div(dX, 1 + Xm))
    _v4 = lm + ld
    P = _math_select(_math_lt(1, ym), 0, _component_per_particle(_c.lda_c_pw_mod, _p)) + _c14 * _v4
    z = _math_min(_r1_8 * fast_div(fast_div(sigma, n), tau), 1)
    return (_tm2_, _em_, ym, dl, ld, _v4, P, z)
end
@inline function _tpss_c_restricted_part2(z, ym, dl, gam, _c15, _v4, _r1_2, ld, _em_, _c1, _c10, _tm2_, _q3, _q4, _c11, n, P, _q6)
    _v5 = z^2
    dP = _math_select(_math_lt(1, ym), 0, dl) + gam * (_c15 * _v4 + _r1_2 * ld)
    em = 2 * _em_
    Eo = _math_expm1(_c1 * _math_min(em, _c10))
    _yo_ = fast_div(_tm2_, Eo)
    yo = _q3 * _yo_
    _v6 = _q4 * _yo_^2
    Do = 1 + yo + _v6
    Xo = _math_select(_math_lt(1, yo), -fast_div(Eo, (1 + Eo) * Do), fast_div(Eo * (yo + _v6), Do))
    Po = _math_select(_math_lt(1, yo), 0, em) + _c11 * _math_log1p(Xo)
    _v7 = _v5 * (_r1_2 * (n * _math_min(dP, 0)) + _r1_2 * (n * _math_min(P - Po, 0)))
    e_pkzb = P * (1 - _v5) + _q6 * fast_div(_v7, n)
    return e_pkzb
end
@inline function _math_total(_f::MathMGGA{:tpss_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1, _c10, _c11, _c12, _c13, _c14, _c15, _c5, _r1_2, _r1_8, gam) = _math_constants(Val(:tpss_c), _R)
    (; _q3, _q4, _q5, _q6, d) = _f.params
    _same_lda_c_pw_mod_a = _a._same_lda_c_pw_mod
    lda_c_pw_mod_a = _a.lda_c_pw_mod
    n = _p.n
    sigma = _p.sigma
    tau = _p.tau
    (_tm2_, _em_, ym, dl, ld, _v4, P, z) = _tpss_c_restricted_part1(sigma, n, lda_c_pw_mod_a, _c12, _q3, _q4, _c, _p, _same_lda_c_pw_mod_a, _c5, _c13, _q5, _c14, _r1_8, tau)
    e_pkzb = _tpss_c_restricted_part2(z, ym, dl, gam, _c15, _v4, _r1_2, ld, _em_, _c1, _c10, _tm2_, _q3, _q4, _c11, n, P, _q6)
    return n * (e_pkzb * (1 + d * (e_pkzb * z^3)))
end

_math_shape(::MathMGGA{:tpss_c}) = _ChannelsAndTotal()
kind(::MathMGGA{:tpss_c}) = :correlation

# The formula without the hints, at restricted points (`_math_plain_form`).
_math_constants(::Val{:tpss_c_plain}, ::Type{Float64}) = (; _r1_8 = 0.125, _r1_2 = 0.5)
_math_constants(::Val{:tpss_c_plain}, ::Type{Float32}) = (; _r1_8 = 0.125f0, _r1_2 = 0.5f0)
_math_constants(::Val{:tpss_c_plain}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01", _r1_2 = big"5e-01")

@inline function _math_construct(::Val{:tpss_c_plain}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; beta, c0) = _q
    _q1 = 2 * (1 + c0)
    return MathMGGA{:tpss_c_plain, _T, _P}((; _q..., _q1), (; pbe = _math_build(Val(:pbe_c), _P, _P, (; beta = beta))), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:tpss_c_plain}, _s::MathChannel)
    _c = _f.components
    return (; energy = nothing, pbe = _component_alone(_c.pbe, _s))
end

@inline function _math_total(_f::MathMGGA{:tpss_c_plain}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _r1_2, _r1_8) = _math_constants(Val(:tpss_c_plain), _R)
    (; _q1, c0, d) = _f.params
    n = _p.n
    pbe_a = _a.pbe
    sigma = _p.sigma
    tau = _p.tau
    _v1 = _component_per_particle(_c.pbe, _p)
    z = _math_min(_r1_8 * fast_div(fast_div(sigma, n), tau), 1)
    _v2 = z^2
    e_a = _math_max(pbe_a, _r1_2 * (n * _v1))
    e_pkzb = _v1 * (1 + c0 * _v2) - _q1 * fast_div(_v2 * e_a, n)
    return n * (e_pkzb * (1 + d * (e_pkzb * z^3)))
end

_math_shape(::MathMGGA{:tpss_c_plain}) = _ChannelsAndTotal()
@inline _math_form(f::MathMGGA{:tpss_c}, p::_MathRestricted) = _math_plain_form(f, p)
