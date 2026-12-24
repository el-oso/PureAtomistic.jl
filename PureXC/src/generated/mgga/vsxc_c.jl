# Written by gen/convert.jl from math/mgga/vsxc_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:vsxc_c}) = Val(:vsxc_c)
_math_external(::Val{:vsxc_c}) = ()
_math_defaults(::Val{:vsxc_c}, ::Type{Float64}) = (; alpha_opp = 0.00304966, alpha_par = 0.00515088, o0 = 0.703501, o1 = 0.007694574, o2 = 0.05152765, o3 = 3.394308e-5, o4 = -0.00126942, o5 = 0.001296118, p0 = 0.3270912, p1 = -0.03228915, p2 = -0.02942406, p3 = 0.002134222, p4 = -0.005451559, p5 = 0.01577575)
_math_defaults(::Val{:vsxc_c}, ::Type{Float32}) = (; alpha_opp = 0.00304966f0, alpha_par = 0.00515088f0, o0 = 0.703501f0, o1 = 0.007694574f0, o2 = 0.05152765f0, o3 = 3.394308f-5, o4 = -0.00126942f0, o5 = 0.001296118f0, p0 = 0.3270912f0, p1 = -0.03228915f0, p2 = -0.02942406f0, p3 = 0.002134222f0, p4 = -0.005451559f0, p5 = 0.01577575f0)
_math_defaults(::Val{:vsxc_c}, ::Type{BigFloat}) = (; alpha_opp = big"0.00304966", alpha_par = big"0.00515088", o0 = big"7.035010e-01", o1 = big"7.694574e-03", o2 = big"5.152765e-02", o3 = big"3.394308e-05", o4 = big"-1.269420e-03", o5 = big"1.296118e-03", p0 = big"3.270912e-01", p1 = big"-3.228915e-02", p2 = big"-2.942406e-02", p3 = big"2.134222e-03", p4 = big"-5.451559e-03", p5 = big"1.577575e-02")
_math_constants(::Val{:vsxc_c}, ::Type{Float64}) = (; CF = 9.115599744691194, _r1_8 = 0.125, _c2 = 3.174802103936399, _c3 = 10.079368399158986, _c4 = 6.349604207872798)
_math_constants(::Val{:vsxc_c}, ::Type{Float32}) = (; CF = 9.1156f0, _r1_8 = 0.125f0, _c2 = 3.174802f0, _c3 = 10.079369f0, _c4 = 6.349604f0)
_math_constants(::Val{:vsxc_c}, ::Type{BigFloat}) = (; CF = big"9.115599744691194274576327519198610717030962763800148189452065747488365005961193e+00", _r1_8 = big"1.25e-01", _c2 = big"3.174802103936398949503411278544616520782986655799706019616571523650433011248446e+00", _c3 = big"1.007936839915898531813768485822582680456201171761206384065580089724239741211165e+01", _c4 = big"6.349604207872797899006822557089233041565973311599412039233143047300866022496893e+00")

@inline function _math_construct(::Val{:vsxc_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2, _c3, _c4) = _math_constants(Val(:vsxc_c), _R)
    (; o1, o2, o3, o4, o5) = _q
    _q1 = _c2 * o1
    _q2 = 2 * o2
    _q3 = _c3 * o3
    _q4 = _c4 * o4
    _q5 = 4 * o5
    return MathMGGA{:vsxc_c, _T, _P}((; _q..., _q1, _q2, _q3, _q4, _q5), (; lda_c_pw_mod = lda_c_pw_mod(_P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:vsxc_c}, _s::MathChannel)
    _c = _f.components
    _R = _math_type(_s.n)
    (; CF, _r1_8) = _math_constants(Val(:vsxc_c), _R)
    (; alpha_par, p0, p1, p2, p3, p4, p5) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    tau_s = _s.tau
    _v2 = _math_through(@inline((_u1) -> (_component_same(_c.lda_c_pw_mod, _u1), _math_rpow(_u1, Val(-8), Val(3)), _math_rpow(_u1, Val(-5), Val(3)))), n_s)
    _v3 = _v2[1]
    _v4 = _v2[2]
    _v5 = _v2[3]
    _v6 = sigma_s * _v4
    w_s = -CF + 2 * (tau_s * _v5)
    g_s = 1 + alpha_par * (_v6 + w_s)
    h_s = fast_div(p0, g_s) + fast_div(p1 * _v6 + p2 * w_s, g_s^2) + fast_div(p3 * _v6^2 + p4 * (_v6 * w_s) + p5 * w_s^2, g_s^3)
    parallel_s = (_component_channel_of(_s, _v3) * h_s) * (1 - _r1_8 * fast_div(fast_div(sigma_s, n_s), tau_s))
    return (; energy = nothing, parallel = parallel_s, _same_lda_c_pw_mod = _v3, w = w_s)
end

@inline function _math_total(_f::MathMGGA{:vsxc_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    (; alpha_opp, o0, o1, o2, o3, o4, o5) = _f.params
    _same_lda_c_pw_mod_a = _a._same_lda_c_pw_mod
    _same_lda_c_pw_mod_b = _b._same_lda_c_pw_mod
    n_a = _p.a.n
    n_b = _p.b.n
    parallel_a = _a.parallel
    parallel_b = _b.parallel
    sigma_a = _p.a.sigma
    sigma_b = _p.b.sigma
    w_a = _a.w
    w_b = _b.w
    xo2 = sigma_a * _math_rpow(n_a, Val(-8), Val(3)) + sigma_b * _math_rpow(n_b, Val(-8), Val(3))
    wo = w_a + w_b
    g = 1 + alpha_opp * (xo2 + wo)
    h = fast_div(o0, g) + fast_div(o1 * xo2 + o2 * wo, g^2) + fast_div(o3 * xo2^2 + o4 * (xo2 * wo) + o5 * wo^2, g^3)
    opposite = _component_opposite(_c.lda_c_pw_mod, _p, _same_lda_c_pw_mod_a, _same_lda_c_pw_mod_b) * h
    return parallel_a + parallel_b + opposite
end

@inline function _math_total(_f::MathMGGA{:vsxc_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c2) = _math_constants(Val(:vsxc_c), _R)
    (; _q1, _q2, _q3, _q4, _q5, alpha_opp, o0) = _f.params
    _same_lda_c_pw_mod_a = _a._same_lda_c_pw_mod
    n = _p.n
    parallel_a = _a.parallel
    sigma = _p.sigma
    w_a = _a.w
    _xo2_ = sigma * _math_rpow(n, Val(-8), Val(3))
    xo2 = _c2 * _xo2_
    wo = 2 * w_a
    g = 1 + alpha_opp * (xo2 + wo)
    h = fast_div(o0, g) + fast_div(_q1 * _xo2_ + _q2 * w_a, g^2) + fast_div(_q3 * _xo2_^2 + _q4 * (_xo2_ * w_a) + _q5 * w_a^2, g^3)
    opposite = _component_opposite(_c.lda_c_pw_mod, _p, _same_lda_c_pw_mod_a, _same_lda_c_pw_mod_a) * h
    return 2 * parallel_a + opposite
end

_math_shape(::MathMGGA{:vsxc_c}) = _ChannelsAndTotal()
kind(::MathMGGA{:vsxc_c}) = :correlation
