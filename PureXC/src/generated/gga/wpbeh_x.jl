# Written by gen/convert.jl from math/gga/wpbeh_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:wpbeh_x}) = Val(:wpbeh_x)
_math_density(::Val{:wpbeh_x}) = 1.0e-14
_math_external(::Val{:wpbeh_x}) = (:omega,)
_math_defaults(::Val{:wpbeh_x}, ::Type{Float64}) = (; omega = 0.0)
_math_defaults(::Val{:wpbeh_x}, ::Type{Float32}) = (; omega = 0.0f0)
_math_defaults(::Val{:wpbeh_x}, ::Type{BigFloat}) = (; omega = big"0.0")
_math_constants(::Val{:wpbeh_x}, ::Type{Float64}) = (; _c1 = 0.1282782438530422, s_max = 8.572844, s_min = 1.0e-15, _c4 = 0.016455307846020558, _c5 = 1.0e-30, H1 = 0.00979681, H2 = 0.0410834, H3 = 0.18744, H4 = 0.00120824, H5 = 0.0347188, F2 = 0.4796583, F1 = 6.4753871, hD = 0.57786348, _c14 = 0.11077836568159476, _c15 = 0.779335965, _c16 = 0.463292766, _c17 = 1.48683344, _c18 = 8.1289152, _c19 = 2.3751029502456897, _c20 = 1.4880583323442536, _c21 = 0.0064, s_small = 0.08, _c23 = -0.6018022224509401, _c24 = 2.356194490192345, _c25 = 0.0262841788, _c26 = 0.07117647788, G2 = 0.08534541323, b1 = 1.455915450052607, _c29 = 2.214317600459161, _c30 = 0.2795732744265803, _c31 = 1.2795732744265804, _c32 = 1.772453850905516, _r5_2 = 2.5, _r3_2 = 1.5, _r1_2 = 0.5, _r2_3 = 0.6666666666666666, _r2_5 = 0.4, _r1_3 = 0.3333333333333333, _c33 = -0.9998624395115384, _c34 = 0.7263681328814855, _c35 = -0.5508619512137353, _c36 = 0.4859124180578005, _c37 = -0.37810500424580773, e6 = 0.246880514820192, _c39 = -0.10806268475697521, _c40 = 0.025205379093648, hA = 1.0161144, _c42 = 0.051955731, _c43 = 0.18585418, _c44 = 0.01930386525, _r1_8 = 0.125, _c45 = 0.8271339878658667, _c46 = 3.897777089720754)
_math_constants(::Val{:wpbeh_x}, ::Type{Float32}) = (; _c1 = 0.12827824f0, s_max = 8.572844f0, s_min = 1.0f-15, _c4 = 0.016455308f0, _c5 = 1.0f-30, H1 = 0.00979681f0, H2 = 0.0410834f0, H3 = 0.18744f0, H4 = 0.00120824f0, H5 = 0.0347188f0, F2 = 0.4796583f0, F1 = 6.475387f0, hD = 0.57786345f0, _c14 = 0.11077837f0, _c15 = 0.779336f0, _c16 = 0.46329278f0, _c17 = 1.4868335f0, _c18 = 8.128915f0, _c19 = 2.375103f0, _c20 = 1.4880583f0, _c21 = 0.0064f0, s_small = 0.08f0, _c23 = -0.60180223f0, _c24 = 2.3561945f0, _c25 = 0.026284179f0, _c26 = 0.07117648f0, G2 = 0.08534541f0, b1 = 1.4559155f0, _c29 = 2.2143176f0, _c30 = 0.27957326f0, _c31 = 1.2795733f0, _c32 = 1.7724539f0, _r5_2 = 2.5f0, _r3_2 = 1.5f0, _r1_2 = 0.5f0, _r2_3 = 0.6666667f0, _r2_5 = 0.4f0, _r1_3 = 0.33333334f0, _c33 = -0.99986243f0, _c34 = 0.7263681f0, _c35 = -0.55086195f0, _c36 = 0.4859124f0, _c37 = -0.378105f0, e6 = 0.24688052f0, _c39 = -0.108062685f0, _c40 = 0.02520538f0, hA = 1.0161144f0, _c42 = 0.05195573f0, _c43 = 0.18585418f0, _c44 = 0.019303866f0, _r1_8 = 0.125f0, _c45 = 0.827134f0, _c46 = 3.897777f0)
_math_constants(::Val{:wpbeh_x}, ::Type{BigFloat}) = (; _c1 = big"1.282782438530421943003109254455883701295729654143265303235955781047127363146449e-01", s_max = big"8.572844", s_min = big"1e-15", _c4 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c5 = big"1.000000000000000000000000000000000000000000000000000000000000000000000000000007e-30", H1 = big"0.00979681", H2 = big"0.0410834", H3 = big"0.187440", H4 = big"0.00120824", H5 = big"0.0347188", F2 = big"0.47965830", F1 = big"6.4753871", hD = big"0.57786348", _c14 = big"1.107783656815947517061354677088215739248468410076491955133629868658069552869391e-01", _c15 = big"7.793359650000000000000000000000000000000000000000000000000000000000000000000032e-01", _c16 = big"4.632927659999999999999999999999999999999999999999999999999999999999999999999997e-01", _c17 = big"1.48683344e+00", _c18 = big"8.128915200000000000000000000000000000000000000000000000000000000000000000000015e+00", _c19 = big"2.375102950245689571231148157285838279115840202807973245641855515517889808248146e+00", _c20 = big"1.488058332344253532096314726112504185368545807103768612856429951710365180971165e+00", _c21 = big"6.400000000000000000000000000000000000000000000000000000000000000000000000000029e-03", s_small = big"0.08", _c23 = big"-6.018022224509400394112847483314907582336540046175987806336914364913519663375964e-01", _c24 = big"2.356194490192344928846982537459627163147877049531329365731208444230862304714666e+00", _c25 = big"2.628417879999999999999999999999999999999999999999999999999999999999999999999999e-02", _c26 = big"7.11764778800000000000000000000000000000000000000000000000000000000000000000002e-02", G2 = big"0.08534541323", b1 = big"1.455915450052607", _c29 = big"2.214317600459160897631211603732808038150035074790791273108618478391803127679324e+00", _c30 = big"2.795732744265803141850956939494214430973520304406669170321766919157921588356603e-01", _c31 = big"1.279573274426580314185095693949421443097352030440666917032176691915792158835656e+00", _c32 = big"1.772453850905516027298167483341145182797549456122387128213807789852911284591025e+00", _r5_2 = big"2.5e+00", _r3_2 = big"1.5e+00", _r1_2 = big"5e-01", _r2_3 = big"6.666666666666666666666666666666666666666666666666666666666666666666666666666695e-01", _r2_5 = big"4.000000000000000000000000000000000000000000000000000000000000000000000000000009e-01", _r1_3 = big"3.333333333333333333333333333333333333333333333333333333333333333333333333333348e-01", _c33 = big"-9.998624395115383806622162486358681055645709897790053470208808940831698221183981e-01", _c34 = big"7.263681328814854999999999999999999999999999999999999999999999999999999999999961e-01", _c35 = big"-5.508619512137352826349335003661585165023690023012813735595420140429912543962839e-01", _c36 = big"4.859124180578004999999999999999999999999999999999999999999999999999999999999987e-01", _c37 = big"-3.781050042458077106996648540730681192406947037127790975429868685685157749668611e-01", e6 = big"0.246880514820192", _c39 = big"-1.080626847569752055132830021347268771810821477125580188321046845273493749858929e-01", _c40 = big"2.52053790936480000000000000000000000000000000000000000000000000000000000000001e-02", hA = big"1.0161144", _c42 = big"5.195573099999999999999999999999999999999999999999999999999999999999999999999986e-02", _c43 = big"1.8585418e-01", _c44 = big"1.93038652499999999999999999999999999999999999999999999999999999999999999999999e-02", _r1_8 = big"1.25e-01", _c45 = big"8.271339878658666888906757493970375564677149335813354934652758532175292080800457e-01", _c46 = big"3.897777089720753958963470917799856744015612295839055944812312475788660517359973e+00")

@inline function _math_construct(::Val{:wpbeh_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c46) = _math_constants(Val(:wpbeh_x), _R)
    (; omega) = _q
    _q1 = omega / _c46
    _q3 = _q1^2
    _q2 = 2 * _q3
    _q4 = 9 * _q1
    _q5 = 3 * _q3
    return MathGGA{:wpbeh_x, _T, _P}((; _q..., _q1, _q3, _q2, _q4, _q5), (;), _math_thresholds(_T, _d))
end

@inline function _wpbeh_x_channel_part1(sigma_s, n_s, s_small, _c23, _c24, _c25, _c26, G2, _c1, s_max, s_min, _c4, _c5, H1, H2, H3, H4, H5, F2, F1, hD, _c14, _c15, _c16, _c17, _c18, _c19, _c20, _c21, _q1, b1, _q2, _c29, _c30, _c31, _c32, _r5_2, _r3_2, _r1_2, _r2_3, _r2_5, _r1_3, _c33, _c34, _c35, _c36, _c37, e6, _c39, _c40)
    _v7 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _c1 * fast_sqrt(_u1)
                local _v3 = _math_min(_v2, 15)
                local S_s = _math_max(_math_select(_math_lt(_v2, 1), _v2, _math_select(_math_lt(15, _v2), s_max, _v3 - fast_log1p(_math_exp(-s_max + _v3)))), s_min)
                local S2_s = _math_select(_math_lt(_v2, 1), _math_max(_c4 * _u1, _c5), S_s^2)
                local _v4 = S2_s^2
                local hr_s = fast_div(H1 + H2 * S2_s, 1 + H3 * _v4 + H4 * (_v4 * S_s) + H5 * S2_s^3)
                local sH_s = _v4 * hr_s
                local _v5 = S2_s * (F2 + F1 * (S2_s * hr_s))
                local _CF_s_ = 1 + _v5
                local lam_s = hD + sH_s
                local _v6 = _math_rpow(lam_s, Val(7), Val(2))
                local ga_s = _c14 * fast_div(-_c15 - _c16 * (_CF_s_ * lam_s) - _c17 * lam_s^2 + _c18 * lam_s^3, _v6) - _c19 * _math_erfcx(_c20 * (S2_s * fast_sqrt(hr_s)))
                local _gb_s_ = fast_div(_math_max(S2_s, _c21), _v6)
                return (sH_s, _v5, S2_s * _math_select(_math_lt(s_small, S_s), _c23 * fast_div(_c24 + ga_s, _gb_s_), -_c25 - _c26 * S2_s + G2 * _v4))
            end
        ), sigma_s * _math_rpow(n_s, Val(-8), Val(3))
    )
    sH_s = _v7[1]
    _v8 = _v7[2]
    _v9 = _v7[3]
    _nu_s_ = fast_invcbrt(n_s)
    nu_s = _q1 * _nu_s_
    _v10 = _math_rpow(n_s, Val(-2), Val(3))
    nm_s = _math_min(nu_s, 14)
    _v11 = b1 * nm_s^2
    _za_s_ = sH_s + _math_select(_math_lt(14, nu_s), _q2 * _v10, _v11)
    _v15 = _math_through(
        @inline(
            function (_u12)
                local za_s = _c29 * _u12
                local sm_s = _math_min(za_s, 1)
                local _v13 = _math_expint_regular(sm_s)
                local em_s = _math_expm1(sm_s)
                local ls_s = fast_log(sm_s)
                local la_s = _math_max(za_s, 1)
                local D8_s = la_s * _math_expint_e4x(la_s)
                local D6_s = 1 - 3 * fast_div(D8_s, la_s)
                local D4_s = 1 - 2 * fast_div(D6_s, la_s)
                local D2_s = 1 - fast_div(D4_s, la_s)
                local lg_s = _math_select(_math_lt(za_s, 1), _v13 - em_s * ls_s, fast_div(D2_s, la_s)) - fast_log1p(_math_select(_math_lt(za_s, 1), _c30 + sm_s, fast_div(_c31, la_s)))
                local _v14 = 1 + em_s
                local U1_s = _c32 * (fast_sqrt(sm_s) * _v14) - sm_s * _math_expint_entire(sm_s)
                local D7_s = la_s * _math_expint_e72x(la_s)
                local D5_s = 1 - _r5_2 * fast_div(D7_s, la_s)
                local D3_s = 1 - _r3_2 * fast_div(D5_s, la_s)
                local D1_s = 1 - _r1_2 * fast_div(D3_s, la_s)
                local R1_s = _math_select(_math_lt(za_s, 1), U1_s, D1_s)
                local U2_s = sm_s * (_v13 - _v14 * ls_s)
                local R2_s = _math_select(_math_lt(za_s, 1), U2_s, D2_s)
                local _U3_s_ = sm_s * (1 - U1_s)
                local U3_s = 2 * _U3_s_
                local R3_s = _math_select(_math_lt(za_s, 1), U3_s, D3_s)
                local U4_s = sm_s * (1 - U2_s)
                local R4_s = _math_select(_math_lt(za_s, 1), U4_s, D4_s)
                local _U5_s_ = sm_s * (1 - U3_s)
                local U5_s = _r2_3 * _U5_s_
                local R5_s = _math_select(_math_lt(za_s, 1), U5_s, D5_s)
                local _U6_s_ = sm_s * (1 - U4_s)
                local U6_s = _r1_2 * _U6_s_
                local R6_s = _math_select(_math_lt(za_s, 1), U6_s, D6_s)
                local _U7_s_ = sm_s * (1 - U5_s)
                local U7_s = _r2_5 * _U7_s_
                local R7_s = _math_select(_math_lt(za_s, 1), U7_s, D7_s)
                local _U8_s_ = sm_s * (1 - U6_s)
                local U8_s = _r1_3 * _U8_s_
                local R8_s = _math_select(_math_lt(za_s, 1), U8_s, D8_s)
                return (lg_s, R1_s, R2_s, R3_s, R4_s, R5_s, R6_s, R7_s, R8_s)
            end
        ), _za_s_
    )
    lg_s = _v15[1]
    R1_s = _v15[2]
    R2_s = _v15[3]
    R3_s = _v15[4]
    R4_s = _v15[5]
    R5_s = _v15[6]
    R6_s = _v15[7]
    R7_s = _v15[8]
    R8_s = _v15[9]
    et1_s = sH_s + _v11
    p_s = fast_div(nm_s, fast_sqrt(hD + et1_s))
    psum_s = _math_poly(p_s, (0, _c33, _c34, _c35, _c36, _c37, e6, _c39, _c40))
    g_s = fast_div(nm_s, fast_sqrt(et1_s))
    return (sH_s, _v8, _v9, _nu_s_, nu_s, _v10, lg_s, R1_s, R2_s, R3_s, R4_s, R5_s, R6_s, R7_s, R8_s, psum_s, g_s)
end
@inline function _wpbeh_x_channel_part2(g_s, _c33, R1_s, _c34, R2_s, _c35, R3_s, _c36, R4_s, _c37, R5_s, e6, R6_s, _c39, R7_s, _c40, R8_s, _r1_2, lg_s, nu_s, psum_s, hA, hD, sH_s, _q3, _v10, _v8, _nu_s_, _q1, _c42, _v9, _c43, _c44, _r1_8, _q4, _q5)
    lsum_s = _m06_poly((0, _c33 * R1_s, _c34 * R2_s, _c35 * R3_s, _c36 * R4_s, _c37 * R5_s, e6 * R6_s, _c39 * R7_s, _c40 * R8_s), g_s)
    _core_s_ = _r1_2 * lg_s + _math_select(_math_lt(14, nu_s), 0, psum_s - lsum_s)
    core_s = hA * _core_s_
    lam_s = hD + sH_s
    _v16 = lam_s + _q3 * _v10
    rl_s = fast_sqrt(_v16)
    _v17 = rl_s * (rl_s + nu_s)
    w_s = fast_inv(_v17)
    _CF_s_ = 1 + _v8
    _chi_s_ = fast_div(_nu_s_, rl_s)
    chi_s = _q1 * _chi_s_
    EG_s = -_c42 + _v9
    gauss_s = -_c43 * w_s - _c44 * ((_CF_s_ * fast_inv(_v17^2)) * (2 + chi_s)) + _r1_8 * ((EG_s * fast_inv(_v17^3)) * (8 + _q4 * _chi_s_ + _q5 * fast_div(_v10, _v16)))
    return (core_s, gauss_s)
end
@inline function _math_channel(_f::MathGGA{:wpbeh_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; F1, F2, G2, H1, H2, H3, H4, H5, _c1, _c14, _c15, _c16, _c17, _c18, _c19, _c20, _c21, _c23, _c24, _c25, _c26, _c29, _c30, _c31, _c32, _c33, _c34, _c35, _c36, _c37, _c39, _c4, _c40, _c42, _c43, _c44, _c45, _c5, _r1_2, _r1_3, _r1_8, _r2_3, _r2_5, _r3_2, _r5_2, b1, e6, hA, hD, s_max, s_min, s_small) = _math_constants(Val(:wpbeh_x), _R)
    (; _q1, _q2, _q3, _q4, _q5) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    (sH_s, _v8, _v9, _nu_s_, nu_s, _v10, lg_s, R1_s, R2_s, R3_s, R4_s, R5_s, R6_s, R7_s, R8_s, psum_s, g_s) = _wpbeh_x_channel_part1(sigma_s, n_s, s_small, _c23, _c24, _c25, _c26, G2, _c1, s_max, s_min, _c4, _c5, H1, H2, H3, H4, H5, F2, F1, hD, _c14, _c15, _c16, _c17, _c18, _c19, _c20, _c21, _q1, b1, _q2, _c29, _c30, _c31, _c32, _r5_2, _r3_2, _r1_2, _r2_3, _r2_5, _r1_3, _c33, _c34, _c35, _c36, _c37, e6, _c39, _c40)
    (core_s, gauss_s) = _wpbeh_x_channel_part2(g_s, _c33, R1_s, _c34, R2_s, _c35, R3_s, _c36, R4_s, _c37, R5_s, e6, R6_s, _c39, R7_s, _c40, R8_s, _r1_2, lg_s, nu_s, psum_s, hA, hD, sH_s, _q3, _v10, _v8, _nu_s_, _q1, _c42, _v9, _c43, _c44, _r1_8, _q4, _q5)
    return (; energy = _c45 * (_math_rpow(n_s, Val(4), Val(3)) * (core_s + gauss_s)))
end

_math_shape(::MathGGA{:wpbeh_x}) = _ChannelSum()
kind(::MathGGA{:wpbeh_x}) = :exchange
