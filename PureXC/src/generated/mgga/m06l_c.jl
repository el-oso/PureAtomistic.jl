# Written by gen/convert.jl from math/mgga/m06l_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:m06l_c}) = Val(:m06l_c)
_math_density(::Val{:m06l_c}) = 1.0e-12
_math_external(::Val{:m06l_c}) = ()
_math_defaults(::Val{:m06l_c}, ::Type{Float64}) = (; al_opp = 0.00304966, al_par = 0.00515088, g_opp = 0.0031, g_par = 0.06, y_cut = 1.0e-10, I = (0, 1, 0, 2, 1, 0), J = (0, 0, 1, 0, 1, 2), K = (1, 2, 2, 3, 3, 3), c_opp = (0.6042374, 177.6783, -251.3252, 76.35173, -12.55699), c_par = (0.5349466, 0.539662, -31.61217, 51.49592, -29.19613), d_opp = (0.3957626, -0.5614546, 0.01403963, 0.0009831442, -0.003577176, 0.0), d_par = (0.4650534, 0.1617589, 0.1833657, 0.00046921, -0.004990573, 0.0))
_math_defaults(::Val{:m06l_c}, ::Type{Float32}) = (; al_opp = 0.00304966f0, al_par = 0.00515088f0, g_opp = 0.0031f0, g_par = 0.06f0, y_cut = 1.0f-10, I = (0, 1, 0, 2, 1, 0), J = (0, 0, 1, 0, 1, 2), K = (1, 2, 2, 3, 3, 3), c_opp = (0.6042374f0, 177.6783f0, -251.3252f0, 76.35173f0, -12.55699f0), c_par = (0.5349466f0, 0.539662f0, -31.61217f0, 51.49592f0, -29.19613f0), d_opp = (0.3957626f0, -0.5614546f0, 0.01403963f0, 0.0009831442f0, -0.003577176f0, 0.0f0), d_par = (0.4650534f0, 0.1617589f0, 0.1833657f0, 0.00046921f0, -0.004990573f0, 0.0f0))
_math_defaults(::Val{:m06l_c}, ::Type{BigFloat}) = (; al_opp = big"0.00304966", al_par = big"0.00515088", g_opp = big"0.0031", g_par = big"0.06", y_cut = big"1e-10", I = (0, 1, 0, 2, 1, 0), J = (0, 0, 1, 0, 1, 2), K = (1, 2, 2, 3, 3, 3), c_opp = (big"6.042374e-01", big"1.776783e+02", big"-2.513252e+02", big"7.635173e+01", big"-1.255699e+01"), c_par = (big"5.349466e-01", big"5.396620e-01", big"-3.161217e+01", big"5.149592e+01", big"-2.919613e+01"), d_opp = (big"3.957626e-01", big"-5.614546e-01", big"1.403963e-02", big"9.831442e-04", big"-3.577176e-03", big"0.000000e+00"), d_par = (big"4.650534e-01", big"1.617589e-01", big"1.833657e-01", big"4.692100e-04", big"-4.990573e-03", big"0.000000e+00"))
_math_file(::Val{:m06_c}) = Val(:m06l_c)
_math_density(::Val{:m06_c}) = 1.0e-12
_math_external(::Val{:m06_c}) = ()
_math_defaults(::Val{:m06_c}, ::Type{Float64}) = (; al_opp = 0.00304966, al_par = 0.00515088, g_opp = 0.0031, g_par = 0.06, y_cut = 1.0e-10, I = (0, 1, 0, 2, 1, 0), J = (0, 0, 1, 0, 1, 2), K = (1, 2, 2, 3, 3, 3), c_opp = (3.741539, 218.7098, -453.1252, 293.6479, -62.8747), c_par = (0.5094055, -1.491085, 17.23922, -38.59018, 28.45044), d_opp = (-2.741539, -0.6720113, -0.07932688, 0.001918681, -0.002032902, 0.0), d_par = (0.4905945, -0.1437348, 0.2357824, 0.001871015, -0.003788963, 0.0))
_math_defaults(::Val{:m06_c}, ::Type{Float32}) = (; al_opp = 0.00304966f0, al_par = 0.00515088f0, g_opp = 0.0031f0, g_par = 0.06f0, y_cut = 1.0f-10, I = (0, 1, 0, 2, 1, 0), J = (0, 0, 1, 0, 1, 2), K = (1, 2, 2, 3, 3, 3), c_opp = (3.741539f0, 218.7098f0, -453.1252f0, 293.6479f0, -62.8747f0), c_par = (0.5094055f0, -1.491085f0, 17.23922f0, -38.59018f0, 28.45044f0), d_opp = (-2.741539f0, -0.6720113f0, -0.07932688f0, 0.001918681f0, -0.002032902f0, 0.0f0), d_par = (0.4905945f0, -0.1437348f0, 0.2357824f0, 0.001871015f0, -0.003788963f0, 0.0f0))
_math_defaults(::Val{:m06_c}, ::Type{BigFloat}) = (; al_opp = big"0.00304966", al_par = big"0.00515088", g_opp = big"0.0031", g_par = big"0.06", y_cut = big"1e-10", I = (0, 1, 0, 2, 1, 0), J = (0, 0, 1, 0, 1, 2), K = (1, 2, 2, 3, 3, 3), c_opp = (big"3.741539e+00", big"2.187098e+02", big"-4.531252e+02", big"2.936479e+02", big"-6.287470e+01"), c_par = (big"5.094055e-01", big"-1.491085e+00", big"1.723922e+01", big"-3.859018e+01", big"2.845044e+01"), d_opp = (big"-2.741539e+00", big"-6.720113e-01", big"-7.932688e-02", big"1.918681e-03", big"-2.032902e-03", big"0.000000e+00"), d_par = (big"4.905945e-01", big"-1.437348e-01", big"2.357824e-01", big"1.871015e-03", big"-3.788963e-03", big"0.000000e+00"))
_math_file(::Val{:m06_hf_c}) = Val(:m06l_c)
_math_density(::Val{:m06_hf_c}) = 1.0e-12
_math_external(::Val{:m06_hf_c}) = ()
_math_defaults(::Val{:m06_hf_c}, ::Type{Float64}) = (; al_opp = 0.00304966, al_par = 0.00515088, g_opp = 0.0031, g_par = 0.06, y_cut = 1.0e-10, I = (0, 1, 0, 2, 1, 0), J = (0, 0, 1, 0, 1, 2), K = (1, 2, 2, 3, 3, 3), c_opp = (1.674634, 57.32017, 59.55416, -231.1007, 125.5199), c_par = (0.1023254, -2.453783, 29.1318, -34.94358, 23.15955), d_opp = (-0.6746338, -0.1534002, -0.09021521, -0.001292037, -0.0002352983, 0.0), d_par = (0.8976746, -0.234583, 0.2368173, -0.000991389, -0.01146165, 0.0))
_math_defaults(::Val{:m06_hf_c}, ::Type{Float32}) = (; al_opp = 0.00304966f0, al_par = 0.00515088f0, g_opp = 0.0031f0, g_par = 0.06f0, y_cut = 1.0f-10, I = (0, 1, 0, 2, 1, 0), J = (0, 0, 1, 0, 1, 2), K = (1, 2, 2, 3, 3, 3), c_opp = (1.674634f0, 57.32017f0, 59.55416f0, -231.1007f0, 125.5199f0), c_par = (0.1023254f0, -2.453783f0, 29.1318f0, -34.94358f0, 23.15955f0), d_opp = (-0.6746338f0, -0.1534002f0, -0.09021521f0, -0.001292037f0, -0.0002352983f0, 0.0f0), d_par = (0.8976746f0, -0.234583f0, 0.2368173f0, -0.000991389f0, -0.01146165f0, 0.0f0))
_math_defaults(::Val{:m06_hf_c}, ::Type{BigFloat}) = (; al_opp = big"0.00304966", al_par = big"0.00515088", g_opp = big"0.0031", g_par = big"0.06", y_cut = big"1e-10", I = (0, 1, 0, 2, 1, 0), J = (0, 0, 1, 0, 1, 2), K = (1, 2, 2, 3, 3, 3), c_opp = (big"1.674634e+00", big"5.732017e+01", big"5.955416e+01", big"-2.311007e+02", big"1.255199e+02"), c_par = (big"1.023254e-01", big"-2.453783e+00", big"2.913180e+01", big"-3.494358e+01", big"2.315955e+01"), d_opp = (big"-6.746338e-01", big"-1.534002e-01", big"-9.021521e-02", big"-1.292037e-03", big"-2.352983e-04", big"0.000000e+00"), d_par = (big"8.976746e-01", big"-2.345830e-01", big"2.368173e-01", big"-9.913890e-04", big"-1.146165e-02", big"0.000000e+00"))
_math_file(::Val{:m06_sx_c}) = Val(:m06l_c)
_math_density(::Val{:m06_sx_c}) = 1.0e-14
_math_external(::Val{:m06_sx_c}) = ()
_math_defaults(::Val{:m06_sx_c}, ::Type{Float64}) = (; al_opp = 0.00304966, al_par = 0.00515088, g_opp = 0.0031, g_par = 0.06, y_cut = 1.0e-10, I = (0, 1, 0, 2, 1, 0), J = (0, 0, 1, 0, 1, 2), K = (1, 2, 2, 3, 3, 3), c_opp = (0.163738167314691, -0.436481171027951, -1.90232628449712, -1.42432902881841, -0.905909137360893), c_par = (1.17575011057022, 0.658083496678423, -2.78913774852905, -1.18597601856255, 1.16439928209688), d_opp = (0.740594619832397, 0.0123306511345974, -0.0188253421850249, 0.0, 0.0, 0.000487276242162303), d_par = (0.0817322574473352, -0.0288531085759385, 0.090591773486813, 0.0, 0.0, -0.000486297499082106))
_math_defaults(::Val{:m06_sx_c}, ::Type{Float32}) = (; al_opp = 0.00304966f0, al_par = 0.00515088f0, g_opp = 0.0031f0, g_par = 0.06f0, y_cut = 1.0f-10, I = (0, 1, 0, 2, 1, 0), J = (0, 0, 1, 0, 1, 2), K = (1, 2, 2, 3, 3, 3), c_opp = (0.16373816f0, -0.43648118f0, -1.9023262f0, -1.424329f0, -0.9059091f0), c_par = (1.1757501f0, 0.6580835f0, -2.7891378f0, -1.185976f0, 1.1643993f0), d_opp = (0.7405946f0, 0.012330651f0, -0.018825343f0, 0.0f0, 0.0f0, 0.00048727624f0), d_par = (0.08173226f0, -0.02885311f0, 0.09059177f0, 0.0f0, 0.0f0, -0.0004862975f0))
_math_defaults(::Val{:m06_sx_c}, ::Type{BigFloat}) = (; al_opp = big"0.00304966", al_par = big"0.00515088", g_opp = big"0.0031", g_par = big"0.06", y_cut = big"1e-10", I = (0, 1, 0, 2, 1, 0), J = (0, 0, 1, 0, 1, 2), K = (1, 2, 2, 3, 3, 3), c_opp = (big"1.63738167314691E-01", big"-4.36481171027951E-01", big"-1.90232628449712E+00", big"-1.42432902881841E+00", big"-9.05909137360893E-01"), c_par = (big"1.17575011057022E+00", big"6.58083496678423E-01", big"-2.78913774852905E+00", big"-1.18597601856255E+00", big"1.16439928209688E+00"), d_opp = (big"7.40594619832397E-01", big"1.23306511345974E-02", big"-1.88253421850249E-02", big"0.0", big"0.0", big"4.87276242162303E-04"), d_par = (big"8.17322574473352E-02", big"-2.88531085759385E-02", big"9.05917734868130E-02", big"0.0", big"0.0", big"-4.86297499082106E-04"))
_math_file(::Val{:revm06_c}) = Val(:m06l_c)
_math_density(::Val{:revm06_c}) = 1.0e-12
_math_external(::Val{:revm06_c}) = ()
_math_defaults(::Val{:revm06_c}, ::Type{Float64}) = (; al_opp = 0.00304966, al_par = 0.00515088, g_opp = 0.0031, g_par = 0.06, y_cut = 1.0e-10, I = (0, 1, 0, 2, 1, 0), J = (0, 0, 1, 0, 1, 2), K = (1, 2, 2, 3, 3, 3), c_opp = (1.222401598, 0.6613907336, -1.884581043, -2.780360568, -3.068579344), c_par = (0.9017224575, 0.2079991827, -1.823747562, -1.384430429, -0.4423253381), d_opp = (-0.339066672, 0.003790156384, -0.02762485975, 0.0, 0.0, 0.0004076285162), d_par = (-0.14670959, -0.0001832187007, 0.0848437243, 0.0, 0.0, 0.0002280677172))
_math_defaults(::Val{:revm06_c}, ::Type{Float32}) = (; al_opp = 0.00304966f0, al_par = 0.00515088f0, g_opp = 0.0031f0, g_par = 0.06f0, y_cut = 1.0f-10, I = (0, 1, 0, 2, 1, 0), J = (0, 0, 1, 0, 1, 2), K = (1, 2, 2, 3, 3, 3), c_opp = (1.2224016f0, 0.6613907f0, -1.8845811f0, -2.7803605f0, -3.0685794f0), c_par = (0.90172243f0, 0.20799918f0, -1.8237475f0, -1.3844304f0, -0.44232532f0), d_opp = (-0.33906668f0, 0.0037901565f0, -0.02762486f0, 0.0f0, 0.0f0, 0.0004076285f0), d_par = (-0.14670959f0, -0.0001832187f0, 0.084843725f0, 0.0f0, 0.0f0, 0.00022806771f0))
_math_defaults(::Val{:revm06_c}, ::Type{BigFloat}) = (; al_opp = big"0.00304966", al_par = big"0.00515088", g_opp = big"0.0031", g_par = big"0.06", y_cut = big"1e-10", I = (0, 1, 0, 2, 1, 0), J = (0, 0, 1, 0, 1, 2), K = (1, 2, 2, 3, 3, 3), c_opp = (big"1.222401598", big"0.6613907336", big"-1.884581043", big"-2.780360568", big"-3.068579344"), c_par = (big"0.9017224575", big"0.2079991827", big"-1.823747562", big"-1.384430429", big"-0.4423253381"), d_opp = (big"-0.3390666720", big"0.003790156384", big"-0.02762485975", big"0.0", big"0.0", big"0.0004076285162"), d_par = (big"-0.1467095900", big"-0.0001832187007", big"0.08484372430", big"0.0", big"0.0", big"0.0002280677172"))
_math_file(::Val{:revm06_l_c}) = Val(:m06l_c)
_math_density(::Val{:revm06_l_c}) = 1.0e-12
_math_external(::Val{:revm06_l_c}) = ()
_math_defaults(::Val{:revm06_l_c}, ::Type{Float64}) = (; al_opp = 0.00304966, al_par = 0.00515088, g_opp = 0.0031, g_par = 0.06, y_cut = 1.0e-10, I = (0, 1, 0, 2, 1, 0), J = (0, 0, 1, 0, 1, 2), K = (1, 2, 2, 3, 3, 3), c_opp = (0.344360696, -0.557080242, -2.009821162, -1.857641887, -1.076639864), c_par = (1.227659748, 0.855201283, -3.113346677, -2.239678026, 0.354638962), d_opp = (0.4007146, 0.015796569, -0.032680984, 0.0, 0.0, 0.001260132), d_par = (-0.538821292, -0.02829603, 0.023889696, 0.0, 0.0, -0.002437902))
_math_defaults(::Val{:revm06_l_c}, ::Type{Float32}) = (; al_opp = 0.00304966f0, al_par = 0.00515088f0, g_opp = 0.0031f0, g_par = 0.06f0, y_cut = 1.0f-10, I = (0, 1, 0, 2, 1, 0), J = (0, 0, 1, 0, 1, 2), K = (1, 2, 2, 3, 3, 3), c_opp = (0.3443607f0, -0.55708027f0, -2.0098212f0, -1.8576419f0, -1.0766399f0), c_par = (1.2276597f0, 0.8552013f0, -3.1133466f0, -2.2396781f0, 0.35463896f0), d_opp = (0.4007146f0, 0.015796568f0, -0.032680985f0, 0.0f0, 0.0f0, 0.001260132f0), d_par = (-0.5388213f0, -0.02829603f0, 0.023889696f0, 0.0f0, 0.0f0, -0.002437902f0))
_math_defaults(::Val{:revm06_l_c}, ::Type{BigFloat}) = (; al_opp = big"0.00304966", al_par = big"0.00515088", g_opp = big"0.0031", g_par = big"0.06", y_cut = big"1e-10", I = (0, 1, 0, 2, 1, 0), J = (0, 0, 1, 0, 1, 2), K = (1, 2, 2, 3, 3, 3), c_opp = (big"0.344360696", big"-0.557080242", big"-2.009821162", big"-1.857641887", big"-1.076639864"), c_par = (big"1.227659748", big"0.855201283", big"-3.113346677", big"-2.239678026", big"0.354638962"), d_opp = (big"0.400714600", big"0.015796569", big"-0.032680984", big"0.0", big"0.0", big"0.001260132"), d_par = (big"-0.538821292", big"-0.028296030", big"0.023889696", big"0.0", big"0.0", big"-0.002437902"))
_math_constants(::Val{:m06l_c}, ::Type{Float64}) = (; _r1_8 = 0.125, cf = 4.557799872345597, _c2 = 3.174802103936399)
_math_constants(::Val{:m06l_c}, ::Type{Float32}) = (; _r1_8 = 0.125f0, cf = 4.5578f0, _c2 = 3.174802f0)
_math_constants(::Val{:m06l_c}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01", cf = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c2 = big"3.174802103936398949503411278544616520782986655799706019616571523650433011248446e+00")

@inline function _math_construct(::Val{:m06l_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2) = _math_constants(Val(:m06l_c), _R)
    (; g_opp, y_cut) = _q
    _q1 = (-4) * (1 / y_cut)^2
    _q2 = _c2 * g_opp
    return MathMGGA{:m06l_c, _T, _P}((; _q..., _q1, _q2), (; lda_c_pw_mod = lda_c_pw_mod(_P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:m06l_c}, _s::MathChannel)
    _c = _f.components
    _R = _math_type(_s.n)
    (; _r1_8, cf) = _math_constants(Val(:m06l_c), _R)
    (; _q1, al_par, c_par, d_par, g_par) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    tau_s = _s.tau
    _v2 = _math_through(@inline((_u1) -> (_component_same(_c.lda_c_pw_mod, _u1), _math_rpow(_u1, Val(-5), Val(3)), _math_rpow(_u1, Val(-8), Val(3)))), n_s)
    _v3 = _v2[1]
    _v4 = _v2[2]
    _v5 = _v2[3]
    hole_s = 1 - _r1_8 * fast_div(fast_div(sigma_s, n_s), tau_s)
    _v6 = tau_s * _v4
    _reg_s_ = _math_through(
        @inline(
            function (_u7)
                local _reg_s_ = _math_expm1(_q1 * _u7^2)
                return _reg_s_
            end
        ), _v6
    )
    _v8 = sigma_s * _v5
    _v10 = _math_through(
        @inline(
            function (_u9)
                local _v_s_ = fast_div(_u9, 1 + g_par * _u9)
                local v_s = g_par * _v_s_
                return _math_poly(v_s, c_par)
            end
        ), _v8
    )
    _dy_s_ = -cf + _v6
    dy_s = 2 * _dy_s_
    gam_s = 1 + al_par * (_v8 + dy_s)
    ig_s = fast_inv(gam_s)
    h_s = _math_sum(@inline((d_par, I, J, K) -> ((d_par * _math_ipow(_v8, I)) * _math_ipow(dy_s, J)) * _math_ipow(ig_s, K)), d_par, (Val(0), Val(1), Val(0), Val(2), Val(1), Val(0)), (Val(0), Val(0), Val(1), Val(0), Val(1), Val(2)), (Val(1), Val(2), Val(2), Val(3), Val(3), Val(3)))
    Epar_s = (_component_channel_of(_s, _v3) * hole_s) * (-_reg_s_ * _v10 + h_s)
    return (; energy = nothing, Epar = Epar_s, _same_lda_c_pw_mod = _v3, dy = dy_s)
end

@inline function _math_total(_f::MathMGGA{:m06l_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    (; al_opp, c_opp, d_opp, g_opp) = _f.params
    Epar_a = _a.Epar
    Epar_b = _b.Epar
    _same_lda_c_pw_mod_a = _a._same_lda_c_pw_mod
    _same_lda_c_pw_mod_b = _b._same_lda_c_pw_mod
    dy_a = _a.dy
    dy_b = _b.dy
    n_a = _p.a.n
    n_b = _p.b.n
    sigma_a = _p.a.sigma
    sigma_b = _p.b.sigma
    X2 = sigma_a * _math_rpow(n_a, Val(-8), Val(3)) + sigma_b * _math_rpow(n_b, Val(-8), Val(3))
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _vopp_ = fast_div(_u1, 1 + g_opp * _u1)
                local vopp = g_opp * _vopp_
                return _math_poly(vopp, c_opp)
            end
        ), X2
    )
    DY = dy_a + dy_b
    gopp = 1 + al_opp * (X2 + DY)
    igopp = fast_inv(gopp)
    hopp = _math_sum(@inline((d_opp, I, J, K) -> ((d_opp * _math_ipow(X2, I)) * _math_ipow(DY, J)) * _math_ipow(igopp, K)), d_opp, (Val(0), Val(1), Val(0), Val(2), Val(1), Val(0)), (Val(0), Val(0), Val(1), Val(0), Val(1), Val(2)), (Val(1), Val(2), Val(2), Val(3), Val(3), Val(3)))
    Eopp = _component_opposite(_c.lda_c_pw_mod, _p, _same_lda_c_pw_mod_a, _same_lda_c_pw_mod_b) * (_v2 + hopp)
    return Epar_a + Epar_b + Eopp
end

@inline function _math_total(_f::MathMGGA{:m06l_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c2) = _math_constants(Val(:m06l_c), _R)
    (; _q2, al_opp, c_opp, d_opp) = _f.params
    Epar_a = _a.Epar
    _same_lda_c_pw_mod_a = _a._same_lda_c_pw_mod
    dy_a = _a.dy
    n = _p.n
    sigma = _p.sigma
    _X2_ = sigma * _math_rpow(n, Val(-8), Val(3))
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _vopp_ = fast_div(_u1, 1 + _q2 * _u1)
                local vopp = _q2 * _vopp_
                return _math_poly(vopp, c_opp)
            end
        ), _X2_
    )
    X2 = _c2 * _X2_
    DY = 2 * dy_a
    gopp = 1 + al_opp * (X2 + DY)
    igopp = fast_inv(gopp)
    hopp = _math_sum(@inline((d_opp, I, J, K) -> ((d_opp * _math_ipow(X2, I)) * _math_ipow(DY, J)) * _math_ipow(igopp, K)), d_opp, (Val(0), Val(1), Val(0), Val(2), Val(1), Val(0)), (Val(0), Val(0), Val(1), Val(0), Val(1), Val(2)), (Val(1), Val(2), Val(2), Val(3), Val(3), Val(3)))
    Eopp = _component_opposite(_c.lda_c_pw_mod, _p, _same_lda_c_pw_mod_a, _same_lda_c_pw_mod_a) * (_v2 + hopp)
    return 2 * Epar_a + Eopp
end

_math_shape(::MathMGGA{:m06l_c}) = _ChannelsAndTotal()
kind(::MathMGGA{:m06l_c}) = :correlation
