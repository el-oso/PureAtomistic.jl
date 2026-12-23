# Written by gen/convert.jl from math/mgga/cf22d_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:cf22d_x}) = Val(:cf22d_x)
_math_external(::Val{:cf22d_x}) = ()
_math_defaults(::Val{:cf22d_x}, ::Type{Float64}) = (; ax = 0.462806, gx = 0.004, omega_n = 2.5, c0 = ((0.24416116, -0.389728151, -1.829675858, 1.396044771, 2.315047133, 0.397552547), (1.082144406, -7.894560034, -3.65625303, 2.574496508, 4.031038406, 0.0), (-3.931389433, 0.333519075, -3.032270318, 3.673752289, 0.0, 0.0), (3.005997956, -6.463733874, -4.596755225, 0.0, 0.0, 0.0)), c1 = ((0.96483918, 0.363791944, 1.646506623, -3.50464155, -3.922228074), (0.843718076, 10.779373313, 2.293612669, 7.088363286, 0.0), (2.598770741, -0.088522116, 7.18080903, 0.0, 0.0)), c2 = ((-1.017514009, 1.73502031, 3.499241561, 0.922224945), (-2.21290392, 0.243080429, 17.30632184, 0.0)), c3 = (0.311402396, -3.257126009, -3.372399742))
_math_defaults(::Val{:cf22d_x}, ::Type{Float32}) = (; ax = 0.462806f0, gx = 0.004f0, omega_n = 2.5f0, c0 = ((0.24416116f0, -0.38972816f0, -1.8296759f0, 1.3960447f0, 2.315047f0, 0.39755255f0), (1.0821444f0, -7.89456f0, -3.656253f0, 2.5744965f0, 4.0310383f0, 0.0f0), (-3.9313893f0, 0.33351907f0, -3.0322704f0, 3.6737523f0, 0.0f0, 0.0f0), (3.005998f0, -6.4637337f0, -4.596755f0, 0.0f0, 0.0f0, 0.0f0)), c1 = ((0.96483916f0, 0.36379194f0, 1.6465067f0, -3.5046415f0, -3.922228f0), (0.84371805f0, 10.779373f0, 2.2936127f0, 7.088363f0, 0.0f0), (2.5987709f0, -0.088522114f0, 7.180809f0, 0.0f0, 0.0f0)), c2 = ((-1.017514f0, 1.7350203f0, 3.4992416f0, 0.92222494f0), (-2.212904f0, 0.24308042f0, 17.306322f0, 0.0f0)), c3 = (0.3114024f0, -3.257126f0, -3.3723998f0))
_math_defaults(::Val{:cf22d_x}, ::Type{BigFloat}) = (; ax = big"0.462806", gx = big"0.004", omega_n = big"2.5", c0 = ((big"0.24416116", big"-0.389728151", big"-1.829675858", big"1.396044771", big"2.315047133", big"0.397552547"), (big"1.082144406", big"-7.894560034", big"-3.656253030", big"2.574496508", big"4.031038406", big"0.0"), (big"-3.931389433", big"0.333519075", big"-3.032270318", big"3.673752289", big"0.0", big"0.0"), (big"3.005997956", big"-6.463733874", big"-4.596755225", big"0.0", big"0.0", big"0.0")), c1 = ((big"0.964839180", big"0.363791944", big"1.646506623", big"-3.504641550", big"-3.922228074"), (big"0.843718076", big"10.779373313", big"2.293612669", big"7.088363286", big"0.0"), (big"2.598770741", big"-0.088522116", big"7.180809030", big"0.0", big"0.0")), c2 = ((big"-1.017514009", big"1.735020310", big"3.499241561", big"0.922224945"), (big"-2.212903920", big"0.243080429", big"17.306321840", big"0.0")), c3 = (big"0.311402396", big"-3.257126009", big"-3.372399742"))
_math_constants(::Val{:cf22d_x}, ::Type{Float64}) = (; _c1 = 4.557799872345597, _c2 = -0.9305257363491001)
_math_constants(::Val{:cf22d_x}, ::Type{Float32}) = (; _c1 = 4.5578f0, _c2 = -0.9305257f0)
_math_constants(::Val{:cf22d_x}, ::Type{BigFloat}) = (; _c1 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c2 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:cf22d_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; omega_n) = _q
    _q1 = omega_n^2
    _q2 = omega_n^3
    return MathMGGA{:cf22d_x, _T, _P}((; _q..., _q1, _q2), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:cf22d_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2) = _math_constants(Val(:cf22d_x), _R)
    (; _q1, _q2, c0, c1, c2, c3, gx, omega_n) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    tau_s = _s.tau
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_cbrt(_u1)
                local _v_s_ = fast_div(_v2, 1 + omega_n * _v2)
                return (_math_rpow(_u1, Val(4), Val(3)), _math_rpow(_u1, Val(-8), Val(3)), _math_rpow(_u1, Val(5), Val(3)), _v_s_, _v_s_^2, _v_s_^3)
            end
        ), n_s
    )
    _v4 = _v3[1]
    _v5 = _v3[2]
    _v6 = _v3[3]
    _v_s_ = _v3[4]
    _v7 = _v3[5]
    _v8 = _v3[6]
    _v9 = sigma_s * _v5
    _g_s_ = fast_div(_v9, 1 + gx * _v9)
    g_s = gx * _g_s_
    _v10 = _c1 * _v6
    w_s = fast_div(_v10 - tau_s, _v10 + tau_s)
    F_s = _math_poly2(g_s, w_s, c0) + omega_n * (_v_s_ * _math_poly2(g_s, w_s, c1)) + _q1 * (_v7 * _math_poly2(g_s, w_s, c2)) + _q2 * (_v8 * _math_poly(w_s, c3))
    return (; energy = _c2 * (_v4 * F_s))
end

_math_shape(::MathMGGA{:cf22d_x}) = _ChannelSum()
kind(::MathMGGA{:cf22d_x}) = :exchange

@inline function _math_exchange_terms(_f::MathMGGA{:cf22d_x, _T, _P}) where {_T, _P}
    (; ax) = _f.params
    return (AttenuatedExchange{:erf, _T}(ax, 0, 0),)
end
