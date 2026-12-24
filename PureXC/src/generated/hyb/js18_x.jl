# Written by gen/convert.jl from math/hyb/js18_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:js18_x}) = Val(:js18_x)
_math_density(::Val{:js18_x}) = 1.0e-14
_math_external(::Val{:js18_x}) = (:a0, :omega)
_math_defaults(::Val{:js18_x}, ::Type{Float64}) = (; a0 = 0.1, beta = 79.873, lambda = 0.6866, omega = 0.33)
_math_defaults(::Val{:js18_x}, ::Type{Float32}) = (; a0 = 0.1f0, beta = 79.873f0, lambda = 0.6866f0, omega = 0.33f0)
_math_defaults(::Val{:js18_x}, ::Type{BigFloat}) = (; a0 = big"0.1", beta = big"79.873", lambda = big"0.6866", omega = big"0.33")
_math_constants(::Val{:js18_x}, ::Type{Float64}) = (; _r1_8 = 0.125, _r10_81 = 0.12345679012345678, _c1 = 0.0011286219373127955, _c2 = 0.21940410461360743, _c3 = 0.02742551307670093, _c4 = 0.0030472792307445476, _r7_9 = 0.7777777777777778, _r9_20 = 0.45, _c5 = 0.010970205230680371, _c6 = 0.016455307846020558, _r146_2025 = 0.07209876543209877, _r73_675 = 0.10814814814814815, _c7 = 15.19266624115199, tiny = 1.0e-60, _c9 = 7.795554179441508, _c10 = 11.51871549221439, _r1_2 = 0.5, _c11 = 2.303743098442878, _c12 = 4.0315504222750365, _c13 = 0.9305257363491001)
_math_constants(::Val{:js18_x}, ::Type{Float32}) = (; _r1_8 = 0.125f0, _r10_81 = 0.12345679f0, _c1 = 0.001128622f0, _c2 = 0.2194041f0, _c3 = 0.027425513f0, _c4 = 0.0030472793f0, _r7_9 = 0.7777778f0, _r9_20 = 0.45f0, _c5 = 0.010970205f0, _c6 = 0.016455308f0, _r146_2025 = 0.07209876f0, _r73_675 = 0.10814815f0, _c7 = 15.192666f0, tiny = 0.0f0, _c9 = 7.795554f0, _c10 = 11.518716f0, _r1_2 = 0.5f0, _c11 = 2.3037431f0, _c12 = 4.0315504f0, _c13 = 0.9305257f0)
_math_constants(::Val{:js18_x}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01", _r10_81 = big"1.234567901234567901234567901234567901234567901234567901234567901234567901234566e-01", _c1 = big"1.128621937312795439444306241180902193528636377346698112544473190318708749829583e-03", _c2 = big"2.194041046136074334279731332855673864219669117561981130786455881979569809668721e-01", _c3 = big"2.742551307670092917849664166069592330274586396952476413483069852474462262085901e-02", _c4 = big"3.047279230744547686499626851188435922527318218836084903870077613860513624539875e-03", _r7_9 = big"7.777777777777777777777777777777777777777777777777777777777777777777777777777739e-01", _r9_20 = big"4.499999999999999999999999999999999999999999999999999999999999999999999999999983e-01", _c5 = big"1.097020523068037167139865666427836932109834558780990565393227940989784904834363e-02", _c6 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _r146_2025 = big"7.209876543209876543209876543209876543209876543209876543209876543209876543209845e-02", _r73_675 = big"1.081481481481481481481481481481481481481481481481481481481481481481481481481477e-01", _c7 = big"1.519266624115199045762721253199768452838493793966691364908677624581394167660194e+01", tiny = big"1e-60", _c9 = big"7.795554179441507917926941835599713488031224591678111889624624951577321034719946e+00", _c10 = big"1.151871549221439025496858949749228778715326286720040093662889338039274150076075e+01", _r1_2 = big"5e-01", _c11 = big"2.303743098442878050993717899498457557430652573440080187325778676078548300152171e+00", _c12 = big"4.03155042227503658923900632412230072550364200352014032782011268313745952526629e+00", _c13 = big"9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:js18_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c10, _c11, _c12, _c13, _c6, _c7, _c9, _r1_2, tiny) = _math_constants(Val(:js18_x), _R)
    (; a0, beta, lambda, omega) = _q
    _q6 = _c7 / max(omega, tiny)^2
    _q3 = max(omega, tiny) / _c9
    _q1 = _c10 * (2 * lambda - 1)^2 / 27
    _q2 = beta * (_c6 * (2 * lambda - 1)^2)^2
    _q4 = 3 * (lambda^2 - lambda + _r1_2)
    _q5 = _c11 * (2 * lambda - 1)^2 / 27
    _q7 = _c12 * (2 * lambda - 1)^2 / 54
    _q8 = _c13 * a0
    return MathMGGA{:js18_x, _T, _P}((; _q..., _q6, _q3, _q1, _q2, _q4, _q5, _q7, _q8), (; tm_x = _math_build(Val(:tm_x), _P, _P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _js18_x_channel_part1(sigma_s, n_s, tau_s, _r1_8, _r10_81, _c1, _q1, _q2, _q3, _c2, _c3, _q4, _c4, _q5, _q6, _r7_9, _q7, _r9_20, _c5, _c6, _r146_2025, _r73_675)
    _v1 = fast_div(sigma_s, n_s)
    _v4 = _math_through(
        @inline(
            function (_u2)
                local zc_s = _math_min(_r1_8 * _u2, 1)
                local _v3 = zc_s^3
                local w_s = fast_div(zc_s^2 + 3 * _v3, (1 + _v3)^2)
                return (w_s, zc_s)
            end
        ), fast_div(_v1, tau_s)
    )
    w_s = _v4[1]
    zc_s = _v4[2]
    _a_loc_s_ = fast_invcbrt(n_s)
    _p_s_ = sigma_s * _math_rpow(n_s, Val(-8), Val(3))
    _v7 = _math_through(
        @inline(
            function (_u5)
                local _v6 = 1 + _q1 * _u5 + _q2 * _u5^2
                local f0_s = _math_rpow(_v6, Val(1), Val(10))
                return (f0_s, _math_rpow(_v6, Val(2), Val(5)), (_r10_81 + _c1 * _u5) * _u5)
            end
        ), _p_s_
    )
    f0_s = _v7[1]
    _v8 = _v7[2]
    _v9 = _v7[3]
    _a_dme_s_ = fast_div(_a_loc_s_, f0_s)
    a_dme_s = _q3 * _a_dme_s_
    j1_s = attenuation_erf_scaled(a_dme_s)
    _v10 = _c2 * ((tau_s - _r1_8 * _v1) * _math_rpow(n_s, Val(-5), Val(3)))
    trel_s = _v10 + _c3 * _p_s_
    _v11 = -1 + trel_s
    G_s = _q4 * (_v11 - _c4 * _p_s_) - _v11 + _q5 * _p_s_
    j2_s = attenuation_j2(a_dme_s)
    j3_s = attenuation_j3(a_dme_s)
    dme_s = _q6 * (_math_rpow(n_s, Val(2), Val(3)) * j1_s) + _r7_9 * fast_div(G_s * j2_s, _v8) + _q7 * fast_div(_p_s_ * j3_s, _v8)
    a_loc_s = _q3 * _a_loc_s_
    jloc_s = attenuation_erf(a_loc_s)
    qt_s = _r9_20 * (-1 + _v10) + _c5 * _p_s_
    _v12 = _c6 * _v9 + _r146_2025 * qt_s^2 - _r73_675 * ((qt_s * zc_s) * (1 - zc_s))
    return (w_s, dme_s, jloc_s, _v12)
end
@inline function _js18_x_channel_part2(_v12, w_s, dme_s, jloc_s)
    fsc_s = _math_rpow0(1 + 10 * _v12, Val(1), Val(10))
    Fnear_s = w_s * dme_s + ((1 - w_s) * jloc_s) * fsc_s
    return Fnear_s
end
@inline function _math_channel(_f::MathMGGA{:js18_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3, _c4, _c5, _c6, _r10_81, _r146_2025, _r1_8, _r73_675, _r7_9, _r9_20) = _math_constants(Val(:js18_x), _R)
    (; _q1, _q2, _q3, _q4, _q5, _q6, _q7, _q8) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    tau_s = _s.tau
    (w_s, dme_s, jloc_s, _v12) = _js18_x_channel_part1(sigma_s, n_s, tau_s, _r1_8, _r10_81, _c1, _q1, _q2, _q3, _c2, _c3, _q4, _c4, _q5, _q6, _r7_9, _q7, _r9_20, _c5, _c6, _r146_2025, _r73_675)
    Fnear_s = _js18_x_channel_part2(_v12, w_s, dme_s, jloc_s)
    return (; energy = _q8 * (_math_rpow(n_s, Val(4), Val(3)) * Fnear_s))
end

@inline function _math_total(_f::MathMGGA{:js18_x}, _p::MathPoint, _a, _b)
    _c = _f.components
    n = _p.n
    return n * _component_per_particle(_c.tm_x, _p)
end

@inline function _math_total(_f::MathMGGA{:js18_x}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    n = _p.n
    return n * _component_per_particle(_c.tm_x, _p)
end

_math_shape(::MathMGGA{:js18_x}) = _ChannelsAndTotal()
kind(::MathMGGA{:js18_x}) = :exchange

@inline function _math_exchange_terms(_f::MathMGGA{:js18_x, _T, _P}) where {_T, _P}
    (; a0, omega) = _f.params
    return (AttenuatedExchange{:erf, _T}(0, a0, omega),)
end
