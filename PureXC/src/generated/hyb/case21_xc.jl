# Written by gen/convert.jl from math/hyb/case21_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:case21_xc}) = Val(:case21_xc)
_math_external(::Val{:case21_xc}) = ()
_math_defaults(::Val{:case21_xc}, ::Type{Float64}) = (; a0 = 0.25, beta = 0.06672455060314922, kappa = 0.804, mu = 0.2195149727645171, cc = (1.14597, 0.998463, 0.860252, 0.730431, 0.597762, 0.457063, 0.30876, 0.155654, 7.45555e-5, -0.1559416), cx = (0.889402, 0.997849, 1.11912, 1.24555, 1.35175, 1.4474, 1.54252, 1.63761, 1.73269, 1.82777), node = (0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0))
_math_defaults(::Val{:case21_xc}, ::Type{Float32}) = (; a0 = 0.25f0, beta = 0.06672455f0, kappa = 0.804f0, mu = 0.21951497f0, cc = (1.14597f0, 0.998463f0, 0.860252f0, 0.730431f0, 0.597762f0, 0.457063f0, 0.30876f0, 0.155654f0, 7.45555f-5, -0.1559416f0), cx = (0.889402f0, 0.997849f0, 1.11912f0, 1.24555f0, 1.35175f0, 1.4474f0, 1.54252f0, 1.63761f0, 1.73269f0, 1.82777f0), node = (0.0f0, 1.0f0, 2.0f0, 3.0f0, 4.0f0, 5.0f0, 6.0f0, 7.0f0, 8.0f0, 9.0f0))
_math_defaults(::Val{:case21_xc}, ::Type{BigFloat}) = (; a0 = big"0.25", beta = big"0.06672455060314922", kappa = big"0.804", mu = big"0.2195149727645171", cc = (big"1.14597", big"0.998463", big"0.860252", big"0.730431", big"0.597762", big"0.457063", big"0.30876", big"0.155654", big"0.0000745555", big"-0.1559416"), cx = (big"0.889402", big"0.997849", big"1.11912", big"1.24555", big"1.35175", big"1.4474", big"1.54252", big"1.63761", big"1.73269", big"1.82777"), node = (big"0.0", big"1.0", big"2.0", big"3.0", big"4.0", big"5.0", big"6.0", big"7.0", big"8.0", big"9.0"))
_math_constants(::Val{:case21_xc}, ::Type{Float64}) = (; _r1_6 = 0.16666666666666666, _c1 = 0.5, _c2 = 0.016455307846020558, _c3 = 0.1151871549221439, _c4 = -0.9305257363491001, _c5 = 0.03173410304885185, _c6 = 0.22213872134196297, _c7 = 0.0634682060977037, _c8 = 0.44427744268392594)
_math_constants(::Val{:case21_xc}, ::Type{Float32}) = (; _r1_6 = 0.16666667f0, _c1 = 0.5f0, _c2 = 0.016455308f0, _c3 = 0.11518715f0, _c4 = -0.9305257f0, _c5 = 0.0317341f0, _c6 = 0.22213872f0, _c7 = 0.0634682f0, _c8 = 0.44427744f0)
_math_constants(::Val{:case21_xc}, ::Type{BigFloat}) = (; _r1_6 = big"1.666666666666666666666666666666666666666666666666666666666666666666666666666674e-01", _c1 = big"5e-01", _c2 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c3 = big"1.151871549221439025496858949749228778715326286720040093662889338039274150076072e-01", _c4 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c5 = big"3.173410304885185210123081254660810904641021622420420402715131329636004203250629e-02", _c6 = big"2.22138721341962964708615687826256763324871513569429428190059193074520294227544e-01", _c7 = big"6.346820609770370420246162509321621809282043244840840805430262659272008406501258e-02", _c8 = big"4.44277442683925929417231375652513526649743027138858856380118386149040588455088e-01")

@inline function _math_construct(::Val{:case21_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2, _c3, _c4, _c5, _c6, _c7, _c8) = _math_constants(Val(:case21_xc), _R)
    (; a0, beta, mu) = _q
    _q1 = _c2 * mu
    _q2 = _c3 * mu
    _q3 = _c4 * (1 - a0)
    _q4 = _c5 * beta
    _q5 = _c6 * beta
    _q6 = _c7 * beta
    _q7 = _c8 * beta
    return MathGGA{:case21_xc, _T, _P}((; _q..., _q1, _q2, _q3, _q4, _q5, _q6, _q7), (; lda_c_pw_mod = lda_c_pw_mod(_P)), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:case21_xc}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _r1_6) = _math_constants(Val(:case21_xc), _R)
    (; _q1, _q2, _q3, cx, kappa, node) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    Fx_s = _math_through(
        @inline(
            function (_u1)
                local _v_s_ = fast_div(_u1, kappa + _q1 * _u1)
                local _v2 = 1 + _q2 * _v_s_
                local Fx_s = _math_sum(
                    @inline(
                        function (cx, node)
                            local _v3 = -_math_abs(_v2 - node)
                            local _v4 = _r1_6 * (cx * (_math_max(2 + _v3, 0)^3 - 4 * _math_max(1 + _v3, 0)^3))
                            return _v4
                        end
                    ), cx, node
                )
                return Fx_s
            end
        ), sigma_s * _math_rpow(n_s, Val(-8), Val(3))
    )
    return (; energy = _q3 * (_math_rpow(n_s, Val(4), Val(3)) * Fx_s))
end

@inline function _math_total(_f::MathGGA{:case21_xc}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _r1_6) = _math_constants(Val(:case21_xc), _R)
    (; _q4, _q5, cc, node) = _f.params
    _z = _p.z
    n = _p.n
    sigma_a = _p.a.sigma
    sigma_b = _p.b.sigma
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _u1_upf = _u1.upf
                local _u1_umf = _u1.umf
                local _v2 = _math_rpow(_u1_upf, Val(2), Val(3)) + _math_rpow(_u1_umf, Val(2), Val(3))
                return (_v2^3, _v2^2)
            end
        ), _z
    )
    _v4 = _v3[1]
    _v5 = _v3[2]
    _h_ = _v4 * fast_div((fast_sqrt(sigma_a) + fast_sqrt(sigma_b))^2, _v5 * _math_rpow(n, Val(7), Val(3)))
    h = _q4 * _h_
    _v6 = _component_per_particle(_c.lda_c_pw_mod, _p)
    _w_ = fast_div(_h_, h - _v6)
    Fc = _math_through(
        @inline(
            function (_u7)
                local _v8 = 1 + _q5 * _u7
                local Fc = _math_sum(
                    @inline(
                        function (cc, node)
                            local _v9 = -_math_abs(_v8 - node)
                            local _v10 = _r1_6 * (cc * (_math_max(2 + _v9, 0)^3 - 4 * _math_max(1 + _v9, 0)^3))
                            return _v10
                        end
                    ), cc, node
                )
                return Fc
            end
        ), _w_
    )
    return n * (Fc * _v6)
end

@inline function _math_total(_f::MathGGA{:case21_xc}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1, _r1_6) = _math_constants(Val(:case21_xc), _R)
    (; _q6, _q7, cc, node) = _f.params
    n = _p.n
    sigma = _p.sigma
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _c1 * fast_sqrt(_u1)
                return (_v2 + _v2)^2
            end
        ), sigma
    )
    _h_ = _v3 * _math_rpow(n, Val(-7), Val(3))
    h = _q6 * _h_
    _v4 = _component_per_particle(_c.lda_c_pw_mod, _p)
    _w_ = fast_div(_h_, h - _v4)
    Fc = _math_through(
        @inline(
            function (_u5)
                local _v6 = 1 + _q7 * _u5
                local Fc = _math_sum(
                    @inline(
                        function (cc, node)
                            local _v7 = -_math_abs(_v6 - node)
                            local _v8 = _r1_6 * (cc * (_math_max(2 + _v7, 0)^3 - 4 * _math_max(1 + _v7, 0)^3))
                            return _v8
                        end
                    ), cc, node
                )
                return Fc
            end
        ), _w_
    )
    return n * (Fc * _v4)
end

_math_shape(::MathGGA{:case21_xc}) = _ChannelsAndTotal()
kind(::MathGGA{:case21_xc}) = :exchange_correlation

@inline function _math_exchange_terms(_f::MathGGA{:case21_xc, _T, _P}) where {_T, _P}
    (; a0) = _f.params
    return (AttenuatedExchange{:erf, _T}(a0, 0, 0),)
end
