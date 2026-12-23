# Written by gen/convert.jl from math/gga/ft97_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:ft97_c}) = Val(:ft97_c)
_math_density(::Val{:ft97_c}) = 1.0e-14
_math_external(::Val{:ft97_c}) = ()
_math_defaults(::Val{:ft97_c}, ::Type{Float64}) = (;)
_math_defaults(::Val{:ft97_c}, ::Type{Float32}) = (;)
_math_defaults(::Val{:ft97_c}, ::Type{BigFloat}) = (;)
_math_constants(::Val{:ft97_c}, ::Type{Float64}) = (; k0 = 1.291551074, k1 = 0.349064173, _c3 = -0.05683671053580831, h0 = 1.200801774, h1 = 0.859614445, _c6 = -0.8579886777788441, _c7 = 0.812904345, _c8 = -0.5416509560827845, _c9 = -0.38483473155912656, _c10 = 0.7395908974809453, _c11 = 1.0751728603121131, _c12 = 0.06936084891727405, _c13 = 0.00043891592976356996, _c14 = -0.00043891592976356996, _c15 = 0.044732290264799475, _c16 = -0.044732290264799475, _c17 = 0.09505299311782149, den_min = 1.0e-60, _c19 = 0.012858083562261272, _c20 = 0.11339348994656295, _c21 = 77.7720875088275, _c22 = 0.025716167124522543, C0 = 0.015545345434827447, _c24 = 0.24818238425988326, _r1_2 = 0.5)
_math_constants(::Val{:ft97_c}, ::Type{Float32}) = (; k0 = 1.2915511f0, k1 = 0.34906417f0, _c3 = -0.05683671f0, h0 = 1.2008017f0, h1 = 0.85961443f0, _c6 = -0.85798866f0, _c7 = 0.81290436f0, _c8 = -0.54165095f0, _c9 = -0.38483474f0, _c10 = 0.7395909f0, _c11 = 1.0751729f0, _c12 = 0.06936085f0, _c13 = 0.00043891594f0, _c14 = -0.00043891594f0, _c15 = 0.04473229f0, _c16 = -0.04473229f0, _c17 = 0.095052995f0, den_min = 0.0f0, _c19 = 0.0128580835f0, _c20 = 0.11339349f0, _c21 = 77.77209f0, _c22 = 0.025716167f0, C0 = 0.015545346f0, _c24 = 0.24818239f0, _r1_2 = 0.5f0)
_math_constants(::Val{:ft97_c}, ::Type{BigFloat}) = (; k0 = big"1.291551074", k1 = big"0.349064173", _c3 = big"-5.683671053580831530091556153696239455808795425255421368148921462792682340960402e-02", h0 = big"1.200801774", h1 = big"0.859614445", _c6 = big"-8.579886777788440920259594786196622156480877440932769745466654535703982071002981e-01", _c7 = big"8.129043449999999999999999999999999999999999999999999999999999999999999999999978e-01", _c8 = big"-5.416509560827844975074011977811873918869941764337056615775777615044171600334765e-01", _c9 = big"-3.848347315591265829009327763367651103887188962429795909707867343141382089439326e-01", _c10 = big"7.395908974809453081378112807150349007740562660145693909292323407067743193516288e-01", _c11 = big"1.075172860312113126888489366436847686307362118576372427906909112890768823176065e+00", _c12 = big"6.936084891727404447246492870014224418137417629814033183463299005395627357330232e-02", _c13 = big"4.389159297635699359853048879301130770084311079443886524304013107381711550641915e-04", _c14 = big"-4.389159297635699359853048879301130770084311079443886524304013107381711550641915e-04", _c15 = big"4.473229026479947727181429519281279772247221076573090097163831132989339707633933e-02", _c16 = big"-4.473229026479947727181429519281279772247221076573090097163831132989339707633933e-02", _c17 = big"9.505299311782149408010523406126102589750044596183494613088979360037235197922757e-02", den_min = big"1e-60", _c19 = big"1.285808356226127210147439448421395246184233763963234663197009810856495002147228e-02", _c20 = big"1.133934899465629468614947641001547804002838870417835988092160904615099739398812e-01", _c21 = big"7.777208750882749343735507257260006400062548467369428557923343178317386575548591e+01", _c22 = big"2.571616712452254420294878896842790492368467527926469326394019621712990004294457e-02", C0 = big"1.554534543482744751747043185636531463574112111449200373408732683296173981263347e-02", _c24 = big"2.48182384259883272875514036328152950391128986168945052924648994571379134733143e-01", _r1_2 = big"5e-01")

@inline function _math_construct(::Val{:ft97_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathGGA{:ft97_c, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:ft97_c}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; C0, _c10, _c11, _c12, _c13, _c14, _c15, _c16, _c17, _c19, _c20, _c21, _c22, _c24, _c3, _c6, _c7, _c8, _c9, den_min, h0, h1, k0, k1) = _math_constants(Val(:ft97_c), _R)
    n_s = _s.n
    sigma_s = _s.sigma
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _r_s_ = fast_invcbrt(_u1)
                local kopp_s = k0 - k1 * (1 - _math_exp(_c3 * _math_rpow(_u1, Val(-4), Val(15))))
                local _v2 = _math_rpow(_u1, Val(-1), Val(6))
                local kpar_s = h0 + h1 * (1 - _math_exp(_c6 * _v2)) - _c7 * (1 - _math_exp(_c8 * _math_rpow(_u1, Val(-2), Val(15))))
                local damp_s = _math_exp(_c9 * fast_div(_r_s_, _c10 * _v2 + _c11 * _r_s_)^2)
                return (_r_s_, kopp_s^2, _math_rpow(_u1, Val(-8), Val(3)), fast_cbrt(_u1), kpar_s^2, damp_s)
            end
        ), n_s
    )
    _r_s_ = _v3[1]
    _v4 = _v3[2]
    _v5 = _v3[3]
    _v6 = _v3[4]
    _v7 = _v3[5]
    damp_s = _v3[6]
    _G_s_ = sigma_s * _v5
    _v10 = _math_through(
        @inline(
            function (_u8)
                local _v9 = _u8^2
                return (((1 + _c12 * _u8 + _c13 * _v9) * _math_exp(_c14 * _v9))^2, ((1 + _c15 * _v9) * _math_exp(_c16 * _v9))^2)
            end
        ), _G_s_
    )
    _v11 = _v10[1]
    _v12 = _v10[2]
    _v13 = _G_s_ * _v6
    _mopp_s_ = fast_div(_r_s_, _math_max(_v4 * fast_div(_v11, 1 + _c17 * _v13), den_min))
    eopp_s = _math_through(
        @inline(
            function (_u14)
                local mopp_s = _c19 * _u14
                local eopp_s = _math_branch(
                    _math_lt(mopp_s, 10000000), @inline(
                        function ()
                            local hopp_s = _math_branch(
                                _math_lt(10, mopp_s), @inline(
                                    function ()
                                        local _v15 = _c20 * fast_sqrt(_u14) + mopp_s
                                        local qopp_s = fast_div(3 + 2 * _v15, 3 + 6 * _v15)
                                        local _v16 = fast_inv(30 + mopp_s - fast_div(240, 32 + mopp_s - fast_div(272, 34 + mopp_s)))
                                        local _v17 = 24 + mopp_s - fast_div(156, 26 + mopp_s - fast_div(182, 28 + mopp_s - 210 * _v16))
                                        local _v18 = fast_div(-90, 20 + mopp_s - fast_div(110, 22 + mopp_s - fast_div(132, _v17)))
                                        local _v19 = 14 + mopp_s - fast_div(56, 16 + mopp_s - fast_div(72, 18 + mopp_s + _v18))
                                        local _v20 = fast_div(-20, 10 + mopp_s - fast_div(30, 12 + mopp_s - fast_div(42, _v19)))
                                        local _v21 = 4 + mopp_s - fast_div(6, 6 + mopp_s - fast_div(12, 8 + mopp_s + _v20))
                                        local _topp_s_ = fast_div(_u14, 2 + mopp_s - fast_div(2, _v21))
                                        return _c21 * fast_div(-1 + _c22 * (qopp_s * _topp_s_) + fast_div(_topp_s_, _u14), _u14)
                                    end
                                ), @inline(
                                    function ()
                                        local _v22 = _math_min(mopp_s, 10)
                                        local _v23 = fast_sqrt(_v22) + _v22
                                        local _v24 = fast_div(3 + 2 * _v23, 3 + 6 * _v23)
                                        return 2 * _v24 - expint_e1x(_v22) * (1 + 2 * (_v22 * _v24))
                                    end
                                ), zero(_u14)
                            )
                            return C0 * hopp_s
                        end
                    ), @inline(() -> 0), zero(_u14)
                )
                return eopp_s
            end
        ), _mopp_s_
    )
    _mpar_s_ = fast_div(_r_s_, _math_max(_v7 * fast_div(_v12, 1 + _c24 * _v13), den_min))
    _v36 = _math_through(
        @inline(
            function (_u25)
                local mpar_s = _c19 * _u25
                return _math_branch(
                    _math_lt(mpar_s, 10000000), @inline(
                        function ()
                            local hpar_s = _math_branch(
                                _math_lt(10, mpar_s), @inline(
                                    function ()
                                        local _v26 = _c20 * fast_sqrt(_u25) + mpar_s
                                        local qpar_s = fast_div(3 + 2 * _v26, 3 + 6 * _v26)
                                        local _v27 = fast_inv(30 + mpar_s - fast_div(240, 32 + mpar_s - fast_div(272, 34 + mpar_s)))
                                        local _v28 = 24 + mpar_s - fast_div(156, 26 + mpar_s - fast_div(182, 28 + mpar_s - 210 * _v27))
                                        local _v29 = fast_div(-90, 20 + mpar_s - fast_div(110, 22 + mpar_s - fast_div(132, _v28)))
                                        local _v30 = 14 + mpar_s - fast_div(56, 16 + mpar_s - fast_div(72, 18 + mpar_s + _v29))
                                        local _v31 = fast_div(-20, 10 + mpar_s - fast_div(30, 12 + mpar_s - fast_div(42, _v30)))
                                        local _v32 = 4 + mpar_s - fast_div(6, 6 + mpar_s - fast_div(12, 8 + mpar_s + _v31))
                                        local _tpar_s_ = fast_div(_u25, 2 + mpar_s - fast_div(2, _v32))
                                        return _c21 * fast_div(-1 + _c22 * (qpar_s * _tpar_s_) + fast_div(_tpar_s_, _u25), _u25)
                                    end
                                ), @inline(
                                    function ()
                                        local _v33 = _math_min(mpar_s, 10)
                                        local _v34 = fast_sqrt(_v33) + _v33
                                        local _v35 = fast_div(3 + 2 * _v34, 3 + 6 * _v34)
                                        return 2 * _v35 - expint_e1x(_v33) * (1 + 2 * (_v33 * _v35))
                                    end
                                ), zero(_u25)
                            )
                            return C0 * hpar_s
                        end
                    ), @inline(() -> 0), zero(_u25)
                )
            end
        ), _mpar_s_
    )
    epar_s = _v36 * damp_s
    return (; energy = nothing, eopp = eopp_s, epar = epar_s)
end

@inline function _math_total(_f::MathGGA{:ft97_c}, _p::MathPoint, _a, _b)
    eopp_a = _a.eopp
    eopp_b = _b.eopp
    epar_a = _a.epar
    epar_b = _b.epar
    n_a = _p.a.n
    n_b = _p.b.n
    return n_b * eopp_a + n_a * eopp_b + n_a * epar_a + n_b * epar_b
end

@inline function _math_total(_f::MathGGA{:ft97_c}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _r1_2) = _math_constants(Val(:ft97_c), _R)
    eopp_a = _a.eopp
    epar_a = _a.epar
    n = _p.n
    _v1 = _r1_2 * (n * eopp_a)
    _v2 = _r1_2 * (n * epar_a)
    return _v1 + _v1 + _v2 + _v2
end

_math_shape(::MathGGA{:ft97_c}) = _ChannelsAndTotal()
kind(::MathGGA{:ft97_c}) = :correlation
