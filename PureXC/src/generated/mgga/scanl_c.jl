# Written by gen/convert.jl from math/mgga/scanl_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:scanl_c}) = Val(:scanl_c)
_math_external(::Val{:scanl_c}) = ()
_math_defaults(::Val{:scanl_c}, ::Type{Float64}) = (;)
_math_defaults(::Val{:scanl_c}, ::Type{Float32}) = (;)
_math_defaults(::Val{:scanl_c}, ::Type{BigFloat}) = (;)
_math_constants(::Val{:scanl_c}, ::Type{Float64}) = (; _c1 = 2.6743422845165998e-5, _c2 = 3.0086350700811747e-5, _c3 = 8.914474281722e-6, _c4 = 0.02742551307670093, _c5 = 0.0030472792307445476, _c6 = 0.036567350768934574, _c7 = 0.044618, _c8 = 1.740102, _c9 = -1.78472, pa = 1.78472, pb = 0.258304, _c12 = 4.557799872345597, _r1_8 = 0.125, _r999_1000 = 0.999, _c13 = -0.64, _r1001_1000 = 1.001, c2c = 1.5, dc = 0.7, _c16 = -0.7, _c17 = 0.07001971296128717, _c18 = 0.07787942097800157, _rm1_4 = -0.25, _c19 = 0.01337674177213005, _c20 = -0.0285764, b1c = 0.0285764, Gz = 2.363, _r1_2 = 0.5, _c23 = 0.6965646129395626)
_math_constants(::Val{:scanl_c}, ::Type{Float32}) = (; _c1 = 2.6743422f-5, _c2 = 3.008635f-5, _c3 = 8.914474f-6, _c4 = 0.027425513f0, _c5 = 0.0030472793f0, _c6 = 0.03656735f0, _c7 = 0.044618f0, _c8 = 1.740102f0, _c9 = -1.78472f0, pa = 1.78472f0, pb = 0.258304f0, _c12 = 4.5578f0, _r1_8 = 0.125f0, _r999_1000 = 0.999f0, _c13 = -0.64f0, _r1001_1000 = 1.001f0, c2c = 1.5f0, dc = 0.7f0, _c16 = -0.7f0, _c17 = 0.070019715f0, _c18 = 0.07787942f0, _rm1_4 = -0.25f0, _c19 = 0.013376742f0, _c20 = -0.0285764f0, b1c = 0.0285764f0, Gz = 2.363f0, _r1_2 = 0.5f0, _c23 = 0.6965646f0)
_math_constants(::Val{:scanl_c}, ::Type{BigFloat}) = (; _c1 = big"2.674342284516599703029015002624969872159753058838988730063818684258699690133274e-05", _c2 = big"3.008635070081174665907641877953091106179722191193862321321796019791037151399943e-05", _c3 = big"8.914474281721999010096716675416566240532510196129962433546062280862332300444245e-06", _c4 = big"2.742551307670092917849664166069592330274586396952476413483069852474462262085901e-02", _c5 = big"3.047279230744547686499626851188435922527318218836084903870077613860513624539875e-03", _c6 = big"3.65673507689345722379955222142612310703278186260330188464409313663261634944785e-02", _c7 = big"4.46180000000000000000000000000000000000000000000000000000000000000000000000002e-02", _c8 = big"1.740102000000000000000000000000000000000000000000000000000000000000000000000001e+00", _c9 = big"-1.784719999999999999999999999999999999999999999999999999999999999999999999999995e+00", pa = big"1.784720", pb = big"0.258304", _c12 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _r1_8 = big"1.25e-01", _r999_1000 = big"9.989999999999999999999999999999999999999999999999999999999999999999999999999994e-01", _c13 = big"-6.399999999999999999999999999999999999999999999999999999999999999999999999999997e-01", _r1001_1000 = big"1.001000000000000000000000000000000000000000000000000000000000000000000000000001e+00", c2c = big"1.5", dc = big"0.7", _c16 = big"-6.999999999999999999999999999999999999999999999999999999999999999999999999999983e-01", _c17 = big"7.001971296128717497194022557183967331633710399896830176866928262013878037260264e-02", _c18 = big"7.787942097800157749251824319129011890738505035755082938884314691658637573368226e-02", _rm1_4 = big"-2.5e-01", _c19 = big"1.337674177213004989301080826570949562028564572009581560607040859618324057985144e-02", _c20 = big"-2.857639999999999999999999999999999999999999999999999999999999999999999999999991e-02", b1c = big"0.0285764", Gz = big"2.363", _r1_2 = big"5e-01", _c23 = big"6.965646129395626551404801551645330615219616015109634297962692856180988936984157e-01")

@inline function _math_construct(::Val{:scanl_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathLaplacian{:scanl_c, _T, _P}(_q, (; scan_e0_c = _math_build(Val(:scan_e0_c), _P, _P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathLaplacian{:scanl_c}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c12, _c2, _c3, _c4, _c5, _c6, _c7, _c8, _c9, pa, pb) = _math_constants(Val(:scanl_c), _R)
    lapl_s = _s.lapl
    n_s = _s.n
    sigma_s = _s.sigma
    _fw_s_ = sigma_s * _math_rpow(n_s, Val(-8), Val(3))
    _v1 = lapl_s * _math_rpow(n_s, Val(-5), Val(3))
    fourth_s = _c1 * _v1^2 - _c2 * (_fw_s_ * _v1) + _c3 * _fw_s_^2
    fw_s = _c4 * _fw_s_
    _v3 = _math_through(@inline((_u2) -> fast_sqrt(1 + _u2^2)), fast_div(fourth_s, 1 + fw_s))
    ge4m_s = fast_div(1 + _c5 * _fw_s_ + _c6 * _v1 + fourth_s, _v3)
    d_s = ge4m_s - fw_s
    _v6 = _math_through(
        @inline(
            function (_u4)
                local dc_s = _math_min(_math_max(_u4, _c7), _c8)
                local _v5 = fast_div(_c9, pa - dc_s)
                local inner_s = _math_pow(fast_div(1 + _math_exp(_v5), 1 + _math_exp(fast_div(pa, dc_s) + _v5)), pb)
                return _math_select(_math_le(_u4, _c7), 0, _math_select(_math_le(_c8, _u4), 1, inner_s))
            end
        ), d_s
    )
    _tq_s_ = (_math_rpow(n_s, Val(5), Val(3)) * d_s) * _v6
    tq_s = _c12 * _tq_s_
    return (; energy = nothing, tq = tq_s)
end

@inline function _math_total(_f::MathLaplacian{:scanl_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; Gz, _c12, _c13, _c16, _c17, _c18, _c19, _c20, _r1001_1000, _r1_2, _r1_8, _r999_1000, _rm1_4, b1c, c2c, dc) = _math_constants(Val(:scanl_c), _R)
    _z = _p.z
    n = _p.n
    n_a = _p.a.n
    n_b = _p.b.n
    sigma = _p.sigma
    sigma_a = _p.a.sigma
    sigma_ab = _p.sigma_ab
    sigma_b = _p.b.sigma
    tq_a = _a.tq
    tq_b = _b.tq
    _apart_ = fast_div(fast_div(n_b, n_a) * sigma_a + fast_div(n_a, n_b) * sigma_b - 2 * sigma_ab, n)
    apart = _r1_8 * _apart_
    al = fast_div(tq_a + tq_b + apart, _c12 * _math_rpow(n_a, Val(5), Val(3)) + _c12 * _math_rpow(n_b, Val(5), Val(3)))
    _v4 = _math_through(
        @inline(
            function (_u1)
                local lo = _math_min(_u1, _r999_1000)
                local _v2 = _c13 * fast_div(lo, 1 - lo)
                local hi = _math_max(_u1, _r1001_1000)
                local _v3 = fast_div(c2c, 1 - hi)
                local g = _math_select(_math_lt(_u1, 1), -_math_expm1(_v2), 1 + dc * _math_exp(_v3))
                local f = _math_select(_math_lt(_u1, 1), 1, _c16) * _math_exp(_math_select(_math_lt(_u1, 1), _v2, _v3))
                return (g, f)
            end
        ), al
    )
    g = _v4[1]
    f = _v4[2]
    _v6 = _math_through(
        @inline(
            function (_u5)
                local _e0lda_ = fast_inv(1 + _c17 * _math_rpow(_u5, Val(-1), Val(6)) + _c18 * fast_invcbrt(_u5))
                local w0 = _math_expm1(_e0lda_)
                return (_math_rpow(_u5, Val(-8), Val(3)), _math_expm1(-_e0lda_), _e0lda_, w0)
            end
        ), n
    )
    _v7 = _v6[1]
    _v8 = _v6[2]
    _e0lda_ = _v6[3]
    w0 = _v6[4]
    _v11 = _math_through(
        @inline(
            function (_u9)
                local _v10 = _rm1_4 * fast_log1p(_c19 * _u9)
                local ginf = _math_exp(_v10)
                local _om0_ = _math_expm1(_v10)
                return (ginf, _om0_)
            end
        ), sigma * _v7
    )
    ginf = _v11[1]
    _om0_ = _v11[2]
    e0lda = _c20 * _e0lda_
    _H0_ = fast_log1p(-w0 * _om0_)
    H0 = b1c * _H0_
    Gc = _math_through(
        @inline(
            function (_u12)
                local _u12_upf = _u12.upf
                local _u12_umf = _u12.umf
                local _u12_up = _u12.up
                local _u12_um = _u12.um
                local _u12_zeta = _u12.zeta
                local Gc = (1 - Gz * (-1 + _r1_2 * (_math_rpow(_u12_upf, Val(4), Val(3)) + _math_rpow(_u12_umf, Val(4), Val(3))))) * (((_u12_up * _u12_um) * (1 + _u12_zeta^2 + _math_ipow(_u12_zeta, Val(4)))) * (1 + _math_ipow(_u12_zeta, Val(6))))
                return Gc
            end
        ), _z
    )
    e0 = _math_select(_math_lt(ginf, _r1_2), b1c * _math_log1p(ginf * _v8), e0lda + H0) * Gc
    return n * (_component_per_particle(_c.scan_e0_c, _p) * g + f * e0)
end

@inline function _math_total(_f::MathLaplacian{:scanl_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c13, _c16, _c17, _c18, _c19, _c20, _c23, _r1001_1000, _r1_2, _r999_1000, _rm1_4, b1c, c2c, dc) = _math_constants(Val(:scanl_c), _R)
    n = _p.n
    sigma = _p.sigma
    tq_a = _a.tq
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _e0lda_ = fast_inv(1 + _c17 * _math_rpow(_u1, Val(-1), Val(6)) + _c18 * fast_invcbrt(_u1))
                local w0 = _math_expm1(_e0lda_)
                return (_math_rpow(_u1, Val(-5), Val(3)), _math_rpow(_u1, Val(-8), Val(3)), _math_expm1(-_e0lda_), _e0lda_, w0)
            end
        ), n
    )
    _v3 = _v2[1]
    _v4 = _v2[2]
    _v5 = _v2[3]
    _e0lda_ = _v2[4]
    w0 = _v2[5]
    _al_ = tq_a * _v3
    _v9 = _math_through(
        @inline(
            function (_u6)
                local al = _c23 * _u6
                local lo = _math_min(al, _r999_1000)
                local _v7 = _c13 * fast_div(lo, 1 - lo)
                local hi = _math_max(al, _r1001_1000)
                local _v8 = fast_div(c2c, 1 - hi)
                local g = _math_select(_math_lt(al, 1), -_math_expm1(_v7), 1 + dc * _math_exp(_v8))
                local f = _math_select(_math_lt(al, 1), 1, _c16) * _math_exp(_math_select(_math_lt(al, 1), _v7, _v8))
                return (g, f)
            end
        ), _al_
    )
    g = _v9[1]
    f = _v9[2]
    _v12 = _math_through(
        @inline(
            function (_u10)
                local _v11 = _rm1_4 * fast_log1p(_c19 * _u10)
                local ginf = _math_exp(_v11)
                local _om0_ = _math_expm1(_v11)
                return (ginf, _om0_)
            end
        ), sigma * _v4
    )
    ginf = _v12[1]
    _om0_ = _v12[2]
    e0lda = _c20 * _e0lda_
    _H0_ = fast_log1p(-w0 * _om0_)
    H0 = b1c * _H0_
    e0 = _math_select(_math_lt(ginf, _r1_2), b1c * _math_log1p(ginf * _v5), e0lda + H0)
    return n * (_component_per_particle(_c.scan_e0_c, _p) * g + f * e0)
end

_math_shape(::MathLaplacian{:scanl_c}) = _ChannelsAndTotal()
kind(::MathLaplacian{:scanl_c}) = :correlation

# The formula takes the Laplacian and no τ: the τ of the caller is ignored completely, σ is not bounded by 8nτ.
_math_uses_tau(::MathLaplacian{:scanl_c}) = Val(false)
