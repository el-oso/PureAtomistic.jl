# Written by gen/convert.jl from math/mgga/scan_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:scan_c}) = Val(:scan_c)
_math_external(::Val{:scan_c}) = ()
_math_defaults(::Val{:scan_c}, ::Type{Float64}) = (; c1c = 0.64, c2c = 1.5, dc = 0.7)
_math_defaults(::Val{:scan_c}, ::Type{Float32}) = (; c1c = 0.64f0, c2c = 1.5f0, dc = 0.7f0)
_math_defaults(::Val{:scan_c}, ::Type{BigFloat}) = (; c1c = big"0.64", c2c = big"1.5", dc = big"0.7")
_math_constants(::Val{:scan_c}, ::Type{Float64}) = (; _r1_8 = 0.125, _c1 = 4.557799872345597, _r999_1000 = 0.999, _r1001_1000 = 1.001, _c2 = 0.07001971296128717, _c3 = 0.07787942097800157, _rm1_4 = -0.25, _c4 = 0.01337674177213005, _c5 = -0.0285764, b1c = 0.0285764, Gz = 2.363, _r1_2 = 0.5, _c8 = 1.435617000094096)
_math_constants(::Val{:scan_c}, ::Type{Float32}) = (; _r1_8 = 0.125f0, _c1 = 4.5578f0, _r999_1000 = 0.999f0, _r1001_1000 = 1.001f0, _c2 = 0.070019715f0, _c3 = 0.07787942f0, _rm1_4 = -0.25f0, _c4 = 0.013376742f0, _c5 = -0.0285764f0, b1c = 0.0285764f0, Gz = 2.363f0, _r1_2 = 0.5f0, _c8 = 1.435617f0)
_math_constants(::Val{:scan_c}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01", _c1 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _r999_1000 = big"9.989999999999999999999999999999999999999999999999999999999999999999999999999994e-01", _r1001_1000 = big"1.001000000000000000000000000000000000000000000000000000000000000000000000000001e+00", _c2 = big"7.001971296128717497194022557183967331633710399896830176866928262013878037260264e-02", _c3 = big"7.787942097800157749251824319129011890738505035755082938884314691658637573368226e-02", _rm1_4 = big"-2.5e-01", _c4 = big"1.337674177213004989301080826570949562028564572009581560607040859618324057985144e-02", _c5 = big"-2.857639999999999999999999999999999999999999999999999999999999999999999999999991e-02", b1c = big"0.0285764", Gz = big"2.363", _r1_2 = big"5e-01", _c8 = big"1.435617000094095907971248329726859836115811192502957853904228765750460616602151e+00")

@inline function _math_construct(::Val{:scan_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; c1c, dc) = _q
    _q1 = -c1c
    _q2 = -dc
    return MathMGGA{:scan_c, _T, _P}((; _q..., _q1, _q2), (; scan_e0_c = _math_build(Val(:scan_e0_c), _P, _P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_total(_f::MathMGGA{:scan_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; Gz, _c1, _c2, _c3, _c4, _c5, _r1001_1000, _r1_2, _r1_8, _r999_1000, _rm1_4, b1c) = _math_constants(Val(:scan_c), _R)
    (; _q1, _q2, c2c) = _f.params
    _z = _p.z
    n = _p.n
    n_a = _p.a.n
    n_b = _p.b.n
    sigma = _p.sigma
    tau = _p.tau
    _v1 = _component_per_particle(_c.scan_e0_c, _p)
    al = fast_div(tau - _r1_8 * fast_div(sigma, n), _c1 * _math_rpow(n_a, Val(5), Val(3)) + _c1 * _math_rpow(n_b, Val(5), Val(3)))
    f = _math_through(
        @inline(
            function (_u2)
                local lo = _math_min(_u2, _r999_1000)
                local hi = _math_max(_u2, _r1001_1000)
                local _v3 = _math_exp(_math_select(_math_lt(_u2, 1), _q1 * fast_div(lo, 1 - lo), fast_div(c2c, 1 - hi)))
                local f = _math_select(_math_lt(_u2, 1), 1, _q2) * _v3
                return f
            end
        ), al
    )
    _v5 = _math_through(
        @inline(
            function (_u4)
                local _e0lda_ = fast_inv(1 + _c2 * _math_rpow(_u4, Val(-1), Val(6)) + _c3 * fast_invcbrt(_u4))
                local w0 = _math_expm1(_e0lda_)
                return (_math_rpow(_u4, Val(-8), Val(3)), _math_expm1(-_e0lda_), _e0lda_, w0)
            end
        ), n
    )
    _v6 = _v5[1]
    _v7 = _v5[2]
    _e0lda_ = _v5[3]
    w0 = _v5[4]
    _v10 = _math_through(
        @inline(
            function (_u8)
                local _v9 = _rm1_4 * fast_log1p(_c4 * _u8)
                local ginf = _math_exp(_v9)
                local _om0_ = _math_expm1(_v9)
                return (ginf, _om0_)
            end
        ), sigma * _v6
    )
    ginf = _v10[1]
    _om0_ = _v10[2]
    e0lda = _c5 * _e0lda_
    _H0_ = fast_log1p(-w0 * _om0_)
    H0 = b1c * _H0_
    Gc = _math_through(
        @inline(
            function (_u11)
                local _u11_upf = _u11.upf
                local _u11_umf = _u11.umf
                local _u11_up = _u11.up
                local _u11_um = _u11.um
                local _u11_zeta = _u11.zeta
                local Gc = (1 - Gz * (-1 + _r1_2 * (_math_rpow(_u11_upf, Val(4), Val(3)) + _math_rpow(_u11_umf, Val(4), Val(3))))) * (((_u11_up * _u11_um) * (1 + _u11_zeta^2 + _math_ipow(_u11_zeta, Val(4)))) * (1 + _math_ipow(_u11_zeta, Val(6))))
                return Gc
            end
        ), _z
    )
    e0 = _math_select(_math_lt(ginf, _r1_2), b1c * _math_log1p(ginf * _v7), e0lda + H0) * Gc
    return n * (_v1 + f * (e0 - _v1))
end

@inline function _math_total(_f::MathMGGA{:scan_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c2, _c3, _c4, _c5, _c8, _r1001_1000, _r1_2, _r1_8, _r999_1000, _rm1_4, b1c) = _math_constants(Val(:scan_c), _R)
    (; _q1, _q2, c2c) = _f.params
    n = _p.n
    sigma = _p.sigma
    tau = _p.tau
    _v1 = _component_per_particle(_c.scan_e0_c, _p)
    _v4 = _math_through(
        @inline(
            function (_u2)
                local _v3 = _c8 * _math_rpow(_u2, Val(5), Val(3))
                local _e0lda_ = fast_inv(1 + _c2 * _math_rpow(_u2, Val(-1), Val(6)) + _c3 * fast_invcbrt(_u2))
                local w0 = _math_expm1(_e0lda_)
                return (_v3 + _v3, _math_rpow(_u2, Val(-8), Val(3)), _math_expm1(-_e0lda_), _e0lda_, w0)
            end
        ), n
    )
    _v5 = _v4[1]
    _v6 = _v4[2]
    _v7 = _v4[3]
    _e0lda_ = _v4[4]
    w0 = _v4[5]
    al = fast_div(tau - _r1_8 * fast_div(sigma, n), _v5)
    f = _math_through(
        @inline(
            function (_u8)
                local lo = _math_min(_u8, _r999_1000)
                local hi = _math_max(_u8, _r1001_1000)
                local _v9 = _math_exp(_math_select(_math_lt(_u8, 1), _q1 * fast_div(lo, 1 - lo), fast_div(c2c, 1 - hi)))
                local f = _math_select(_math_lt(_u8, 1), 1, _q2) * _v9
                return f
            end
        ), al
    )
    _v12 = _math_through(
        @inline(
            function (_u10)
                local _v11 = _rm1_4 * fast_log1p(_c4 * _u10)
                local ginf = _math_exp(_v11)
                local _om0_ = _math_expm1(_v11)
                return (ginf, _om0_)
            end
        ), sigma * _v6
    )
    ginf = _v12[1]
    _om0_ = _v12[2]
    e0lda = _c5 * _e0lda_
    _H0_ = fast_log1p(-w0 * _om0_)
    H0 = b1c * _H0_
    e0 = _math_select(_math_lt(ginf, _r1_2), b1c * _math_log1p(ginf * _v7), e0lda + H0)
    return n * (_v1 + f * (e0 - _v1))
end

_math_shape(::MathMGGA{:scan_c}) = _ReducedTotal()
kind(::MathMGGA{:scan_c}) = :correlation
