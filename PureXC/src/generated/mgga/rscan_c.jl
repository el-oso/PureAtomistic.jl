# Written by gen/convert.jl from math/mgga/rscan_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:rscan_c}) = Val(:rscan_c)
_math_external(::Val{:rscan_c}) = ()
_math_defaults(::Val{:rscan_c}, ::Type{Float64}) = (; alphar = 0.001, c2c = 1.5, dc = 0.7, taur = 0.0001, cf = (1.0, -0.64, -0.4352, -1.535685604549, 3.061560252175, -1.915710236206, 0.516884468372, -0.051848879792))
_math_defaults(::Val{:rscan_c}, ::Type{Float32}) = (; alphar = 0.001f0, c2c = 1.5f0, dc = 0.7f0, taur = 0.0001f0, cf = (1.0f0, -0.64f0, -0.4352f0, -1.5356857f0, 3.0615602f0, -1.9157102f0, 0.51688445f0, -0.05184888f0))
_math_defaults(::Val{:rscan_c}, ::Type{BigFloat}) = (; alphar = big"0.001", c2c = big"1.5", dc = big"0.7", taur = big"0.0001", cf = (big"1.0", big"-0.64", big"-0.4352", big"-1.535685604549", big"3.061560252175", big"-1.915710236206", big"0.516884468372", big"-0.051848879792"))
_math_constants(::Val{:rscan_c}, ::Type{Float64}) = (; Gz = 2.363, _r1_2 = 0.5, _c2 = 0.07001971296128717, _c3 = 0.07787942097800157, _r1_8 = 0.125, _c4 = 2.871234000188192, _r5_2 = 2.5, _rm1_4 = -0.25, _c5 = 0.01337674177213005, _c6 = -0.0285764, b1c = 0.0285764)
_math_constants(::Val{:rscan_c}, ::Type{Float32}) = (; Gz = 2.363f0, _r1_2 = 0.5f0, _c2 = 0.070019715f0, _c3 = 0.07787942f0, _r1_8 = 0.125f0, _c4 = 2.871234f0, _r5_2 = 2.5f0, _rm1_4 = -0.25f0, _c5 = 0.013376742f0, _c6 = -0.0285764f0, b1c = 0.0285764f0)
_math_constants(::Val{:rscan_c}, ::Type{BigFloat}) = (; Gz = big"2.363", _r1_2 = big"5e-01", _c2 = big"7.001971296128717497194022557183967331633710399896830176866928262013878037260264e-02", _c3 = big"7.787942097800157749251824319129011890738505035755082938884314691658637573368226e-02", _r1_8 = big"1.25e-01", _c4 = big"2.871234000188191815942496659453719672231622385005915707808457531500921233204302e+00", _r5_2 = big"2.5e+00", _rm1_4 = big"-2.5e-01", _c5 = big"1.337674177213004989301080826570949562028564572009581560607040859618324057985144e-02", _c6 = big"-2.857639999999999999999999999999999999999999999999999999999999999999999999999991e-02", b1c = big"0.0285764")

@inline function _math_construct(::Val{:rscan_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; dc) = _q
    _q1 = -dc
    return MathMGGA{:rscan_c, _T, _P}((; _q..., _q1), (; scan_e0_c = _math_build(Val(:scan_e0_c), _P, _P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_total(_f::MathMGGA{:rscan_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; Gz, _c2, _c3, _c4, _c5, _c6, _r1_2, _r1_8, _r5_2, _rm1_4, b1c) = _math_constants(Val(:rscan_c), _R)
    (; _q1, alphar, c2c, cf, taur) = _f.params
    _z = _p.z
    n = _p.n
    sigma = _p.sigma
    tau = _p.tau
    _v1 = _component_per_particle(_c.scan_e0_c, _p)
    _v3 = _math_through(
        @inline(
            function (_u2)
                local _u2_upf = _u2.upf
                local _u2_umf = _u2.umf
                local _u2_up = _u2.up
                local _u2_um = _u2.um
                local _u2_zeta = _u2.zeta
                local _ds_ = _math_rpow(_u2_upf, Val(5), Val(3)) + _math_rpow(_u2_umf, Val(5), Val(3))
                local Gc = (1 - Gz * (-1 + _r1_2 * (_math_rpow(_u2_upf, Val(4), Val(3)) + _math_rpow(_u2_umf, Val(4), Val(3))))) * (((_u2_up * _u2_um) * (1 + _u2_zeta^2 + _math_ipow(_u2_zeta, Val(4)))) * (1 + _math_ipow(_u2_zeta, Val(6))))
                return (_ds_, Gc)
            end
        ), _z
    )
    _ds_ = _v3[1]
    Gc = _v3[2]
    _v5 = _math_through(
        @inline(
            function (_u4)
                local _e0lda_ = fast_inv(1 + _c2 * _math_rpow(_u4, Val(-1), Val(6)) + _c3 * fast_invcbrt(_u4))
                local w0 = _math_expm1(_e0lda_)
                return (_math_rpow(_u4, Val(5), Val(3)), _math_rpow(_u4, Val(-8), Val(3)), _math_expm1(-_e0lda_), _e0lda_, w0)
            end
        ), n
    )
    _v6 = _v5[1]
    _v7 = _v5[2]
    _v8 = _v5[3]
    _e0lda_ = _v5[4]
    w0 = _v5[5]
    _al_ = fast_div(tau - _r1_8 * fast_div(sigma, n), _ds_ * (taur + _c4 * _v6))
    f = _math_through(
        @inline(
            function (_u9)
                local _ar_ = fast_div(_u9^3, alphar + 4 * _u9^2)
                local ar = 8 * _ar_
                local f = _math_select(_math_le(ar, _r5_2), _math_poly(_math_min(ar, _r5_2), cf), _q1 * _math_exp(fast_div(c2c, 1 - _math_max(ar, _r5_2))))
                return f
            end
        ), _al_
    )
    _v12 = _math_through(
        @inline(
            function (_u10)
                local _v11 = _rm1_4 * fast_log1p(_c5 * _u10)
                local ginf = _math_exp(_v11)
                local _om0_ = _math_expm1(_v11)
                return (ginf, _om0_)
            end
        ), sigma * _v7
    )
    ginf = _v12[1]
    _om0_ = _v12[2]
    e0lda = _c6 * _e0lda_
    _H0_ = fast_log1p(-w0 * _om0_)
    H0 = b1c * _H0_
    e0 = _math_select(_math_lt(ginf, _r1_2), b1c * _math_log1p(ginf * _v8), e0lda + H0) * Gc
    return n * (_v1 + f * (e0 - _v1))
end

@inline function _math_total(_f::MathMGGA{:rscan_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c2, _c3, _c4, _c5, _c6, _r1_2, _r1_8, _r5_2, _rm1_4, b1c) = _math_constants(Val(:rscan_c), _R)
    (; _q1, alphar, c2c, cf, taur) = _f.params
    n = _p.n
    sigma = _p.sigma
    tau = _p.tau
    _v1 = _component_per_particle(_c.scan_e0_c, _p)
    _v3 = _math_through(
        @inline(
            function (_u2)
                local _e0lda_ = fast_inv(1 + _c2 * _math_rpow(_u2, Val(-1), Val(6)) + _c3 * fast_invcbrt(_u2))
                local w0 = _math_expm1(_e0lda_)
                return (_math_rpow(_u2, Val(5), Val(3)), _math_rpow(_u2, Val(-8), Val(3)), _math_expm1(-_e0lda_), _e0lda_, w0)
            end
        ), n
    )
    _v4 = _v3[1]
    _v5 = _v3[2]
    _v6 = _v3[3]
    _e0lda_ = _v3[4]
    w0 = _v3[5]
    al = fast_div(tau - _r1_8 * fast_div(sigma, n), taur + _c4 * _v4)
    f = _math_through(
        @inline(
            function (_u7)
                local ar = fast_div(_u7^3, alphar + _u7^2)
                local f = _math_select(_math_le(ar, _r5_2), _math_poly(_math_min(ar, _r5_2), cf), _q1 * _math_exp(fast_div(c2c, 1 - _math_max(ar, _r5_2))))
                return f
            end
        ), al
    )
    _v10 = _math_through(
        @inline(
            function (_u8)
                local _v9 = _rm1_4 * fast_log1p(_c5 * _u8)
                local ginf = _math_exp(_v9)
                local _om0_ = _math_expm1(_v9)
                return (ginf, _om0_)
            end
        ), sigma * _v5
    )
    ginf = _v10[1]
    _om0_ = _v10[2]
    e0lda = _c6 * _e0lda_
    _H0_ = fast_log1p(-w0 * _om0_)
    H0 = b1c * _H0_
    e0 = _math_select(_math_lt(ginf, _r1_2), b1c * _math_log1p(ginf * _v6), e0lda + H0)
    return n * (_v1 + f * (e0 - _v1))
end

_math_shape(::MathMGGA{:rscan_c}) = _ReducedTotal()
kind(::MathMGGA{:rscan_c}) = :correlation
