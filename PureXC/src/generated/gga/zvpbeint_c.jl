# Written by gen/convert.jl from math/gga/zvpbeint_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:zvpbeint_c}) = Val(:zvpbeint_c)
_math_density(::Val{:zvpbeint_c}) = 1.0e-10
_math_external(::Val{:zvpbeint_c}) = ()
_math_defaults(::Val{:zvpbeint_c}, ::Type{Float64}) = (; a = 1.0, beta = 0.052, gamma = 0.031090690869654894, w = 4.5)
_math_defaults(::Val{:zvpbeint_c}, ::Type{Float32}) = (; a = 1.0f0, beta = 0.052f0, gamma = 0.031090692f0, w = 4.5f0)
_math_defaults(::Val{:zvpbeint_c}, ::Type{BigFloat}) = (; a = big"1.0", beta = big"0.052", gamma = big"3.109069086965489503494086371273062927148224222898400746817465366592347962526694e-02", w = big"4.5")
_math_file(::Val{:zvpbesol_c}) = Val(:zvpbeint_c)
_math_density(::Val{:zvpbesol_c}) = 1.0e-10
_math_external(::Val{:zvpbesol_c}) = ()
_math_defaults(::Val{:zvpbesol_c}, ::Type{Float64}) = (; a = 1.8, beta = 0.046, gamma = 0.031090690869654894, w = 4.5)
_math_defaults(::Val{:zvpbesol_c}, ::Type{Float32}) = (; a = 1.8f0, beta = 0.046f0, gamma = 0.031090692f0, w = 4.5f0)
_math_defaults(::Val{:zvpbesol_c}, ::Type{BigFloat}) = (; a = big"1.8", beta = big"0.046", gamma = big"3.109069086965489503494086371273062927148224222898400746817465366592347962526694e-02", w = big"4.5")
_math_constants(::Val{:zvpbeint_c}, ::Type{Float64}) = (; _r1_8 = 0.125, _c1 = 0.2538728243908148, _c2 = -0.03516222893736615, _c3 = 0.0634682060977037)
_math_constants(::Val{:zvpbeint_c}, ::Type{Float32}) = (; _r1_8 = 0.125f0, _c1 = 0.2538728f0, _c2 = -0.03516223f0, _c3 = 0.0634682f0)
_math_constants(::Val{:zvpbeint_c}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01", _c1 = big"2.538728243908148168098465003728648723712817297936336322172105063708803362600503e-01", _c2 = big"-3.516222893736614677523309161858887015191596567228740310552245268189821960749392e-02", _c3 = big"6.346820609770370420246162509321621809282043244840840805430262659272008406501258e-02")

@inline function _math_construct(::Val{:zvpbeint_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1, _c2, _c3, _r1_8) = _math_constants(Val(:zvpbeint_c), _R)
    (; a, beta, gamma, w) = _q
    _q6 = _r1_8 * gamma
    _q1 = (-1) / _q6
    _q3 = _c1 * (beta / gamma)
    _q4 = _c2 * a
    _q2 = 1 / _q6
    _q5 = _q3^2
    _q7 = (-1) / gamma
    _q9 = _c3 * (beta / gamma)
    _q10 = _q4 * 0^w
    _q8 = 1 / gamma
    _q11 = _q9^2
    return MathGGA{:zvpbeint_c, _T, _P}((; _q..., _q6, _q1, _q3, _q4, _q2, _q5, _q7, _q9, _q10, _q8, _q11), (; lda_c_pw_mod = lda_c_pw_mod(_P)), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathGGA{:zvpbeint_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    (; _q1, _q2, _q3, _q4, _q5, _q6, w) = _f.params
    _n = _p.n
    _sigma = _p.sigma
    _z = _p.z
    _v1 = _component_per_particle(_c.lda_c_pw_mod, _p)
    _v3 = _math_through(
        @inline(
            function (_u2)
                local _u2_upf = _u2.upf
                local _u2_umf = _u2.umf
                local _u2_zeta = _u2.zeta
                local _phi_ = _math_rpow(_u2_upf, Val(2), Val(3)) + _math_rpow(_u2_umf, Val(2), Val(3))
                return (_phi_^3, _phi_^2, _phi_, _math_pow0(_math_abs(_u2_zeta), w))
            end
        ), _z
    )
    _v4 = _v3[1]
    _v5 = _v3[2]
    _phi_ = _v3[3]
    _v6 = _v3[4]
    _v8 = _math_through(
        @inline(
            function (_u7)
                local _A_ = fast_inv(_math_expm1(_q1 * _u7))
                return (_A_, _math_expm1(_q2 * _u7))
            end
        ), fast_div(_v1, _v4)
    )
    _A_ = _v8[1]
    _v9 = _v8[2]
    _v10 = fast_div(_sigma * _math_rpow(_n, Val(-7), Val(3)), _v5)
    _y_ = _A_ * _v10
    y = _q3 * _y_
    _v_ = (fast_sqrt(_v10) * _phi_) * _math_rpow(_n, Val(1), Val(18))
    _lp_ = (((_v10 * _v5) * _math_rpow(_n, Val(1), Val(9))) * _v_) * _v6
    lp = _q4 * _lp_
    _v11 = _math_exp(lp)
    _v12 = 1 + y + _q5 * _y_^2
    _whole_ = _v4 * _math_log1p(fast_div(_v9, _v12))
    _H_ = _v4 * _math_log1p(_q3 * fast_div(_v10 * (1 + y), _v12))
    _v13 = _math_select(_math_lt(1, y), _q6 * (_v11 * _whole_) - _math_expm1(lp) * _v1, _v1 + _q6 * (_v11 * _H_))
    return _n * _v13
end

@inline function _math_total(_f::MathGGA{:zvpbeint_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    (; _q10, _q11, _q7, _q8, _q9, gamma) = _f.params
    _n = _p.n
    _sigma = _p.sigma
    _v1 = _component_per_particle(_c.lda_c_pw_mod, _p)
    _v3 = _math_through(
        @inline(
            function (_u2)
                local _A_ = fast_inv(_math_expm1(_q7 * _u2))
                return (_A_, _math_expm1(_q8 * _u2))
            end
        ), _v1
    )
    _A_ = _v3[1]
    _v4 = _v3[2]
    _v5 = _sigma * _math_rpow(_n, Val(-7), Val(3))
    _y_ = _A_ * _v5
    y = _q9 * _y_
    _v_ = fast_sqrt(_v5) * _math_rpow(_n, Val(1), Val(18))
    _lp_ = (_v5 * _math_rpow(_n, Val(1), Val(9))) * _v_
    lp = _q10 * _lp_
    _v6 = _math_exp(lp)
    _v7 = 1 + y + _q11 * _y_^2
    _whole_ = _math_log1p(fast_div(_v4, _v7))
    _H_ = _math_log1p(_q9 * fast_div(_v5 * (1 + y), _v7))
    _v8 = _math_select(_math_lt(1, y), gamma * (_v6 * _whole_) - _math_expm1(lp) * _v1, _v1 + gamma * (_v6 * _H_))
    return _n * _v8
end

_math_shape(::MathGGA{:zvpbeint_c}) = _ReducedTotal()
kind(::MathGGA{:zvpbeint_c}) = :correlation
