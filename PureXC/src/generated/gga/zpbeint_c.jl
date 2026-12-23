# Written by gen/convert.jl from math/gga/zpbeint_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:zpbeint_c}) = Val(:zpbeint_c)
_math_density(::Val{:zpbeint_c}) = 1.0e-12
_math_external(::Val{:zpbeint_c}) = ()
_math_defaults(::Val{:zpbeint_c}, ::Type{Float64}) = (; a = 2.4, beta = 0.052, gamma = 0.031090690869654894)
_math_defaults(::Val{:zpbeint_c}, ::Type{Float32}) = (; a = 2.4f0, beta = 0.052f0, gamma = 0.031090692f0)
_math_defaults(::Val{:zpbeint_c}, ::Type{BigFloat}) = (; a = big"2.4", beta = big"0.052", gamma = big"3.109069086965489503494086371273062927148224222898400746817465366592347962526694e-02")
_math_file(::Val{:zpbesol_c}) = Val(:zpbeint_c)
_math_density(::Val{:zpbesol_c}) = 1.0e-12
_math_external(::Val{:zpbesol_c}) = ()
_math_defaults(::Val{:zpbesol_c}, ::Type{Float64}) = (; a = 4.8, beta = 0.046, gamma = 0.031090690869654894)
_math_defaults(::Val{:zpbesol_c}, ::Type{Float32}) = (; a = 4.8f0, beta = 0.046f0, gamma = 0.031090692f0)
_math_defaults(::Val{:zpbesol_c}, ::Type{BigFloat}) = (; a = big"4.8", beta = big"0.046", gamma = big"3.109069086965489503494086371273062927148224222898400746817465366592347962526694e-02")
_math_constants(::Val{:zpbeint_c}, ::Type{Float64}) = (; _r1_2 = 0.5, _r1_8 = 0.125, _c1 = 0.2538728243908148, _c2 = 0.12791583849331106, _c3 = 0.0634682060977037)
_math_constants(::Val{:zpbeint_c}, ::Type{Float32}) = (; _r1_2 = 0.5f0, _r1_8 = 0.125f0, _c1 = 0.2538728f0, _c2 = 0.12791584f0, _c3 = 0.0634682f0)
_math_constants(::Val{:zpbeint_c}, ::Type{BigFloat}) = (; _r1_2 = big"5e-01", _r1_8 = big"1.25e-01", _c1 = big"2.538728243908148168098465003728648723712817297936336322172105063708803362600503e-01", _c2 = big"1.279158384933110610599439531111581075884220547188718105670503276414286559037067e-01", _c3 = big"6.346820609770370420246162509321621809282043244840840805430262659272008406501258e-02")

@inline function _math_construct(::Val{:zpbeint_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1, _c2, _c3, _r1_8) = _math_constants(Val(:zpbeint_c), _R)
    (; a, beta, gamma) = _q
    _q6 = _r1_8 * gamma
    _q1 = (-1) / _q6
    _q3 = _c1 * (beta / gamma)
    _q4 = _c2 * a
    _q2 = 1 / _q6
    _q5 = _q3^2
    _q7 = (-1) / gamma
    _q9 = _c3 * (beta / gamma)
    _q8 = 1 / gamma
    _q10 = _q9^2
    return MathGGA{:zpbeint_c, _T, _P}((; _q..., _q6, _q1, _q3, _q4, _q2, _q5, _q7, _q9, _q8, _q10), (; lda_c_pw_mod = lda_c_pw_mod(_P)), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathGGA{:zpbeint_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _r1_2) = _math_constants(Val(:zpbeint_c), _R)
    (; _q1, _q2, _q3, _q4, _q5, _q6) = _f.params
    _n = _p.n
    _sigma = _p.sigma
    _z = _p.z
    _v1 = _component_per_particle(_c.lda_c_pw_mod, _p)
    _v3 = _math_through(
        @inline(
            function (_u2)
                local _u2_upf = _u2.upf
                local _u2_umf = _u2.umf
                local _phi_ = _math_rpow(_u2_upf, Val(2), Val(3)) + _math_rpow(_u2_umf, Val(2), Val(3))
                local phi = _r1_2 * _phi_
                return (_phi_^3, _phi_^2, fast_log(phi))
            end
        ), _z
    )
    _v4 = _v3[1]
    _v5 = _v3[2]
    _v6 = _v3[3]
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
    _lp_ = _math_rpow(_v10, Val(3), Val(2)) * _v6
    lp = _q4 * _lp_
    _v11 = _math_exp(lp)
    _v12 = 1 + y + _q5 * _y_^2
    _whole_ = _v4 * _math_log1p(fast_div(_v9, _v12))
    _H_ = _v4 * _math_log1p(_q3 * fast_div(_v10 * (1 + y), _v12))
    _v13 = _math_select(_math_lt(1, y), _q6 * (_v11 * _whole_) - _math_expm1(lp) * _v1, _v1 + _q6 * (_v11 * _H_))
    return _n * _v13
end

@inline function _math_total(_f::MathGGA{:zpbeint_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    (; _q10, _q7, _q8, _q9, gamma) = _f.params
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
    _v6 = 1 + y + _q10 * _y_^2
    _whole_ = _math_log1p(fast_div(_v4, _v6))
    whole = gamma * _whole_
    _H_ = _math_log1p(_q9 * fast_div(_v5 * (1 + y), _v6))
    H = gamma * _H_
    return _n * _math_select(_math_lt(1, y), whole, _v1 + H)
end

_math_shape(::MathGGA{:zpbeint_c}) = _ReducedTotal()
kind(::MathGGA{:zpbeint_c}) = :correlation
