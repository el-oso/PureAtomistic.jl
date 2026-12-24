# Written by gen/convert.jl from math/gga/pbe_erf_gws_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pbe_erf_gws_c}) = Val(:pbe_erf_gws_c)
_math_density(::Val{:pbe_erf_gws_c}) = 1.0e-13
_math_external(::Val{:pbe_erf_gws_c}) = (:omega,)
_math_defaults(::Val{:pbe_erf_gws_c}, ::Type{Float64}) = (; alpha_c = 2.78, beta = 0.06672455060314922, gamma = 0.031090690869654894, omega = 0.5)
_math_defaults(::Val{:pbe_erf_gws_c}, ::Type{Float32}) = (; alpha_c = 2.78f0, beta = 0.06672455f0, gamma = 0.031090692f0, omega = 0.5f0)
_math_defaults(::Val{:pbe_erf_gws_c}, ::Type{BigFloat}) = (; alpha_c = big"2.78", beta = big"0.06672455060314922", gamma = big"0.031090690869654895034", omega = big"0.5")
_math_constants(::Val{:pbe_erf_gws_c}, ::Type{Float64}) = (; _r1_8 = 0.125, _c1 = 0.2538728243908148, _c2 = 0.0634682060977037)
_math_constants(::Val{:pbe_erf_gws_c}, ::Type{Float32}) = (; _r1_8 = 0.125f0, _c1 = 0.2538728f0, _c2 = 0.0634682f0)
_math_constants(::Val{:pbe_erf_gws_c}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01", _c1 = big"2.538728243908148168098465003728648723712817297936336322172105063708803362600503e-01", _c2 = big"6.346820609770370420246162509321621809282043244840840805430262659272008406501258e-02")

@inline function _math_construct(::Val{:pbe_erf_gws_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1, _c2, _r1_8) = _math_constants(Val(:pbe_erf_gws_c), _R)
    (; beta, gamma, omega) = _q
    _q5 = _r1_8 * gamma
    _q1 = (-1) / _q5
    _q2 = _c1 * (beta / gamma)
    _q4 = 1 / _q5
    _q3 = _q2^2
    _q6 = (-1) / gamma
    _q7 = _c2 * (beta / gamma)
    _q9 = 1 / gamma
    _q8 = _q7^2
    return MathGGA{:pbe_erf_gws_c, _T, _P}((; _q..., _q5, _q1, _q2, _q4, _q3, _q6, _q7, _q9, _q8), (; lda_c_pw = lda_c_pw(_P), sr = _math_build(Val(:pw_erf_c), _P, _P, (; omega = omega))), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathGGA{:pbe_erf_gws_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    (; _q1, _q2, _q3, _q4, _q5, alpha_c) = _f.params
    _n = _p.n
    _sigma = _p.sigma
    _z = _p.z
    _v1 = _component_per_particle(_c.sr, _p)
    _beta_sr_ = _math_pow0(fast_div(_v1, _component_per_particle(_c.lda_c_pw, _p)), alpha_c)
    _v4 = _math_through(
        @inline(
            function (_u2)
                local _u2_upf = _u2.upf
                local _u2_umf = _u2.umf
                local _v3 = _math_rpow(_u2_upf, Val(2), Val(3)) + _math_rpow(_u2_umf, Val(2), Val(3))
                local _g3_ = _v3^3
                return (_g3_, _v3^2)
            end
        ), _z
    )
    _g3_ = _v4[1]
    _v5 = _v4[2]
    _v6 = fast_div(_v1, _g3_)
    _A_ = fast_div(_beta_sr_, _math_expm1(_q1 * _v6))
    _v7 = fast_div(_sigma * _math_rpow(_n, Val(-7), Val(3)), _v5)
    _y_ = _A_ * _v7
    y = _q2 * _y_
    _v8 = _y_^2
    _v9 = 1 + y + _q3 * _v8
    _whole_ = _g3_ * _math_log1p(fast_div(_math_expm1(_q4 * _v6), _v9))
    whole = _q5 * _whole_
    _H_ = _g3_ * _math_log1p(_q2 * ((_beta_sr_ * _v7) * (1 - _q3 * fast_div(_v8, _v9))))
    H = _q5 * _H_
    return _n * _math_select(_math_lt(1, y), whole, _v1 + H)
end

@inline function _math_total(_f::MathGGA{:pbe_erf_gws_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    (; _q6, _q7, _q8, _q9, alpha_c, gamma) = _f.params
    _n = _p.n
    _sigma = _p.sigma
    _v1 = _component_per_particle(_c.sr, _p)
    _beta_sr_ = _math_pow0(fast_div(_v1, _component_per_particle(_c.lda_c_pw, _p)), alpha_c)
    _A_ = fast_div(_beta_sr_, _math_expm1(_q6 * _v1))
    _v2 = _sigma * _math_rpow(_n, Val(-7), Val(3))
    _y_ = _A_ * _v2
    y = _q7 * _y_
    _v3 = _y_^2
    _v4 = 1 + y + _q8 * _v3
    _whole_ = _math_log1p(fast_div(_math_expm1(_q9 * _v1), _v4))
    whole = gamma * _whole_
    _H_ = _math_log1p(_q7 * ((_beta_sr_ * _v2) * (1 - _q8 * fast_div(_v3, _v4))))
    H = gamma * _H_
    return _n * _math_select(_math_lt(1, y), whole, _v1 + H)
end

_math_shape(::MathGGA{:pbe_erf_gws_c}) = _ReducedTotal()
kind(::MathGGA{:pbe_erf_gws_c}) = :correlation
