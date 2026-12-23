# Written by gen/convert.jl from math/gga/pbe_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pbe_c}) = Val(:pbe_c)
_math_density(::Val{:pbe_c}) = 1.0e-12
_math_external(::Val{:pbe_c}) = ()
_math_defaults(::Val{:pbe_c}, ::Type{Float64}) = (; beta = 0.06672455060314922, gamma = 0.031090690869654894)
_math_defaults(::Val{:pbe_c}, ::Type{Float32}) = (; beta = 0.06672455f0, gamma = 0.031090692f0)
_math_defaults(::Val{:pbe_c}, ::Type{BigFloat}) = (; beta = big"0.06672455060314922", gamma = big"3.109069086965489503494086371273062927148224222898400746817465366592347962526694e-02")
_math_file(::Val{:apbe_c}) = Val(:pbe_c)
_math_density(::Val{:apbe_c}) = 1.0e-12
_math_external(::Val{:apbe_c}) = ()
_math_defaults(::Val{:apbe_c}, ::Type{Float64}) = (; beta = 0.07903052324102346, gamma = 0.031090690869654894)
_math_defaults(::Val{:apbe_c}, ::Type{Float32}) = (; beta = 0.07903052f0, gamma = 0.031090692f0)
_math_defaults(::Val{:apbe_c}, ::Type{BigFloat}) = (; beta = big"0.079030523241023461723", gamma = big"3.109069086965489503494086371273062927148224222898400746817465366592347962526694e-02")
_math_file(::Val{:pbe_gaussian_c}) = Val(:pbe_c)
_math_density(::Val{:pbe_gaussian_c}) = 1.0e-12
_math_external(::Val{:pbe_gaussian_c}) = ()
_math_defaults(::Val{:pbe_gaussian_c}, ::Type{Float64}) = (; beta = 0.0667263212, gamma = 0.031090690869654894)
_math_defaults(::Val{:pbe_gaussian_c}, ::Type{Float32}) = (; beta = 0.06672632f0, gamma = 0.031090692f0)
_math_defaults(::Val{:pbe_gaussian_c}, ::Type{BigFloat}) = (; beta = big"6.672632120000000000000000000000000000000000000000000000000000000000000000000013e-02", gamma = big"3.109069086965489503494086371273062927148224222898400746817465366592347962526694e-02")
_math_file(::Val{:pbe_jrgx_c}) = Val(:pbe_c)
_math_density(::Val{:pbe_jrgx_c}) = 1.0e-12
_math_external(::Val{:pbe_jrgx_c}) = ()
_math_defaults(::Val{:pbe_jrgx_c}, ::Type{Float64}) = (; beta = 0.03752636431497906, gamma = 0.031090690869654894)
_math_defaults(::Val{:pbe_jrgx_c}, ::Type{Float32}) = (; beta = 0.037526365f0, gamma = 0.031090692f0)
_math_defaults(::Val{:pbe_jrgx_c}, ::Type{BigFloat}) = (; beta = big"0.037526364314979061530", gamma = big"3.109069086965489503494086371273062927148224222898400746817465366592347962526694e-02")
_math_file(::Val{:pbe_mol_c}) = Val(:pbe_c)
_math_density(::Val{:pbe_mol_c}) = 1.0e-12
_math_external(::Val{:pbe_mol_c}) = ()
_math_defaults(::Val{:pbe_mol_c}, ::Type{Float64}) = (; beta = 0.08384, gamma = 0.031090690869654894)
_math_defaults(::Val{:pbe_mol_c}, ::Type{Float32}) = (; beta = 0.08384f0, gamma = 0.031090692f0)
_math_defaults(::Val{:pbe_mol_c}, ::Type{BigFloat}) = (; beta = big"0.08384", gamma = big"3.109069086965489503494086371273062927148224222898400746817465366592347962526694e-02")
_math_file(::Val{:pbe_sol_c}) = Val(:pbe_c)
_math_density(::Val{:pbe_sol_c}) = 1.0e-12
_math_external(::Val{:pbe_sol_c}) = ()
_math_defaults(::Val{:pbe_sol_c}, ::Type{Float64}) = (; beta = 0.046, gamma = 0.031090690869654894)
_math_defaults(::Val{:pbe_sol_c}, ::Type{Float32}) = (; beta = 0.046f0, gamma = 0.031090692f0)
_math_defaults(::Val{:pbe_sol_c}, ::Type{BigFloat}) = (; beta = big"0.046", gamma = big"3.109069086965489503494086371273062927148224222898400746817465366592347962526694e-02")
_math_file(::Val{:pbefe_c}) = Val(:pbe_c)
_math_density(::Val{:pbefe_c}) = 1.0e-12
_math_external(::Val{:pbefe_c}) = ()
_math_defaults(::Val{:pbefe_c}, ::Type{Float64}) = (; beta = 0.043, gamma = 0.031090690869654894)
_math_defaults(::Val{:pbefe_c}, ::Type{Float32}) = (; beta = 0.043f0, gamma = 0.031090692f0)
_math_defaults(::Val{:pbefe_c}, ::Type{BigFloat}) = (; beta = big"0.043", gamma = big"3.109069086965489503494086371273062927148224222898400746817465366592347962526694e-02")
_math_file(::Val{:pbeint_c}) = Val(:pbe_c)
_math_density(::Val{:pbeint_c}) = 1.0e-12
_math_external(::Val{:pbeint_c}) = ()
_math_defaults(::Val{:pbeint_c}, ::Type{Float64}) = (; beta = 0.052, gamma = 0.031090690869654894)
_math_defaults(::Val{:pbeint_c}, ::Type{Float32}) = (; beta = 0.052f0, gamma = 0.031090692f0)
_math_defaults(::Val{:pbeint_c}, ::Type{BigFloat}) = (; beta = big"0.052", gamma = big"3.109069086965489503494086371273062927148224222898400746817465366592347962526694e-02")
_math_file(::Val{:rge2_c}) = Val(:pbe_c)
_math_density(::Val{:rge2_c}) = 1.0e-12
_math_external(::Val{:rge2_c}) = ()
_math_defaults(::Val{:rge2_c}, ::Type{Float64}) = (; beta = 0.053, gamma = 0.031090690869654894)
_math_defaults(::Val{:rge2_c}, ::Type{Float32}) = (; beta = 0.053f0, gamma = 0.031090692f0)
_math_defaults(::Val{:rge2_c}, ::Type{BigFloat}) = (; beta = big"0.053", gamma = big"3.109069086965489503494086371273062927148224222898400746817465366592347962526694e-02")
_math_file(::Val{:tm_pbe_c}) = Val(:pbe_c)
_math_density(::Val{:tm_pbe_c}) = 1.0e-12
_math_external(::Val{:tm_pbe_c}) = ()
_math_defaults(::Val{:tm_pbe_c}, ::Type{Float64}) = (; beta = -0.052728, gamma = -0.0156)
_math_defaults(::Val{:tm_pbe_c}, ::Type{Float32}) = (; beta = -0.052728f0, gamma = -0.0156f0)
_math_defaults(::Val{:tm_pbe_c}, ::Type{BigFloat}) = (; beta = big"-0.052728", gamma = big"-0.0156")
_math_file(::Val{:xpbe_c}) = Val(:pbe_c)
_math_density(::Val{:xpbe_c}) = 1.0e-12
_math_external(::Val{:xpbe_c}) = ()
_math_defaults(::Val{:xpbe_c}, ::Type{Float64}) = (; beta = 0.089809, gamma = 0.0204335576602504)
_math_defaults(::Val{:xpbe_c}, ::Type{Float32}) = (; beta = 0.089809f0, gamma = 0.020433558f0)
_math_defaults(::Val{:xpbe_c}, ::Type{BigFloat}) = (; beta = big"0.089809", gamma = big"0.02043355766025040154")
_math_constants(::Val{:pbe_c}, ::Type{Float64}) = (; _r1_8 = 0.125, _c1 = 0.2538728243908148, _c2 = 0.0634682060977037)
_math_constants(::Val{:pbe_c}, ::Type{Float32}) = (; _r1_8 = 0.125f0, _c1 = 0.2538728f0, _c2 = 0.0634682f0)
_math_constants(::Val{:pbe_c}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01", _c1 = big"2.538728243908148168098465003728648723712817297936336322172105063708803362600503e-01", _c2 = big"6.346820609770370420246162509321621809282043244840840805430262659272008406501258e-02")

@inline function _math_construct(::Val{:pbe_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1, _c2, _r1_8) = _math_constants(Val(:pbe_c), _R)
    (; beta, gamma) = _q
    _q5 = _r1_8 * gamma
    _q1 = (-1) / _q5
    _q10 = beta / gamma
    _q3 = _c1 * _q10
    _q2 = 1 / _q5
    _q4 = _q3^2
    _q6 = (-1) / gamma
    _q8 = _c2 * _q10
    _q7 = 1 / gamma
    _q9 = _q8^2
    _q11 = _q10^2
    return MathGGA{:pbe_c, _T, _P}((; _q..., _q5, _q1, _q10, _q3, _q2, _q4, _q6, _q8, _q7, _q9, _q11), (; lda_c_pw_mod = lda_c_pw_mod(_P)), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathGGA{:pbe_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    (; _q1, _q2, _q3, _q4, _q5) = _f.params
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
                return (_phi_^3, _phi_^2)
            end
        ), _z
    )
    _v4 = _v3[1]
    _v5 = _v3[2]
    _v7 = _math_through(
        @inline(
            function (_u6)
                local _A_ = fast_inv(_math_expm1(_q1 * _u6))
                return (_A_, _math_expm1(_q2 * _u6))
            end
        ), fast_div(_v1, _v4)
    )
    _A_ = _v7[1]
    _v8 = _v7[2]
    _v9 = fast_div(_sigma * _math_rpow(_n, Val(-7), Val(3)), _v5)
    _y_ = _A_ * _v9
    y = _q3 * _y_
    _v10 = 1 + y + _q4 * _y_^2
    _whole_ = _v4 * _math_log1p(fast_div(_v8, _v10))
    whole = _q5 * _whole_
    _H_ = _v4 * _math_log1p(_q3 * fast_div(_v9 * (1 + y), _v10))
    H = _q5 * _H_
    return _n * _math_select(_math_lt(1, _math_abs(y)), whole, _v1 + H)
end

@inline function _math_total(_f::MathGGA{:pbe_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    (; _q6, _q7, _q8, _q9, gamma) = _f.params
    _n = _p.n
    _sigma = _p.sigma
    _v1 = _component_per_particle(_c.lda_c_pw_mod, _p)
    _v3 = _math_through(
        @inline(
            function (_u2)
                local _A_ = fast_inv(_math_expm1(_q6 * _u2))
                return (_A_, _math_expm1(_q7 * _u2))
            end
        ), _v1
    )
    _A_ = _v3[1]
    _v4 = _v3[2]
    _v5 = _sigma * _math_rpow(_n, Val(-7), Val(3))
    _y_ = _A_ * _v5
    y = _q8 * _y_
    _v6 = 1 + y + _q9 * _y_^2
    _whole_ = _math_log1p(fast_div(_v4, _v6))
    whole = gamma * _whole_
    _H_ = _math_log1p(_q8 * fast_div(_v5 * (1 + y), _v6))
    H = gamma * _H_
    return _n * _math_select(_math_lt(1, _math_abs(y)), whole, _v1 + H)
end

@inline function _math_value(_f::MathGGA{:pbe_c}, rs, _z::MathZeta, _t2)
    _c = _f.components
    (; _q1, _q10, _q11, _q2, _q5) = _f.params
    _v1 = _component_value(_c.lda_c_pw_mod, rs, _z)
    _v3 = _math_through(
        @inline(
            function (_u2)
                local _u2_upf = _u2.upf
                local _u2_umf = _u2.umf
                local _phi_ = _math_rpow(_u2_upf, Val(2), Val(3)) + _math_rpow(_u2_umf, Val(2), Val(3))
                return _phi_^3
            end
        ), _z
    )
    _v5 = _math_through(
        @inline(
            function (_u4)
                local _A_ = fast_inv(_math_expm1(_q1 * _u4))
                return (_A_, _math_expm1(_q2 * _u4))
            end
        ), fast_div(_v1, _v3)
    )
    _A_ = _v5[1]
    _v6 = _v5[2]
    _y_ = _A_ * _t2
    y = _q10 * _y_
    _v7 = 1 + y + _q11 * _y_^2
    _whole_ = _v3 * _math_log1p(fast_div(_v6, _v7))
    whole = _q5 * _whole_
    _H_ = _v3 * _math_log1p(_q10 * fast_div(_t2 * (1 + y), _v7))
    H = _q5 * _H_
    return _math_select(_math_lt(1, _math_abs(y)), whole, _v1 + H)
end

@inline function _math_value(_f::MathGGA{:pbe_c}, rs, _z::MathUnpolarized, _t2)
    _c = _f.components
    (; _q10, _q11, _q6, _q7, gamma) = _f.params
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _component_value(_c.lda_c_pw_mod, _u1, _z)
                local _A_ = fast_inv(_math_expm1(_q6 * _v2))
                return (_A_, _math_expm1(_q7 * _v2), _v2)
            end
        ), rs
    )
    _A_ = _v3[1]
    _v4 = _v3[2]
    _v5 = _v3[3]
    _y_ = _A_ * _t2
    y = _q10 * _y_
    _v6 = 1 + y + _q11 * _y_^2
    _whole_ = _math_log1p(fast_div(_v4, _v6))
    whole = gamma * _whole_
    _H_ = _math_log1p(_q10 * fast_div(_t2 * (1 + y), _v6))
    H = gamma * _H_
    return _math_select(_math_lt(1, _math_abs(y)), whole, _v5 + H)
end

_math_shape(::MathGGA{:pbe_c}) = _ReducedTotal()
kind(::MathGGA{:pbe_c}) = :correlation
