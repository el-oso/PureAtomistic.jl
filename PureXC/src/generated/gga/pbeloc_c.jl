# Written by gen/convert.jl from math/gga/pbeloc_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pbeloc_c}) = Val(:pbeloc_c)
_math_density(::Val{:pbeloc_c}) = 1.0e-11
_math_external(::Val{:pbeloc_c}) = ()
_math_defaults(::Val{:pbeloc_c}, ::Type{Float64}) = (; a = 0.08, b0 = 0.0375, gamma = 0.031090690869654894)
_math_defaults(::Val{:pbeloc_c}, ::Type{Float32}) = (; a = 0.08f0, b0 = 0.0375f0, gamma = 0.031090692f0)
_math_defaults(::Val{:pbeloc_c}, ::Type{BigFloat}) = (; a = big"0.08", b0 = big"0.0375", gamma = big"3.109069086965489503494086371273062927148224222898400746817465366592347962526694e-02")
_math_constants(::Val{:pbeloc_c}, ::Type{Float64}) = (; _c1 = -0.38483473155912656, _c2 = 0.2538728243908148, _r1_8 = 0.125, _c3 = 0.0634682060977037)
_math_constants(::Val{:pbeloc_c}, ::Type{Float32}) = (; _c1 = -0.38483474f0, _c2 = 0.2538728f0, _r1_8 = 0.125f0, _c3 = 0.0634682f0)
_math_constants(::Val{:pbeloc_c}, ::Type{BigFloat}) = (; _c1 = big"-3.848347315591265829009327763367651103887188962429795909707867343141382089439326e-01", _c2 = big"2.538728243908148168098465003728648723712817297936336322172105063708803362600503e-01", _r1_8 = big"1.25e-01", _c3 = big"6.346820609770370420246162509321621809282043244840840805430262659272008406501258e-02")

@inline function _math_construct(::Val{:pbeloc_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2, _c3, _r1_8) = _math_constants(Val(:pbeloc_c), _R)
    (; a, gamma) = _q
    _q1 = _c2 * a
    _q6 = _r1_8 * gamma
    _q2 = (-1) / _q6
    _q11 = 1 / gamma
    _q3 = _c2 * _q11
    _q5 = 1 / _q6
    _q4 = _q3^2
    _q7 = _c3 * a
    _q8 = (-1) / gamma
    _q9 = _c3 * _q11
    _q10 = _q9^2
    return MathGGA{:pbeloc_c, _T, _P}((; _q..., _q1, _q6, _q2, _q11, _q3, _q5, _q4, _q7, _q8, _q9, _q10), (; lda_c_pw_mod = lda_c_pw_mod(_P)), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathGGA{:pbeloc_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:pbeloc_c), _R)
    (; _q1, _q2, _q3, _q4, _q5, _q6, b0) = _f.params
    _n = _p.n
    _sigma = _p.sigma
    _z = _p.z
    _v2 = _math_through(@inline((_u1) -> (_math_rpow(_u1, Val(-7), Val(3)), _math_expm1(_c1 * _math_rpow(_u1, Val(-2), Val(3))))), _n)
    _v3 = _v2[1]
    _v4 = _v2[2]
    _v6 = _math_through(
        @inline(
            function (_u5)
                local _u5_upf = _u5.upf
                local _u5_umf = _u5.umf
                local _phi_ = _math_rpow(_u5_upf, Val(2), Val(3)) + _math_rpow(_u5_umf, Val(2), Val(3))
                return (_phi_^2, _phi_^3)
            end
        ), _z
    )
    _v7 = _v6[1]
    _v8 = _v6[2]
    _v9 = fast_div(_sigma * _v3, _v7)
    beta = b0 - _q1 * (_v9 * _v4)
    _v10 = _component_per_particle(_c.lda_c_pw_mod, _p)
    _v11 = fast_div(_v10, _v8)
    _A_ = fast_div(beta, _math_expm1(_q2 * _v11))
    _y_ = _A_ * _v9
    y = _q3 * _y_
    _v12 = 1 + y + _q4 * _y_^2
    _whole_ = _v8 * _math_log1p(fast_div(_math_expm1(_q5 * _v11), _v12))
    whole = _q6 * _whole_
    _H_ = _v8 * _math_log1p(_q3 * fast_div((beta * _v9) * (1 + y), _v12))
    H = _q6 * _H_
    return _n * _math_select(_math_lt(1, y), whole, _v10 + H)
end

@inline function _math_total(_f::MathGGA{:pbeloc_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:pbeloc_c), _R)
    (; _q10, _q11, _q7, _q8, _q9, b0, gamma) = _f.params
    _n = _p.n
    _sigma = _p.sigma
    _v2 = _math_through(@inline((_u1) -> (_math_rpow(_u1, Val(-7), Val(3)), _math_expm1(_c1 * _math_rpow(_u1, Val(-2), Val(3))))), _n)
    _v3 = _v2[1]
    _v4 = _v2[2]
    _v5 = _sigma * _v3
    beta = b0 - _q7 * (_v5 * _v4)
    _v6 = _component_per_particle(_c.lda_c_pw_mod, _p)
    _A_ = fast_div(beta, _math_expm1(_q8 * _v6))
    _y_ = _A_ * _v5
    y = _q9 * _y_
    _v7 = 1 + y + _q10 * _y_^2
    _whole_ = _math_log1p(fast_div(_math_expm1(_q11 * _v6), _v7))
    whole = gamma * _whole_
    _H_ = _math_log1p(_q9 * fast_div((beta * _v5) * (1 + y), _v7))
    H = gamma * _H_
    return _n * _math_select(_math_lt(1, y), whole, _v6 + H)
end

_math_shape(::MathGGA{:pbeloc_c}) = _ReducedTotal()
kind(::MathGGA{:pbeloc_c}) = :correlation
