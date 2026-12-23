# Written by gen/convert.jl from math/gga/pbe_vwn_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pbe_vwn_c}) = Val(:pbe_vwn_c)
_math_density(::Val{:pbe_vwn_c}) = 1.0e-12
_math_external(::Val{:pbe_vwn_c}) = ()
_math_defaults(::Val{:pbe_vwn_c}, ::Type{Float64}) = (; beta = 0.06672455060314922, gamma = 0.031090690869654894)
_math_defaults(::Val{:pbe_vwn_c}, ::Type{Float32}) = (; beta = 0.06672455f0, gamma = 0.031090692f0)
_math_defaults(::Val{:pbe_vwn_c}, ::Type{BigFloat}) = (; beta = big"0.06672455060314922", gamma = big"3.109069086965489503494086371273062927148224222898400746817465366592347962526694e-02")
_math_constants(::Val{:pbe_vwn_c}, ::Type{Float64}) = (; _r1_8 = 0.125, _c1 = 0.2538728243908148, _c2 = 0.0634682060977037)
_math_constants(::Val{:pbe_vwn_c}, ::Type{Float32}) = (; _r1_8 = 0.125f0, _c1 = 0.2538728f0, _c2 = 0.0634682f0)
_math_constants(::Val{:pbe_vwn_c}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01", _c1 = big"2.538728243908148168098465003728648723712817297936336322172105063708803362600503e-01", _c2 = big"6.346820609770370420246162509321621809282043244840840805430262659272008406501258e-02")

@inline function _math_construct(::Val{:pbe_vwn_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1, _c2, _r1_8) = _math_constants(Val(:pbe_vwn_c), _R)
    (; beta, gamma) = _q
    _q5 = _r1_8 * gamma
    _q1 = (-1) / _q5
    _q3 = _c1 * (beta / gamma)
    _q2 = 1 / _q5
    _q4 = _q3^2
    _q6 = (-1) / gamma
    _q8 = _c2 * (beta / gamma)
    _q7 = 1 / gamma
    _q9 = _q8^2
    return MathGGA{:pbe_vwn_c, _T, _P}((; _q..., _q5, _q1, _q3, _q2, _q4, _q6, _q8, _q7, _q9), (; lda_c_vwn = lda_c_vwn(_P)), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathGGA{:pbe_vwn_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    (; _q1, _q2, _q3, _q4, _q5) = _f.params
    _n = _p.n
    _sigma = _p.sigma
    _z = _p.z
    _v1 = _component_per_particle(_c.lda_c_vwn, _p)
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
    return _n * _math_select(_math_lt(1, y), whole, _v1 + H)
end

@inline function _math_total(_f::MathGGA{:pbe_vwn_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    (; _q6, _q7, _q8, _q9, gamma) = _f.params
    _n = _p.n
    _sigma = _p.sigma
    _v1 = _component_per_particle(_c.lda_c_vwn, _p)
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
    return _n * _math_select(_math_lt(1, y), whole, _v1 + H)
end

_math_shape(::MathGGA{:pbe_vwn_c}) = _ReducedTotal()
kind(::MathGGA{:pbe_vwn_c}) = :correlation
