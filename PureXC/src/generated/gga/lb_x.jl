# Written by gen/convert.jl from math/gga/lb_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lb_x}) = Val(:lb_x)
_math_external(::Val{:lb_x}) = ()
_math_defaults(::Val{:lb_x}, ::Type{Float64}) = (; alpha = 1.0, beta = 0.05, x_far = 300.0)
_math_defaults(::Val{:lb_x}, ::Type{Float32}) = (; alpha = 1.0f0, beta = 0.05f0, x_far = 300.0f0)
_math_defaults(::Val{:lb_x}, ::Type{BigFloat}) = (; alpha = big"1.0", beta = big"0.05", x_far = big"300.0")
_math_file(::Val{:lbm_x}) = Val(:lb_x)
_math_external(::Val{:lbm_x}) = ()
_math_defaults(::Val{:lbm_x}, ::Type{Float64}) = (; alpha = 1.19, beta = 0.01, x_far = 300.0)
_math_defaults(::Val{:lbm_x}, ::Type{Float32}) = (; alpha = 1.19f0, beta = 0.01f0, x_far = 300.0f0)
_math_defaults(::Val{:lbm_x}, ::Type{BigFloat}) = (; alpha = big"1.19", beta = big"0.01", x_far = big"300.0")
_math_constants(::Val{:lb_x}, ::Type{Float64}) = (; _r1_3 = 0.3333333333333333, _c1 = 1.2407009817988)
_math_constants(::Val{:lb_x}, ::Type{Float32}) = (; _r1_3 = 0.33333334f0, _c1 = 1.240701f0)
_math_constants(::Val{:lb_x}, ::Type{BigFloat}) = (; _r1_3 = big"3.333333333333333333333333333333333333333333333333333333333333333333333333333348e-01", _c1 = big"1.240700981798800033336013624095556334701572400372003240197913779826293812120064e+00")

@inline function _math_construct(::Val{:lb_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1) = _math_constants(Val(:lb_x), _R)
    (; alpha, beta) = _q
    _q2 = _c1 * alpha
    _q1 = 3 * beta
    return MathPotential{:lb_x, _T, _P}((; _q..., _q2, _q1), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_potential(_f::MathPotential{:lb_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _r1_3) = _math_constants(Val(:lb_x), _R)
    (; _q1, _q2, beta, x_far) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    corr_s = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_sqrt(_u1)
                local _near_s_ = fast_div(_u1, 1 + _q1 * (_u1 * _b88_h(_u1)))
                local near_s = beta * _near_s_
                local _v3 = _math_max(_v2, x_far)
                local _far_s_ = fast_div(_v3, fast_log(2 * _v3))
                local far_s = _r1_3 * _far_s_
                local corr_s = _math_select(_math_lt(_v2, x_far), near_s, far_s)
                return corr_s
            end
        ), sigma_s * _math_rpow(n_s, Val(-8), Val(3))
    )
    return -(_q2 + corr_s) * fast_cbrt(n_s)
end
_math_potential_inputs(::MathPotential{:lb_x}) = (true, false, false)
