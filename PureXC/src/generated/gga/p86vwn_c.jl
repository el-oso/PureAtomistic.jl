# Written by gen/convert.jl from math/gga/p86vwn_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:p86vwn_c}) = Val(:p86vwn_c)
_math_external(::Val{:p86vwn_c}) = ()
_math_defaults(::Val{:p86vwn_c}, ::Type{Float64}) = (; Cc = 0.002568, Cx = 0.001667, alpha = 0.023266, beta = 7.389e-6, delta = 0.472, ftilde = 0.11, gamma = 8.723, nine_pi_root = 1.745)
_math_defaults(::Val{:p86vwn_c}, ::Type{Float32}) = (; Cc = 0.002568f0, Cx = 0.001667f0, alpha = 0.023266f0, beta = 7.389f-6, delta = 0.472f0, ftilde = 0.11f0, gamma = 8.723f0, nine_pi_root = 1.745f0)
_math_defaults(::Val{:p86vwn_c}, ::Type{BigFloat}) = (; Cc = big"0.002568", Cx = big"0.001667", alpha = big"0.023266", beta = big"7.389e-6", delta = big"0.472", ftilde = big"0.11", gamma = big"8.723", nine_pi_root = big"1.745")
_math_file(::Val{:p86vwn_ft_c}) = Val(:p86vwn_c)
_math_external(::Val{:p86vwn_ft_c}) = ()
_math_defaults(::Val{:p86vwn_ft_c}, ::Type{Float64}) = (; Cc = 0.002568, Cx = 0.001667, alpha = 0.023266, beta = 7.389e-6, delta = 0.472, ftilde = 0.11, gamma = 8.723, nine_pi_root = 1.745415106125124)
_math_defaults(::Val{:p86vwn_ft_c}, ::Type{Float32}) = (; Cc = 0.002568f0, Cx = 0.001667f0, alpha = 0.023266f0, beta = 7.389f-6, delta = 0.472f0, ftilde = 0.11f0, gamma = 8.723f0, nine_pi_root = 1.7454151f0)
_math_defaults(::Val{:p86vwn_ft_c}, ::Type{BigFloat}) = (; Cc = big"0.002568", Cx = big"0.001667", alpha = big"0.023266", beta = big"7.389e-6", delta = big"0.472", ftilde = big"0.11", gamma = big"8.723", nine_pi_root = big"1.7454151061251239789")
_math_constants(::Val{:p86vwn_c}, ::Type{Float64}) = (; _c1 = 1.4142135623730951, _c2 = 0.6203504908994, _c3 = 0.38483473155912656, _c4 = 2387.32414637843)
_math_constants(::Val{:p86vwn_c}, ::Type{Float32}) = (; _c1 = 1.4142135f0, _c2 = 0.6203505f0, _c3 = 0.38483474f0, _c4 = 2387.3242f0)
_math_constants(::Val{:p86vwn_c}, ::Type{BigFloat}) = (; _c1 = big"1.414213562373095048801688724209698078569671875376948073176679737990732478462102e+00", _c2 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01", _c3 = big"3.848347315591265829009327763367651103887188962429795909707867343141382089439326e-01", _c4 = big"2.387324146378430036533256450587715430516894686106846731215010160883451964513386e+03")

@inline function _math_construct(::Val{:p86vwn_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2, _c3, _c4) = _math_constants(Val(:p86vwn_c), _R)
    (; Cc, Cx, alpha, beta, delta, ftilde, gamma, nine_pi_root) = _q
    _q1 = _c2 * alpha
    _q2 = _c3 * beta
    _q3 = _c2 * gamma
    _q4 = _c3 * delta
    _q5 = _c4 * beta
    _q6 = -(nine_pi_root * ftilde) * (Cx + Cc)
    return MathGGA{:p86vwn_c, _T, _P}((; _q..., _q1, _q2, _q3, _q4, _q5, _q6), (; lda_c_vwn = lda_c_vwn(_P)), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathGGA{:p86vwn_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:p86vwn_c), _R)
    (; Cc, Cx, _q1, _q2, _q3, _q4, _q5, _q6) = _f.params
    _z = _p.z
    n = _p.n
    sigma = _p.sigma
    _v5 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_invcbrt(_u1)
                local _v3 = _math_rpow(_u1, Val(-2), Val(3))
                local _v4 = fast_div(Cc + _q1 * _v2 + _q2 * _v3, 1 + _q3 * _v2 + _q4 * _v3 + fast_div(_q5, _u1))
                local C = Cx + _v4
                return (fast_inv(C), _math_rpow(_u1, Val(-7), Val(3)), _v4)
            end
        ), n
    )
    _v6 = _v5[1]
    _v7 = _v5[2]
    _v8 = _v5[3]
    g2 = sigma * _v7
    _Phi_ = _v6 * fast_sqrt(g2)
    C = Cx + _v8
    _d_ = _math_through(
        @inline(
            function (_u9)
                local _u9_upf = _u9.upf
                local _u9_umf = _u9.umf
                local _d_ = fast_sqrt(_math_rpow(_u9_upf, Val(5), Val(3)) + _math_rpow(_u9_umf, Val(5), Val(3)))
                return _d_
            end
        ), _z
    )
    return n * (_component_per_particle(_c.lda_c_vwn, _p) + _c1 * fast_div((_math_exp(_q6 * _Phi_) * C) * g2, _d_))
end

@inline function _math_total(_f::MathGGA{:p86vwn_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    (; Cc, Cx, _q1, _q2, _q3, _q4, _q5, _q6) = _f.params
    n = _p.n
    sigma = _p.sigma
    _v5 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_invcbrt(_u1)
                local _v3 = _math_rpow(_u1, Val(-2), Val(3))
                local _v4 = fast_div(Cc + _q1 * _v2 + _q2 * _v3, 1 + _q3 * _v2 + _q4 * _v3 + fast_div(_q5, _u1))
                local C = Cx + _v4
                return (fast_inv(C), _math_rpow(_u1, Val(-7), Val(3)), _v4)
            end
        ), n
    )
    _v6 = _v5[1]
    _v7 = _v5[2]
    _v8 = _v5[3]
    g2 = sigma * _v7
    _Phi_ = _v6 * fast_sqrt(g2)
    C = Cx + _v8
    return n * (_component_per_particle(_c.lda_c_vwn, _p) + (_math_exp(_q6 * _Phi_) * C) * g2)
end

_math_shape(::MathGGA{:p86vwn_c}) = _ReducedTotal()
kind(::MathGGA{:p86vwn_c}) = :correlation
