# Written by gen/convert.jl from math/lda/lda_c_pz.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lda_c_pz}) = Val(:lda_c_pz)
_math_external(::Val{:lda_c_pz}) = ()
_math_defaults(::Val{:lda_c_pz}, ::Type{Float64}) = (; A0 = 0.0311, A1 = 0.01555, B0 = -0.048, B1 = -0.0269, C0 = 0.002, C1 = 0.0007, D0 = -0.0116, D1 = -0.0048, beta10 = 1.0529, beta11 = 1.3981, beta20 = 0.3334, beta21 = 0.2611, gamma0 = -0.1423, gamma1 = -0.0843)
_math_defaults(::Val{:lda_c_pz}, ::Type{Float32}) = (; A0 = 0.0311f0, A1 = 0.01555f0, B0 = -0.048f0, B1 = -0.0269f0, C0 = 0.002f0, C1 = 0.0007f0, D0 = -0.0116f0, D1 = -0.0048f0, beta10 = 1.0529f0, beta11 = 1.3981f0, beta20 = 0.3334f0, beta21 = 0.2611f0, gamma0 = -0.1423f0, gamma1 = -0.0843f0)
_math_defaults(::Val{:lda_c_pz}, ::Type{BigFloat}) = (; A0 = big"0.0311", A1 = big"0.01555", B0 = big"-0.048", B1 = big"-0.0269", C0 = big"0.0020", C1 = big"0.0007", D0 = big"-0.0116", D1 = big"-0.0048", beta10 = big"1.0529", beta11 = big"1.3981", beta20 = big"0.3334", beta21 = big"0.2611", gamma0 = big"-0.1423", gamma1 = big"-0.0843")
_math_file(::Val{:ob_pz_c}) = Val(:lda_c_pz)
_math_external(::Val{:ob_pz_c}) = ()
_math_defaults(::Val{:ob_pz_c}, ::Type{Float64}) = (; A0 = 0.031091, A1 = 0.015545, B0 = -0.046644, B1 = -0.025599, C0 = 0.00419, C1 = 0.00329, D0 = -0.00983, D1 = -0.003, beta10 = 0.56371, beta11 = 1.11846, beta20 = 0.27358, beta21 = 0.18797, gamma0 = -0.103756, gamma1 = -0.065951)
_math_defaults(::Val{:ob_pz_c}, ::Type{Float32}) = (; A0 = 0.031091f0, A1 = 0.015545f0, B0 = -0.046644f0, B1 = -0.025599f0, C0 = 0.00419f0, C1 = 0.00329f0, D0 = -0.00983f0, D1 = -0.003f0, beta10 = 0.56371f0, beta11 = 1.11846f0, beta20 = 0.27358f0, beta21 = 0.18797f0, gamma0 = -0.103756f0, gamma1 = -0.065951f0)
_math_defaults(::Val{:ob_pz_c}, ::Type{BigFloat}) = (; A0 = big"0.031091", A1 = big"0.015545", B0 = big"-0.046644", B1 = big"-0.025599", C0 = big"0.00419", C1 = big"0.00329", D0 = big"-0.00983", D1 = big"-0.00300", beta10 = big"0.56371", beta11 = big"1.11846", beta20 = big"0.27358", beta21 = big"0.18797", gamma0 = big"-0.103756", gamma1 = big"-0.065951")
_math_file(::Val{:pz_mod_c}) = Val(:lda_c_pz)
_math_external(::Val{:pz_mod_c}) = ()
_math_defaults(::Val{:pz_mod_c}, ::Type{Float64}) = (; A0 = 0.0311, A1 = 0.01555, B0 = -0.048, B1 = -0.0269, C0 = 0.0020191519406228, C1 = 0.00069255121311694, D0 = -0.011632066378913, D1 = -0.00480126353790614, beta10 = 1.0529, beta11 = 1.3981, beta20 = 0.3334, beta21 = 0.2611, gamma0 = -0.1423, gamma1 = -0.0843)
_math_defaults(::Val{:pz_mod_c}, ::Type{Float32}) = (; A0 = 0.0311f0, A1 = 0.01555f0, B0 = -0.048f0, B1 = -0.0269f0, C0 = 0.002019152f0, C1 = 0.0006925512f0, D0 = -0.011632066f0, D1 = -0.0048012636f0, beta10 = 1.0529f0, beta11 = 1.3981f0, beta20 = 0.3334f0, beta21 = 0.2611f0, gamma0 = -0.1423f0, gamma1 = -0.0843f0)
_math_defaults(::Val{:pz_mod_c}, ::Type{BigFloat}) = (; A0 = big"0.0311", A1 = big"0.01555", B0 = big"-0.048", B1 = big"-0.0269", C0 = big"0.0020191519406228", C1 = big"0.00069255121311694", D0 = big"-0.0116320663789130", D1 = big"-0.00480126353790614", beta10 = big"1.0529", beta11 = big"1.3981", beta20 = big"0.3334", beta21 = big"0.2611", gamma0 = big"-0.1423", gamma1 = big"-0.0843")
_math_constants(::Val{:lda_c_pz}, ::Type{Float64}) = (; _c1 = 0.6203504908994, _c2 = 1.9236610509315364, _c3 = 0.7876233178997433)
_math_constants(::Val{:lda_c_pz}, ::Type{Float32}) = (; _c1 = 0.6203505f0, _c2 = 1.923661f0, _c3 = 0.78762335f0)
_math_constants(::Val{:lda_c_pz}, ::Type{BigFloat}) = (; _c1 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01", _c2 = big"1.92366105093153631975945812327526830548087239630068049494513043699025809106909e+00", _c3 = big"7.876233178997432505280115362411661790364128683798459141582596470206836937300677e-01")

@inline function _math_construct(::Val{:lda_c_pz}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1, _c3) = _math_constants(Val(:lda_c_pz), _R)
    (; C0, C1, D0, D1, beta10, beta11, beta20, beta21) = _q
    _q1 = _c1 * C0
    _q2 = _c1 * D0
    _q3 = _c3 * beta10
    _q4 = _c1 * beta20
    _q5 = _c1 * C1
    _q6 = _c1 * D1
    _q7 = _c3 * beta11
    _q8 = _c1 * beta21
    return MathLDA{:lda_c_pz, _T, _P}((; _q..., _q1, _q2, _q3, _q4, _q5, _q6, _q7, _q8), (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:lda_c_pz}, _p::MathPoint, _a, _b)
    _R = _math_type(_p.n)
    (; _c1, _c2) = _math_constants(Val(:lda_c_pz), _R)
    (; A0, A1, B0, B1, _q1, _q2, _q3, _q4, _q5, _q6, _q7, _q8, gamma0, gamma1) = _f.params
    _n = _p.n
    _z = _p.z
    _v7 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_invcbrt(_u1)
                local _v3 = _c1 * _v2
                local _v4 = fast_log(_v3)
                local _v5 = _v2 * _v4
                local _v6 = _math_rpow(_u1, Val(-1), Val(6))
                local e0 = _math_select(_math_lt(_v3, 1), B0 + A0 * _v4 + _q1 * _v5 + _q2 * _v2, fast_div(gamma0, 1 + _q3 * _v6 + _q4 * _v2))
                local e1 = _math_select(_math_lt(_v3, 1), B1 + A1 * _v4 + _q5 * _v5 + _q6 * _v2, fast_div(gamma1, 1 + _q7 * _v6 + _q8 * _v2))
                return (e0, e1 - e0)
            end
        ), _n
    )
    e0 = _v7[1]
    _v8 = _v7[2]
    _v10 = _math_through(
        @inline(
            function (_u9)
                local _u9_upf = _u9.upf
                local _u9_umf = _u9.umf
                return _math_rpow(_u9_upf, Val(4), Val(3)) + _math_rpow(_u9_umf, Val(4), Val(3))
            end
        ), _z
    )
    _f_ = -2 + _v10
    return _n * (e0 + _c2 * (_v8 * _f_))
end

@inline function _math_total(_f::MathLDA{:lda_c_pz}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:lda_c_pz), _R)
    (; A0, B0, _q1, _q2, _q3, _q4, gamma0) = _f.params
    _n = _p.n
    _v5 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_invcbrt(_u1)
                local _v3 = _c1 * _v2
                local _v4 = fast_log(_v3)
                local e0 = _math_select(_math_lt(_v3, 1), B0 + A0 * _v4 + _q1 * (_v2 * _v4) + _q2 * _v2, fast_div(gamma0, 1 + _q3 * _math_rpow(_u1, Val(-1), Val(6)) + _q4 * _v2))
                return _u1 * e0
            end
        ), _n
    )
    return _v5
end

_math_shape(::MathLDA{:lda_c_pz}) = _JointTotal()
kind(::MathLDA{:lda_c_pz}) = :correlation
