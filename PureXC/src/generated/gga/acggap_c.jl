# Written by gen/convert.jl from math/gga/acggap_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:acggap_c}) = Val(:acggap_c)
_math_density(::Val{:acggap_c}) = 1.0e-14
_math_external(::Val{:acggap_c}) = ()
_math_defaults(::Val{:acggap_c}, ::Type{Float64}) = (; b1 = 0.5, b2 = 0.16667, b3 = 0.29633, beta0 = 0.06672455060314922, c_ac = 1.467, m_t = 4.5)
_math_defaults(::Val{:acggap_c}, ::Type{Float32}) = (; b1 = 0.5f0, b2 = 0.16667f0, b3 = 0.29633f0, beta0 = 0.06672455f0, c_ac = 1.467f0, m_t = 4.5f0)
_math_defaults(::Val{:acggap_c}, ::Type{BigFloat}) = (; b1 = big"0.5", b2 = big"0.16667", b3 = big"0.29633", beta0 = big"0.06672455060314922", c_ac = big"1.467", m_t = big"4.5")
_math_constants(::Val{:acggap_c}, ::Type{Float64}) = (; _c1 = -257.3117475433186, _c2 = 0.5038579406844897, _c3 = 257.3117475433186, _c4 = 0.0038863363587068617, _c5 = -32.16396844291482, _c6 = 0.2519289703422449, _c7 = 32.16396844291482, gamma = 0.031090690869654894, _c9 = 0.6203504908994, _c10 = 0.2538728243908148, _c11 = 0.0634682060977037)
_math_constants(::Val{:acggap_c}, ::Type{Float32}) = (; _c1 = -257.31174f0, _c2 = 0.503858f0, _c3 = 257.31174f0, _c4 = 0.0038863365f0, _c5 = -32.163967f0, _c6 = 0.251929f0, _c7 = 32.163967f0, gamma = 0.031090692f0, _c9 = 0.6203505f0, _c10 = 0.2538728f0, _c11 = 0.0634682f0)
_math_constants(::Val{:acggap_c}, ::Type{BigFloat}) = (; _c1 = big"-2.573117475433185689657607229667612859069454464118649826563460048281985820412273e+02", _c2 = big"5.038579406844897753733128109306530361661451641824132007541140811887307290251706e-01", _c3 = big"2.573117475433185689657607229667612859069454464118649826563460048281985820412273e+02", _c4 = big"3.886336358706861879367607964091328658935280278623000933521831708240434953158367e-03", _c5 = big"-3.216396844291482112072009037084516073836818080148312283204325060352482275515341e+01", _c6 = big"2.519289703422448876866564054653265180830725820912066003770570405943653645125853e-01", _c7 = big"3.216396844291482112072009037084516073836818080148312283204325060352482275515341e+01", gamma = big"3.109069086965489503494086371273062927148224222898400746817465366592347962526694e-02", _c9 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01", _c10 = big"2.538728243908148168098465003728648723712817297936336322172105063708803362600503e-01", _c11 = big"6.346820609770370420246162509321621809282043244840840805430262659272008406501258e-02")

@inline function _math_construct(::Val{:acggap_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c10, _c11, _c2, _c6, _c9, gamma) = _math_constants(Val(:acggap_c), _R)
    (; b1, b2, b3, beta0, c_ac) = _q
    _q2 = _c9 * b2
    _q1 = _c9 * b1
    _q3 = _c9 * b3
    _q4 = _c2 * c_ac
    _q5 = _c10 * (beta0 / gamma)
    _q6 = _q5^2
    _q7 = _c6 * c_ac
    _q8 = _c11 * (beta0 / gamma)
    _q9 = _q8^2
    return MathGGA{:acggap_c, _T, _P}((; _q..., _q2, _q1, _q3, _q4, _q5, _q6, _q7, _q8, _q9), (; lda_c_pw_mod = lda_c_pw_mod(_P)), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathGGA{:acggap_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1, _c2, _c3, _c4) = _math_constants(Val(:acggap_c), _R)
    (; _q1, _q2, _q3, _q4, _q5, _q6, m_t) = _f.params
    _n = _p.n
    _sigma = _p.sigma
    _z = _p.z
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_invcbrt(_u1)
                local _beta_ = fast_div(1 + _q1 * (_v2 * (1 + _q2 * _v2)), 1 + _q1 * (_v2 * (1 + _q3 * _v2)))
                return (_beta_, _math_rpow(_u1, Val(-7), Val(3)))
            end
        ), _n
    )
    _beta_ = _v3[1]
    _v4 = _v3[2]
    _v5 = _component_per_particle(_c.lda_c_pw_mod, _p)
    _v8 = _math_through(
        @inline(
            function (_u6)
                local _u6_upf = _u6.upf
                local _u6_umf = _u6.umf
                local _v7 = _math_rpow(_u6_upf, Val(2), Val(3)) + _math_rpow(_u6_umf, Val(2), Val(3))
                local _g3_ = _v7^3
                return (_g3_, _v7^2)
            end
        ), _z
    )
    _g3_ = _v8[1]
    _v9 = _v8[2]
    _v10 = fast_div(_v5, _g3_)
    _A_ = fast_div(_beta_, _math_expm1(_c1 * _v10))
    _v13 = _math_through(
        @inline(
            function (_u11)
                local _v12 = fast_sqrt(_u11)
                return _u11 * fast_div(m_t + _c2 * _v12, m_t + _q4 * _v12)
            end
        ), fast_div(_sigma * _v4, _v9)
    )
    _w_ = _A_ * _v13
    w = _q5 * _w_
    _v14 = 1 + w + _q6 * _w_^2
    _whole_ = _g3_ * _math_log1p(fast_div(_math_expm1(_c3 * _v10), _v14))
    whole = _c4 * _whole_
    _H_ = _g3_ * _math_log1p(_q5 * fast_div((_beta_ * _v13) * (1 + w), _v14))
    H = _c4 * _H_
    return _n * _math_select(_math_lt(1, w), whole, _v5 + H)
end

@inline function _math_total(_f::MathGGA{:acggap_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c5, _c6, _c7, gamma) = _math_constants(Val(:acggap_c), _R)
    (; _q1, _q2, _q3, _q7, _q8, _q9, m_t) = _f.params
    _n = _p.n
    _sigma = _p.sigma
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_invcbrt(_u1)
                local _beta_ = fast_div(1 + _q1 * (_v2 * (1 + _q2 * _v2)), 1 + _q1 * (_v2 * (1 + _q3 * _v2)))
                return (_beta_, _math_rpow(_u1, Val(-7), Val(3)))
            end
        ), _n
    )
    _beta_ = _v3[1]
    _v4 = _v3[2]
    _v5 = _component_per_particle(_c.lda_c_pw_mod, _p)
    _A_ = fast_div(_beta_, _math_expm1(_c5 * _v5))
    _v8 = _math_through(
        @inline(
            function (_u6)
                local _v7 = fast_sqrt(_u6)
                return _u6 * fast_div(m_t + _c6 * _v7, m_t + _q7 * _v7)
            end
        ), _sigma * _v4
    )
    _w_ = _A_ * _v8
    w = _q8 * _w_
    _v9 = 1 + w + _q9 * _w_^2
    _whole_ = _math_log1p(fast_div(_math_expm1(_c7 * _v5), _v9))
    whole = gamma * _whole_
    _H_ = _math_log1p(_q8 * fast_div((_beta_ * _v8) * (1 + w), _v9))
    H = gamma * _H_
    return _n * _math_select(_math_lt(1, w), whole, _v5 + H)
end

_math_shape(::MathGGA{:acggap_c}) = _ReducedTotal()
kind(::MathGGA{:acggap_c}) = :correlation
