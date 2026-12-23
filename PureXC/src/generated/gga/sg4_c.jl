# Written by gen/convert.jl from math/gga/sg4_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:sg4_c}) = Val(:sg4_c)
_math_density(::Val{:sg4_c}) = 1.0e-12
_math_external(::Val{:sg4_c}) = ()
_math_defaults(::Val{:sg4_c}, ::Type{Float64}) = (; alpha_c = 0.8, mu_c = 0.262, sigma_c = 0.07)
_math_defaults(::Val{:sg4_c}, ::Type{Float32}) = (; alpha_c = 0.8f0, mu_c = 0.262f0, sigma_c = 0.07f0)
_math_defaults(::Val{:sg4_c}, ::Type{BigFloat}) = (; alpha_c = big"0.8", mu_c = big"0.262", sigma_c = big"0.07")
_math_constants(::Val{:sg4_c}, ::Type{Float64}) = (; _c1 = -0.38483473155912656, _r1_2 = 0.5, _c2 = -257.3117475433186, _c3 = 8.165557512219824, _c4 = 66.67632948536959, _c5 = 257.3117475433186, _c6 = 0.0038863363587068617, _c7 = -32.16396844291482, _c8 = 2.041389378054956, _c9 = 4.1672705928355995, _c10 = 32.16396844291482, gamma = 0.031090690869654894, _c12 = 9.869604401089358, _c13 = 0.5038579406844897, _c14 = 0.12791583849331106, _c15 = 0.2519289703422449)
_math_constants(::Val{:sg4_c}, ::Type{Float32}) = (; _c1 = -0.38483474f0, _r1_2 = 0.5f0, _c2 = -257.31174f0, _c3 = 8.165558f0, _c4 = 66.67633f0, _c5 = 257.31174f0, _c6 = 0.0038863365f0, _c7 = -32.163967f0, _c8 = 2.0413895f0, _c9 = 4.1672707f0, _c10 = 32.163967f0, gamma = 0.031090692f0, _c12 = 9.869604f0, _c13 = 0.503858f0, _c14 = 0.12791584f0, _c15 = 0.251929f0)
_math_constants(::Val{:sg4_c}, ::Type{BigFloat}) = (; _c1 = big"-3.848347315591265829009327763367651103887188962429795909707867343141382089439326e-01", _r1_2 = big"5e-01", _c2 = big"-2.573117475433185689657607229667612859069454464118649826563460048281985820412273e+02", _c3 = big"8.165557512219823864267493857546635800331289061376996699051456124519894142330203e+00", _c4 = big"6.667632948536959895642092822310907326224246601502502168953189829024824453344973e+01", _c5 = big"2.573117475433185689657607229667612859069454464118649826563460048281985820412273e+02", _c6 = big"3.886336358706861879367607964091328658935280278623000933521831708240434953158367e-03", _c7 = big"-3.216396844291482112072009037084516073836818080148312283204325060352482275515341e+01", _c8 = big"2.041389378054955966066873464386658950082822265344249174762864031129973535582551e+00", _c9 = big"4.167270592835599934776308013944317078890154125939063855595743643140515283340608e+00", _c10 = big"3.216396844291482112072009037084516073836818080148312283204325060352482275515341e+01", gamma = big"3.109069086965489503494086371273062927148224222898400746817465366592347962526694e-02", _c12 = big"9.869604401089358618834490999876151135313699407240790626413349376220044822419144e+00", _c13 = big"5.038579406844897753733128109306530361661451641824132007541140811887307290251706e-01", _c14 = big"1.279158384933110610599439531111581075884220547188718105670503276414286559037067e-01", _c15 = big"2.519289703422448876866564054653265180830725820912066003770570405943653645125853e-01")

@inline function _math_construct(::Val{:sg4_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c12, _c13, _c14, _c15) = _math_constants(Val(:sg4_c), _R)
    (; alpha_c, mu_c, sigma_c) = _q
    _q1 = 3 * mu_c / _c12
    _q2 = _c13 * sigma_c
    _q3 = _c14 * alpha_c
    _q4 = _c15 * sigma_c
    return MathGGA{:sg4_c, _T, _P}((; _q..., _q1, _q2, _q3, _q4), (; lda_c_pw_mod = lda_c_pw_mod(_P)), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathGGA{:sg4_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1, _c2, _c3, _c4, _c5, _c6, _r1_2) = _math_constants(Val(:sg4_c), _R)
    (; _q1, _q2, _q3) = _f.params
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
                local _g_ = _math_rpow(_u5_upf, Val(2), Val(3)) + _math_rpow(_u5_umf, Val(2), Val(3))
                local g = _r1_2 * _g_
                return (_g_^2, _g_^3, fast_log(g))
            end
        ), _z
    )
    _v7 = _v6[1]
    _v8 = _v6[2]
    _v9 = _v6[3]
    _v10 = fast_div(_sigma * _v3, _v7)
    beta = _q1 - _q2 * (fast_sqrt(_v10) * _v4)
    _v11 = _component_per_particle(_c.lda_c_pw_mod, _p)
    _v12 = fast_div(_v11, _v8)
    _A_ = fast_div(beta, _math_expm1(_c2 * _v12))
    _w_ = _A_ * _v10
    w = _c3 * _w_
    _lp_ = _math_rpow(_v10, Val(3), Val(2)) * _v9
    lp = _q3 * _lp_
    _v13 = _math_exp(lp)
    _v14 = 1 + w + _c4 * _w_^2
    _whole_ = _v8 * _math_log1p(fast_div(_math_expm1(_c5 * _v12), _v14))
    _H_ = _v8 * _math_log1p(_c3 * fast_div((beta * _v10) * (1 + w), _v14))
    _v15 = _math_select(_math_lt(1, w), _c6 * (_v13 * _whole_) - _math_expm1(lp) * _v11, _v11 + _c6 * (_v13 * _H_))
    return _n * _v15
end

@inline function _math_total(_f::MathGGA{:sg4_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1, _c10, _c7, _c8, _c9, gamma) = _math_constants(Val(:sg4_c), _R)
    (; _q1, _q4) = _f.params
    _n = _p.n
    _sigma = _p.sigma
    _v2 = _math_through(@inline((_u1) -> (_math_rpow(_u1, Val(-7), Val(3)), _math_expm1(_c1 * _math_rpow(_u1, Val(-2), Val(3))))), _n)
    _v3 = _v2[1]
    _v4 = _v2[2]
    _v5 = _sigma * _v3
    beta = _q1 - _q4 * (fast_sqrt(_v5) * _v4)
    _v6 = _component_per_particle(_c.lda_c_pw_mod, _p)
    _A_ = fast_div(beta, _math_expm1(_c7 * _v6))
    _w_ = _A_ * _v5
    w = _c8 * _w_
    _v7 = 1 + w + _c9 * _w_^2
    _whole_ = _math_log1p(fast_div(_math_expm1(_c10 * _v6), _v7))
    whole = gamma * _whole_
    _H_ = _math_log1p(_c8 * fast_div((beta * _v5) * (1 + w), _v7))
    H = gamma * _H_
    return _n * _math_select(_math_lt(1, w), whole, _v6 + H)
end

_math_shape(::MathGGA{:sg4_c}) = _ReducedTotal()
kind(::MathGGA{:sg4_c}) = :correlation
