# Written by gen/convert.jl from math/gga/scan_e0_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:scan_e0_c}) = Val(:scan_e0_c)
_math_density(::Val{:scan_e0_c}) = 1.0e-14
_math_external(::Val{:scan_e0_c}) = ()
_math_defaults(::Val{:scan_e0_c}, ::Type{Float64}) = (;)
_math_defaults(::Val{:scan_e0_c}, ::Type{Float32}) = (;)
_math_defaults(::Val{:scan_e0_c}, ::Type{BigFloat}) = (;)
_math_constants(::Val{:scan_e0_c}, ::Type{Float64}) = (; _c1 = 0.06203504908994, _c2 = 0.11029831728191332, _c3 = -257.3117475433186, _rm1_4 = -0.25, _c4 = 2.1793726217081475, _c5 = 257.3117475433186, _c6 = 0.0038863363587068617, _r1_2 = 0.5, _c7 = -32.16396844291482, _c8 = 0.5448431554270369, _c9 = 32.16396844291482, gamma = 0.031090690869654894)
_math_constants(::Val{:scan_e0_c}, ::Type{Float32}) = (; _c1 = 0.06203505f0, _c2 = 0.11029832f0, _c3 = -257.31174f0, _rm1_4 = -0.25f0, _c4 = 2.1793725f0, _c5 = 257.31174f0, _c6 = 0.0038863365f0, _r1_2 = 0.5f0, _c7 = -32.163967f0, _c8 = 0.54484314f0, _c9 = 32.163967f0, gamma = 0.031090692f0)
_math_constants(::Val{:scan_e0_c}, ::Type{BigFloat}) = (; _c1 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600353e-02", _c2 = big"1.102983172819133229635716111820949581549697863930710880535945350265575198974737e-01", _c3 = big"-2.573117475433185689657607229667612859069454464118649826563460048281985820412273e+02", _rm1_4 = big"-2.5e-01", _c4 = big"2.179372621708147571132147358171552677300158440536780896239046086915177616252061e+00", _c5 = big"2.573117475433185689657607229667612859069454464118649826563460048281985820412273e+02", _c6 = big"3.886336358706861879367607964091328658935280278623000933521831708240434953158367e-03", _r1_2 = big"5e-01", _c7 = big"-3.216396844291482112072009037084516073836818080148312283204325060352482275515341e+01", _c8 = big"5.448431554270368927830368395428881693250396101341952240597615217287944040630152e-01", _c9 = big"3.216396844291482112072009037084516073836818080148312283204325060352482275515341e+01", gamma = big"3.109069086965489503494086371273062927148224222898400746817465366592347962526694e-02")

@inline function _math_construct(::Val{:scan_e0_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathGGA{:scan_e0_c, _T, _P}(_q, (; lda_c_pw_mod = lda_c_pw_mod(_P)), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathGGA{:scan_e0_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1, _c2, _c3, _c4, _c5, _c6, _r1_2, _rm1_4) = _math_constants(Val(:scan_e0_c), _R)
    _n = _p.n
    _sigma = _p.sigma
    _z = _p.z
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_invcbrt(_u1)
                local _beta_ = fast_div(1 + _c1 * _v2, 1 + _c2 * _v2)
                return (_beta_, _math_rpow(_u1, Val(-7), Val(3)))
            end
        ), _n
    )
    _beta_ = _v3[1]
    _v4 = _v3[2]
    _v5 = _component_per_particle(_c.lda_c_pw_mod, _p)
    _v7 = _math_through(
        @inline(
            function (_u6)
                local _u6_upf = _u6.upf
                local _u6_umf = _u6.umf
                local _ph_ = _math_rpow(_u6_upf, Val(2), Val(3)) + _math_rpow(_u6_umf, Val(2), Val(3))
                return (_ph_^3, _ph_^2)
            end
        ), _z
    )
    _v8 = _v7[1]
    _v9 = _v7[2]
    _v10 = fast_div(_v5, _v8)
    w1 = _math_expm1(_c3 * _v10)
    _A_ = fast_div(_beta_, w1)
    _v13 = _math_through(
        @inline(
            function (_u11)
                local _v12 = _rm1_4 * _math_log1p(_c4 * _u11)
                local g = _math_exp(_v12)
                local _om_ = _math_expm1(_v12)
                return (g, _om_)
            end
        ), _A_ * fast_div(_sigma * _v4, _v9)
    )
    g = _v13[1]
    _om_ = _v13[2]
    _whole_ = _v8 * _math_log1p(g * _math_expm1(_c5 * _v10))
    whole = _c6 * _whole_
    _H1_ = _v8 * _math_log1p(-w1 * _om_)
    H1 = _c6 * _H1_
    return _n * _math_select(_math_lt(g, _r1_2), whole, _v5 + H1)
end

@inline function _math_total(_f::MathGGA{:scan_e0_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1, _c2, _c7, _c8, _c9, _r1_2, _rm1_4, gamma) = _math_constants(Val(:scan_e0_c), _R)
    _n = _p.n
    _sigma = _p.sigma
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_invcbrt(_u1)
                local _beta_ = fast_div(1 + _c1 * _v2, 1 + _c2 * _v2)
                return (_beta_, _math_rpow(_u1, Val(-7), Val(3)))
            end
        ), _n
    )
    _beta_ = _v3[1]
    _v4 = _v3[2]
    _v5 = _component_per_particle(_c.lda_c_pw_mod, _p)
    w1 = _math_expm1(_c7 * _v5)
    _A_ = fast_div(_beta_, w1)
    _v8 = _math_through(
        @inline(
            function (_u6)
                local _v7 = _rm1_4 * _math_log1p(_c8 * _u6)
                local g = _math_exp(_v7)
                local _om_ = _math_expm1(_v7)
                return (g, _om_)
            end
        ), _A_ * (_sigma * _v4)
    )
    g = _v8[1]
    _om_ = _v8[2]
    _whole_ = _math_log1p(g * _math_expm1(_c9 * _v5))
    whole = gamma * _whole_
    _H1_ = _math_log1p(-w1 * _om_)
    H1 = gamma * _H1_
    return _n * _math_select(_math_lt(g, _r1_2), whole, _v5 + H1)
end

_math_shape(::MathGGA{:scan_e0_c}) = _ReducedTotal()
kind(::MathGGA{:scan_e0_c}) = :correlation
