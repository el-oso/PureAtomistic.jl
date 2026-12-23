# Written by gen/convert.jl from math/lda/vwn_2_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:vwn_2_c}) = Val(:vwn_2_c)
_math_external(::Val{:vwn_2_c}) = ()
_math_defaults(::Val{:vwn_2_c}, ::Type{Float64}) = (; b = 1.06835, c = 11.4813, x0 = -0.228344)
_math_defaults(::Val{:vwn_2_c}, ::Type{Float32}) = (; b = 1.06835f0, c = 11.4813f0, x0 = -0.228344f0)
_math_defaults(::Val{:vwn_2_c}, ::Type{BigFloat}) = (; b = big"1.06835", c = big"11.4813", x0 = big"-0.228344")
_math_constants(::Val{:vwn_2_c}, ::Type{Float64}) = (; _c1 = 0.6203504908994, _c2 = 1.5752466357994865, _c3 = 0.7876233178997433, _c4 = 0.00987581566084038, _c5 = 1.9236610509315364)
_math_constants(::Val{:vwn_2_c}, ::Type{Float32}) = (; _c1 = 0.6203505f0, _c2 = 1.5752467f0, _c3 = 0.78762335f0, _c4 = 0.009875815f0, _c5 = 1.923661f0)
_math_constants(::Val{:vwn_2_c}, ::Type{BigFloat}) = (; _c1 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01", _c2 = big"1.575246635799486501056023072482332358072825736759691828316519294041367387460135e+00", _c3 = big"7.876233178997432505280115362411661790364128683798459141582596470206836937300677e-01", _c4 = big"9.875815660840380986247722785541038843703970848463217674650921925806974301483526e-03", _c5 = big"1.92366105093153631975945812327526830548087239630068049494513043699025809106909e+00")

@inline function _math_construct(::Val{:vwn_2_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c3) = _math_constants(Val(:vwn_2_c), _R)
    (; b, c, x0) = _q
    _q1 = _c3 * b
    _Q_p = sqrt(4 * c - b^2)
    _q3 = 2 * b / _Q_p
    _q4 = b * x0 / (x0^2 + b * x0 + c)
    _q5 = 2 * (b + 2 * x0) / _Q_p
    return MathLDA{:vwn_2_c, _T, _P}((; _q..., _q1, _Q_p, _q3, _q4, _q5), (; lda_c_vwn = lda_c_vwn(_P), lda_c_vwn_rpa = lda_c_vwn_rpa(_P)), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:vwn_2_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1, _c2, _c3, _c4, _c5) = _math_constants(Val(:vwn_2_c), _R)
    (; _Q_p, _q1, _q3, _q4, _q5, b, c, x0) = _f.params
    _eps = _p.z.threshold
    _n = _p.n
    _z = _p.z
    _v6 = _math_through(
        @inline(
            function (_u1)
                local _R = _math_type(_u1)
                local _v2 = fast_invcbrt(_u1)
                local _v3 = _c1 * _v2
                local _v4 = _math_zeta(convert(_R, 0), _eps)
                local e0 = _component_value(_c.lda_c_vwn, _v3, _v4)
                local _y_ = _math_rpow(_u1, Val(-1), Val(6))
                local X = c + _v3 + _q1 * _y_
                local angle = fast_atan(fast_div(_Q_p, b + _c2 * _y_))
                local y = _c3 * _y_
                local _stiffness_ = fast_log(_c1 * fast_div(_v2, X)) + _q3 * angle - _q4 * (fast_log(fast_div((-x0 + y)^2, X)) + _q5 * angle)
                local _v5 = _math_zeta(convert(_R, 1), _eps)
                local gap_rpa = _component_value(_c.lda_c_vwn_rpa, _v3, _v5) - _component_value(_c.lda_c_vwn_rpa, _v3, _v4)
                local gap = _component_value(_c.lda_c_vwn, _v3, _v5) - e0
                return (e0, -_c4 * _stiffness_ - gap_rpa, gap)
            end
        ), _n
    )
    e0 = _v6[1]
    _v7 = _v6[2]
    gap = _v6[3]
    _v10 = _math_through(
        @inline(
            function (_u8)
                local _u8_upf = _u8.upf
                local _u8_umf = _u8.umf
                local _u8_up = _u8.up
                local _u8_um = _u8.um
                local _u8_zeta = _u8.zeta
                local _v9 = _math_rpow(_u8_upf, Val(4), Val(3)) + _math_rpow(_u8_umf, Val(4), Val(3))
                local _f_ = -2 + _v9
                return (_f_ * ((_u8_up * _u8_um) * (1 + _u8_zeta^2)), _v9)
            end
        ), _z
    )
    _v11 = _v10[1]
    _v12 = _v10[2]
    _f_ = -2 + _v12
    return _n * (e0 + _c5 * (_v11 * _v7) + _c5 * (_f_ * gap))
end

@inline function _math_total(_f::MathLDA{:vwn_2_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:vwn_2_c), _R)
    _n = _p.n
    _z = _p.z
    _v2 = _math_through(
        @inline(
            function (_u1)
                local e0 = _component_value(_c.lda_c_vwn, _c1 * fast_invcbrt(_u1), _z)
                return _u1 * e0
            end
        ), _n
    )
    return _v2
end

_math_shape(::MathLDA{:vwn_2_c}) = _JointTotal()
kind(::MathLDA{:vwn_2_c}) = :correlation
