# Written by gen/convert.jl from math/lda/vwn_1_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:vwn_1_c}) = Val(:vwn_1_c)
_math_external(::Val{:vwn_1_c}) = ()
_math_defaults(::Val{:vwn_1_c}, ::Type{Float64}) = (;)
_math_defaults(::Val{:vwn_1_c}, ::Type{Float32}) = (;)
_math_defaults(::Val{:vwn_1_c}, ::Type{BigFloat}) = (;)
_math_constants(::Val{:vwn_1_c}, ::Type{Float64}) = (; _c1 = 0.6203504908994, _c2 = 1.9236610509315364)
_math_constants(::Val{:vwn_1_c}, ::Type{Float32}) = (; _c1 = 0.6203505f0, _c2 = 1.923661f0)
_math_constants(::Val{:vwn_1_c}, ::Type{BigFloat}) = (; _c1 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01", _c2 = big"1.92366105093153631975945812327526830548087239630068049494513043699025809106909e+00")

@inline function _math_construct(::Val{:vwn_1_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathLDA{:vwn_1_c, _T, _P}(_q, (; lda_c_vwn = lda_c_vwn(_P)), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:vwn_1_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1, _c2) = _math_constants(Val(:vwn_1_c), _R)
    _eps = _p.z.threshold
    _n = _p.n
    _z = _p.z
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _u1_upf = _u1.upf
                local _u1_umf = _u1.umf
                return _math_rpow(_u1_upf, Val(4), Val(3)) + _math_rpow(_u1_umf, Val(4), Val(3))
            end
        ), _z
    )
    _f_ = -2 + _v2
    _v5 = _math_through(
        @inline(
            function (_u3)
                local _R = _math_type(_u3)
                local _v4 = _c1 * fast_invcbrt(_u3)
                return (_component_value(_c.lda_c_vwn, _v4, _math_zeta(convert(_R, 0), _eps)), _component_value(_c.lda_c_vwn, _v4, _math_zeta(convert(_R, 1), _eps)))
            end
        ), _n
    )
    _v6 = _v5[1]
    _v7 = _v5[2]
    return _n * ((1 - _c2 * _f_) * _v6 + _c2 * (_f_ * _v7))
end

@inline function _math_total(_f::MathLDA{:vwn_1_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:vwn_1_c), _R)
    _n = _p.n
    _z = _p.z
    _v2 = _math_through(@inline((_u1) -> _u1 * _component_value(_c.lda_c_vwn, _c1 * fast_invcbrt(_u1), _z)), _n)
    return _v2
end

_math_shape(::MathLDA{:vwn_1_c}) = _JointTotal()
kind(::MathLDA{:vwn_1_c}) = :correlation
