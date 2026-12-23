# Written by gen/convert.jl from math/lda/zlp_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:zlp_k}) = Val(:zlp_k)
_math_external(::Val{:zlp_k}) = ()
_math_defaults(::Val{:zlp_k}, ::Type{Float64}) = (; C = 3.2372, k = 0.00196)
_math_defaults(::Val{:zlp_k}, ::Type{Float32}) = (; C = 3.2372f0, k = 0.00196f0)
_math_defaults(::Val{:zlp_k}, ::Type{BigFloat}) = (; C = big"3.2372", k = big"0.00196")
_math_constants(::Val{:zlp_k}, ::Type{Float64}) = (; rw = 0.6203504908994, _c2 = 0.38483473155912656, _r1_2 = 0.5)
_math_constants(::Val{:zlp_k}, ::Type{Float32}) = (; rw = 0.6203505f0, _c2 = 0.38483474f0, _r1_2 = 0.5f0)
_math_constants(::Val{:zlp_k}, ::Type{BigFloat}) = (; rw = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01", _c2 = big"3.848347315591265829009327763367651103887188962429795909707867343141382089439326e-01", _r1_2 = big"5e-01")

@inline function _math_construct(::Val{:zlp_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2, _r1_2, rw) = _math_constants(Val(:zlp_k), _R)
    (; C, k) = _q
    _q4 = rw * C / _c2
    _q3 = rw * k / rw
    _q1 = 1 / _q3
    _q2 = _r1_2 * _q4
    return MathLDA{:zlp_k, _T, _P}((; _q..., _q4, _q3, _q1, _q2), (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:zlp_k}, _p::MathPoint, _a, _b)
    (; _q1, _q2, _q3) = _f.params
    _n = _p.n
    _z = _p.z
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _d_ = fast_cbrt(_u1)
                return (_math_rpow(_u1, Val(2), Val(3)), _d_ * fast_log1p(_q1 * fast_invcbrt(_u1)))
            end
        ), _n
    )
    _v3 = _v2[1]
    _v4 = _v2[2]
    _g_ = _math_through(
        @inline(
            function (_u5)
                local _u5_upf = _u5.upf
                local _u5_umf = _u5.umf
                local _g_ = _math_rpow(_u5_upf, Val(5), Val(3)) + _math_rpow(_u5_umf, Val(5), Val(3))
                return _g_
            end
        ), _z
    )
    return _q2 * (_n * ((_v3 * _g_) * (1 - _q3 * _v4)))
end

@inline function _math_total(_f::MathLDA{:zlp_k}, _p::_MathRestricted, _a, _b)
    (; _q1, _q3, _q4) = _f.params
    _n = _p.n
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _d_ = fast_cbrt(_u1)
                return _math_rpow(_u1, Val(5), Val(3)) * (1 - _q3 * (_d_ * fast_log1p(_q1 * fast_invcbrt(_u1))))
            end
        ), _n
    )
    return _q4 * _v2
end

_math_shape(::MathLDA{:zlp_k}) = _JointTotal()
kind(::MathLDA{:zlp_k}) = :kinetic
