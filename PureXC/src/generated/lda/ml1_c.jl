# Written by gen/convert.jl from math/lda/ml1_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:ml1_c}) = Val(:ml1_c)
_math_external(::Val{:ml1_c}) = ()
_math_defaults(::Val{:ml1_c}, ::Type{Float64}) = (; D = 6.187335, b1 = 2.763169, b2 = 1.757515, b3 = 1.741397, b4 = 0.568985, b5 = 1.572202, b6 = 1.885389, fc = 0.2026, q0 = 0.084)
_math_defaults(::Val{:ml1_c}, ::Type{Float32}) = (; D = 6.187335f0, b1 = 2.763169f0, b2 = 1.757515f0, b3 = 1.741397f0, b4 = 0.568985f0, b5 = 1.572202f0, b6 = 1.885389f0, fc = 0.2026f0, q0 = 0.084f0)
_math_defaults(::Val{:ml1_c}, ::Type{BigFloat}) = (; D = big"6.187335", b1 = big"2.763169", b2 = big"1.757515", b3 = big"1.741397", b4 = big"0.568985", b5 = big"1.572202", b6 = big"1.885389", fc = big"0.2026", q0 = big"0.084")
_math_file(::Val{:ml2_c}) = Val(:ml1_c)
_math_external(::Val{:ml2_c}) = ()
_math_defaults(::Val{:ml2_c}, ::Type{Float64}) = (; D = 6.187335, b1 = 2.763169, b2 = 1.757515, b3 = 1.741397, b4 = 0.568985, b5 = 1.572202, b6 = 1.885389, fc = 0.266, q0 = 0.5)
_math_defaults(::Val{:ml2_c}, ::Type{Float32}) = (; D = 6.187335f0, b1 = 2.763169f0, b2 = 1.757515f0, b3 = 1.741397f0, b4 = 0.568985f0, b5 = 1.572202f0, b6 = 1.885389f0, fc = 0.266f0, q0 = 0.5f0)
_math_defaults(::Val{:ml2_c}, ::Type{BigFloat}) = (; D = big"6.187335", b1 = big"2.763169", b2 = big"1.757515", b3 = big"1.741397", b4 = big"0.568985", b5 = big"1.572202", b6 = big"1.885389", fc = big"0.266", q0 = big"0.5")
_math_constants(::Val{:ml1_c}, ::Type{Float64}) = (; _r1_4 = 0.25, _r1_2 = 0.5)
_math_constants(::Val{:ml1_c}, ::Type{Float32}) = (; _r1_4 = 0.25f0, _r1_2 = 0.5f0)
_math_constants(::Val{:ml1_c}, ::Type{BigFloat}) = (; _r1_4 = big"2.5e-01", _r1_2 = big"5e-01")

@inline function _math_construct(::Val{:ml1_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple) where {_T, _P}
    _R = _P
    (; _r1_2) = _math_constants(Val(:ml1_c), _R)
    (; D, b2, b3, b4, b5, b6, fc, q0) = _q
    _q1 = b2 * (D * fc)
    _q3 = b4 / (D * fc)
    _q2 = b3 / (D * fc)
    _q4 = b5 / (D * fc)
    _q5 = b6 / (D * fc)^2
    _q6 = b2 * (_r1_2 * (D * (fc * (1^q0 + 1^q0))))
    _q8 = b4 / (_r1_2 * (D * (fc * (1^q0 + 1^q0))))
    _q7 = b3 / (_r1_2 * (D * (fc * (1^q0 + 1^q0))))
    _q9 = b5 / (_r1_2 * (D * (fc * (1^q0 + 1^q0))))
    _q10 = b6 / (_r1_2 * (D * (fc * (1^q0 + 1^q0))))^2
    return MathLDA{:ml1_c, _T, _P}((; _q..., _q1, _q3, _q2, _q4, _q5, _q6, _q8, _q7, _q9, _q10), (;), _math_thresholds(_T))
end

@inline function _math_total(_f::MathLDA{:ml1_c}, _p::MathPoint, _a, _b)
    _R = _math_type(_p.n)
    (; _r1_4) = _math_constants(Val(:ml1_c), _R)
    (; _q1, _q2, _q3, _q4, _q5, b1, q0) = _f.params
    _z = _p.z
    n = _p.n
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _u1_up = _u1.up
                local _u1_um = _u1.um
                local _u1_upf = _u1.upf
                local _u1_umf = _u1.umf
                local _v2 = _u1_up * _u1_um
                local _az_ = _math_pow(_u1_upf, q0) + _math_pow(_u1_umf, q0)
                local bz = _math_cbrt(_v2) / (fast_cbrt(_u1_upf) + fast_cbrt(_u1_umf))
                return (_v2, _az_, bz)
            end
        ), _z
    )
    _v4 = _v3[1]
    _az_ = _v3[2]
    bz = _v3[3]
    _k_ = (fast_cbrt(n) * _az_) * bz
    Q = _math_through(
        @inline(
            function (_u5)
                local _v6 = inv(_u5)
                local _v7 = -b1 / (1 + _q1 * _u5) + _q2 * (fast_log1p(_q3 * _v6) / _u5) + _q4 * _v6
                local Q = _v7 - _q5 * inv(_u5^2)
                return Q
            end
        ), _k_
    )
    return _r1_4 * (n * ((n * _v4) * Q))
end

@inline function _math_total(_f::MathLDA{:ml1_c}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _r1_4) = _math_constants(Val(:ml1_c), _R)
    (; _q10, _q6, _q7, _q8, _q9, b1) = _f.params
    n = _p.n
    _v4 = _math_through(
        @inline(
            function (_u1)
                local _k_ = fast_cbrt(_u1)
                local _v2 = fast_invcbrt(_u1)
                local _v3 = -b1 / (1 + _q6 * _k_) + _q7 * (fast_log1p(_q8 * _v2) * _v2) + _q9 * _v2
                local Q = _v3 - _q10 * _math_rpow(_u1, Val(-2), Val(3))
                return _u1^2 * Q
            end
        ), n
    )
    return _r1_4 * _v4
end

_math_shape(::MathLDA{:ml1_c}) = _JointTotal()
kind(::MathLDA{:ml1_c}) = :correlation
