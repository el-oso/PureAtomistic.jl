# Written by gen/convert.jl from math/lda/csc_1d_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:csc_1d_c}) = Val(:csc_1d_c)
_math_external(::Val{:csc_1d_c}) = ()
_math_defaults(::Val{:csc_1d_c}, ::Type{Float64}) = (; A0 = 18.4, A1 = 5.24, C0 = 7.501, C1 = 1.568, D0 = 0.10185, D1 = 0.12856, E0 = 0.012827, E1 = 0.003201, al0 = 1.511, al1 = 0.0538, be0 = 0.258, be1 = 1.56e-5, m0 = 4.424, m1 = 2.958)
_math_defaults(::Val{:csc_1d_c}, ::Type{Float32}) = (; A0 = 18.4f0, A1 = 5.24f0, C0 = 7.501f0, C1 = 1.568f0, D0 = 0.10185f0, D1 = 0.12856f0, E0 = 0.012827f0, E1 = 0.003201f0, al0 = 1.511f0, al1 = 0.0538f0, be0 = 0.258f0, be1 = 1.56f-5, m0 = 4.424f0, m1 = 2.958f0)
_math_defaults(::Val{:csc_1d_c}, ::Type{BigFloat}) = (; A0 = big"18.40", A1 = big"5.24", C0 = big"7.501", C1 = big"1.568", D0 = big"0.10185", D1 = big"0.12856", E0 = big"0.012827", E1 = big"0.003201", al0 = big"1.511", al1 = big"0.0538", be0 = big"0.258", be1 = big"0.0000156", m0 = big"4.424", m1 = big"2.958")
_math_constants(::Val{:csc_1d_c}, ::Type{Float64}) = (; _r1_2 = 0.5, _rm1_2 = -0.5, _r1_4 = 0.25, _r1_8 = 0.125)
_math_constants(::Val{:csc_1d_c}, ::Type{Float32}) = (; _r1_2 = 0.5f0, _rm1_2 = -0.5f0, _r1_4 = 0.25f0, _r1_8 = 0.125f0)
_math_constants(::Val{:csc_1d_c}, ::Type{BigFloat}) = (; _r1_2 = big"5e-01", _rm1_2 = big"-5e-01", _r1_4 = big"2.5e-01", _r1_8 = big"1.25e-01")

@inline function _math_construct(::Val{:csc_1d_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _r1_2, _r1_4, _r1_8) = _math_constants(Val(:csc_1d_c), _R)
    (; C0, C1, D0, D1, E0, E1, al0, al1) = _q
    _q1 = _r1_4 * E0
    _q2 = _r1_2 * al0
    _q3 = _r1_4 * C0
    _q4 = _r1_8 * D0
    _q5 = _r1_4 * E1
    _q6 = _r1_2 * al1
    _q7 = _r1_4 * C1
    _q8 = _r1_8 * D1
    return MathLDA{:csc_1d_c, _T, _P}((; _q..., _q1, _q2, _q3, _q4, _q5, _q6, _q7, _q8), (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:csc_1d_c}, _p::MathPoint, _a, _b)
    _R = _math_type(_p.n)
    (; _r1_2, _rm1_2) = _math_constants(Val(:csc_1d_c), _R)
    (; A0, A1, _q1, _q2, _q3, _q4, _q5, _q6, _q7, _q8, be0, be1, m0, m1) = _f.params
    _n = _p.n
    zeta = _p.z.zeta
    _v6 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_inv(_u1)
                local _v3 = _r1_2 * _v2
                local _v4 = _math_rpow(_u1, Val(-2), Val(1))
                local _v5 = _math_rpow(_u1, Val(-3), Val(1))
                local _eps0_ = fast_div((_v3 + _q1 * _v4) * fast_log1p(_q2 * _v2 + be0 * _math_pow(_v3, m0)), A0 + _q3 * _v4 + _q4 * _v5)
                local _eps1_ = fast_div((_v3 + _q5 * _v4) * fast_log1p(_q6 * _v2 + be1 * _math_pow(_v3, m1)), A1 + _q7 * _v4 + _q8 * _v5)
                local eps1 = _rm1_2 * _eps1_
                return (_eps0_, eps1 + _r1_2 * _eps0_)
            end
        ), _n
    )
    _eps0_ = _v6[1]
    _v7 = _v6[2]
    eps0 = _rm1_2 * _eps0_
    return _n * (eps0 + _v7 * zeta^2)
end

@inline function _math_total(_f::MathLDA{:csc_1d_c}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _r1_2, _rm1_2) = _math_constants(Val(:csc_1d_c), _R)
    (; A0, _q1, _q2, _q3, _q4, be0, m0) = _f.params
    _n = _p.n
    _v5 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_inv(_u1)
                local _v3 = _r1_2 * _v2
                local _v4 = _math_rpow(_u1, Val(-2), Val(1))
                local _eps0_ = fast_div((_v3 + _q1 * _v4) * fast_log1p(_q2 * _v2 + be0 * _math_pow(_v3, m0)), A0 + _q3 * _v4 + _q4 * _math_rpow(_u1, Val(-3), Val(1)))
                return _u1 * _eps0_
            end
        ), _n
    )
    return _rm1_2 * _v5
end

_math_shape(::MathLDA{:csc_1d_c}) = _JointTotal()
kind(::MathLDA{:csc_1d_c}) = :correlation
