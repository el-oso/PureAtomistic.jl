# Written by gen/convert.jl from math/lda/loos_1d_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:loos_1d_c}) = Val(:loos_1d_c)
_math_external(::Val{:loos_1d_c}) = ()
_math_defaults(::Val{:loos_1d_c}, ::Type{Float64}) = (; eps1 = 0.00714, eta1 = 0.359933, k = 0.3083)
_math_defaults(::Val{:loos_1d_c}, ::Type{Float32}) = (; eps1 = 0.00714f0, eta1 = 0.359933f0, k = 0.3083f0)
_math_defaults(::Val{:loos_1d_c}, ::Type{BigFloat}) = (; eps1 = big"0.00714", eta1 = big"0.359933", k = big"0.3083")
_math_constants(::Val{:loos_1d_c}, ::Type{Float64}) = (; _c1 = 6.675754132818691, _c2 = 0.13707783890401887, _c3 = 1.6689385332046727)
_math_constants(::Val{:loos_1d_c}, ::Type{Float32}) = (; _c1 = 6.675754f0, _c2 = 0.13707784f0, _c3 = 1.6689385f0)
_math_constants(::Val{:loos_1d_c}, ::Type{BigFloat}) = (; _c1 = big"6.675754132818690967121318945622470559445589894551133651268606161931062783709072e+00", _c2 = big"1.370778389040188697060345972205020991015791584338998698112965191141672892002669e-01", _c3 = big"1.668938533204672741780329736405617639861397473637783412817151540482765695927268e+00")

@inline function _math_construct(::Val{:loos_1d_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1, _c2, _c3) = _math_constants(Val(:loos_1d_c), _R)
    (; eps1, eta1, k) = _q
    _q1 = 2 * k
    _q3 = 2 * (-_c1 * k + _math_low_power(k, 3, 2) * eta1)
    _q4 = 4 * (-_c2 + eps1 / k)
    _q5 = 8 * eps1
    _q2 = _c3 * k
    return MathLDA{:loos_1d_c, _T, _P}((; _q..., _q1, _q3, _q4, _q5, _q2), (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:loos_1d_c}, _p::MathPoint, _a, _b)
    (; _q1, _q2, _q3, _q4, _q5) = _f.params
    _n = _p.n
    _v6 = _math_through(
        @inline(
            function (_u1)
                local _v2 = 1 + fast_sqrt(1 + fast_div(_q1, _u1))
                local _v3 = _math_rpow(_v2, Val(-2), Val(1))
                local _v_ = fast_inv(_v2)
                local _v4 = 1 - 2 * _v_
                local _v5 = -_q2 * _v4^3 + _q3 * (_v_ * _v4^2) + _q4 * (_v3 * _v4) + _q5 * _math_rpow(_v2, Val(-3), Val(1))
                return _u1 * (_v3 * _v5)
            end
        ), _n
    )
    return 4 * _v6
end

@inline function _math_total(_f::MathLDA{:loos_1d_c}, _p::_MathRestricted, _a, _b)
    (; _q1, _q2, _q3, _q4, _q5) = _f.params
    _n = _p.n
    _v6 = _math_through(
        @inline(
            function (_u1)
                local _v2 = 1 + fast_sqrt(1 + fast_div(_q1, _u1))
                local _v3 = _math_rpow(_v2, Val(-2), Val(1))
                local _v_ = fast_inv(_v2)
                local _v4 = 1 - 2 * _v_
                local _v5 = -_q2 * _v4^3 + _q3 * (_v_ * _v4^2) + _q4 * (_v3 * _v4) + _q5 * _math_rpow(_v2, Val(-3), Val(1))
                return _u1 * (_v3 * _v5)
            end
        ), _n
    )
    return 4 * _v6
end

_math_shape(::MathLDA{:loos_1d_c}) = _DensityTotal()
kind(::MathLDA{:loos_1d_c}) = :correlation
