# Written by gen/convert.jl from math/lda/rpa_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:rpa_c}) = Val(:rpa_c)
_math_external(::Val{:rpa_c}) = ()
_math_defaults(::Val{:rpa_c}, ::Type{Float64}) = (; A = 0.0622, B = -0.096, C = 0.018, D = -0.036)
_math_defaults(::Val{:rpa_c}, ::Type{Float32}) = (; A = 0.0622f0, B = -0.096f0, C = 0.018f0, D = -0.036f0)
_math_defaults(::Val{:rpa_c}, ::Type{BigFloat}) = (; A = big"0.0622", B = big"-0.096", C = big"0.018", D = big"-0.036")
_math_constants(::Val{:rpa_c}, ::Type{Float64}) = (; _c1 = 0.6203504908994, _r1_2 = 0.5)
_math_constants(::Val{:rpa_c}, ::Type{Float32}) = (; _c1 = 0.6203505f0, _r1_2 = 0.5f0)
_math_constants(::Val{:rpa_c}, ::Type{BigFloat}) = (; _c1 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01", _r1_2 = big"5e-01")

@inline function _math_construct(::Val{:rpa_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathLDA{:rpa_c, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:rpa_c}, _p::MathPoint, _a, _b)
    _R = _math_type(_p.n)
    (; _c1, _r1_2) = _math_constants(Val(:rpa_c), _R)
    (; A, B, C, D) = _f.params
    _n = _p.n
    _v4 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_invcbrt(_u1)
                local _v3 = fast_log(_c1 * _v2)
                local rydberg = B + A * _v3 + _c1 * (_v2 * (D + C * _v3))
                return _u1 * rydberg
            end
        ), _n
    )
    return _r1_2 * _v4
end

@inline function _math_total(_f::MathLDA{:rpa_c}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _c1, _r1_2) = _math_constants(Val(:rpa_c), _R)
    (; A, B, C, D) = _f.params
    _n = _p.n
    _v4 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_invcbrt(_u1)
                local _v3 = fast_log(_c1 * _v2)
                local rydberg = B + A * _v3 + _c1 * (_v2 * (D + C * _v3))
                return _u1 * rydberg
            end
        ), _n
    )
    return _r1_2 * _v4
end

_math_shape(::MathLDA{:rpa_c}) = _DensityTotal()
kind(::MathLDA{:rpa_c}) = :correlation
