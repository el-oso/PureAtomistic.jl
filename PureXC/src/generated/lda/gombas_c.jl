# Written by gen/convert.jl from math/lda/gombas_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:gombas_c}) = Val(:gombas_c)
_math_external(::Val{:gombas_c}) = ()
_math_defaults(::Val{:gombas_c}, ::Type{Float64}) = (; a1 = -0.0357, a2 = 0.0562, b1 = -0.0311, b2 = 2.39)
_math_defaults(::Val{:gombas_c}, ::Type{Float32}) = (; a1 = -0.0357f0, a2 = 0.0562f0, b1 = -0.0311f0, b2 = 2.39f0)
_math_defaults(::Val{:gombas_c}, ::Type{BigFloat}) = (; a1 = big"-0.0357", a2 = big"0.0562", b1 = big"-0.0311", b2 = big"2.39")

@inline function _math_construct(::Val{:gombas_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathLDA{:gombas_c, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:gombas_c}, _p::MathPoint, _a, _b)
    (; a1, a2, b1, b2) = _f.params
    _n = _p.n
    _v3 = _math_through(
        @inline(
            function (_u1)
                local y = fast_invcbrt(_u1)
                local _v2 = _u1 * (fast_div(a1, 1 + a2 * y) + b1 * fast_log1p(b2 * fast_cbrt(_u1)))
                return _v2
            end
        ), _n
    )
    return _v3
end

@inline function _math_total(_f::MathLDA{:gombas_c}, _p::_MathRestricted, _a, _b)
    (; a1, a2, b1, b2) = _f.params
    _n = _p.n
    _v3 = _math_through(
        @inline(
            function (_u1)
                local y = fast_invcbrt(_u1)
                local _v2 = _u1 * (fast_div(a1, 1 + a2 * y) + b1 * fast_log1p(b2 * fast_cbrt(_u1)))
                return _v2
            end
        ), _n
    )
    return _v3
end

_math_shape(::MathLDA{:gombas_c}) = _DensityTotal()
kind(::MathLDA{:gombas_c}) = :correlation
