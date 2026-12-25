# Written by gen/convert.jl from math/lda/lp96_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lp96_k}) = Val(:lp96_k)
_math_external(::Val{:lp96_k}) = ()
_math_defaults(::Val{:lp96_k}, ::Type{Float64}) = (; C1 = 0.03777, C2 = -0.01002, C3 = 0.00039)
_math_defaults(::Val{:lp96_k}, ::Type{Float32}) = (; C1 = 0.03777f0, C2 = -0.01002f0, C3 = 0.00039f0)
_math_defaults(::Val{:lp96_k}, ::Type{BigFloat}) = (; C1 = big"0.03777", C2 = big"-0.01002", C3 = big"0.00039")

@inline function _math_construct(::Val{:lp96_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathLDA{:lp96_k, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:lp96_k}, _p::MathPoint, _a, _b)
    (; C1, C2, C3) = _f.params
    _n = _p.n
    _v2 = _math_through(
        @inline(
            function (_u1)
                local d = fast_invcbrt(_u1)
                return _u1 * (C1 + C2 * d + C3 * _math_rpow(_u1, Val(-2), Val(3)))
            end
        ), _n
    )
    return _v2
end

@inline function _math_total(_f::MathLDA{:lp96_k}, _p::_MathRestricted, _a, _b)
    (; C1, C2, C3) = _f.params
    _n = _p.n
    _v2 = _math_through(
        @inline(
            function (_u1)
                local d = fast_invcbrt(_u1)
                return _u1 * (C1 + C2 * d + C3 * _math_rpow(_u1, Val(-2), Val(3)))
            end
        ), _n
    )
    return _v2
end

_math_shape(::MathLDA{:lp96_k}) = _DensityTotal()
kind(::MathLDA{:lp96_k}) = :kinetic
