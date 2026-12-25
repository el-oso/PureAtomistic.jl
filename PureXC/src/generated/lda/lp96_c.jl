# Written by gen/convert.jl from math/lda/lp96_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lp96_c}) = Val(:lp96_c)
_math_external(::Val{:lp96_c}) = ()
_math_defaults(::Val{:lp96_c}, ::Type{Float64}) = (; c0 = -0.0603, c1 = 0.0175, c2 = -0.00053)
_math_defaults(::Val{:lp96_c}, ::Type{Float32}) = (; c0 = -0.0603f0, c1 = 0.0175f0, c2 = -0.00053f0)
_math_defaults(::Val{:lp96_c}, ::Type{BigFloat}) = (; c0 = big"-0.0603", c1 = big"0.0175", c2 = big"-0.00053")

@inline function _math_construct(::Val{:lp96_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathLDA{:lp96_c, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:lp96_c}, _p::MathPoint, _a, _b)
    (; c0, c1, c2) = _f.params
    _n = _p.n
    _v2 = _math_through(
        @inline(
            function (_u1)
                local ell = fast_invcbrt(_u1)
                return _u1 * _math_poly(ell, (c0, c1, c2))
            end
        ), _n
    )
    return _v2
end

@inline function _math_total(_f::MathLDA{:lp96_c}, _p::_MathRestricted, _a, _b)
    (; c0, c1, c2) = _f.params
    _n = _p.n
    _v2 = _math_through(
        @inline(
            function (_u1)
                local ell = fast_invcbrt(_u1)
                return _u1 * _math_poly(ell, (c0, c1, c2))
            end
        ), _n
    )
    return _v2
end

_math_shape(::MathLDA{:lp96_c}) = _DensityTotal()
kind(::MathLDA{:lp96_c}) = :correlation
