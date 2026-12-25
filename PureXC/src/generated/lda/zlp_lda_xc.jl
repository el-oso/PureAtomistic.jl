# Written by gen/convert.jl from math/lda/zlp_lda_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:zlp_lda_xc}) = Val(:zlp_lda_xc)
_math_external(::Val{:zlp_lda_xc}) = ()
_math_defaults(::Val{:zlp_lda_xc}, ::Type{Float64}) = (; a = 0.93222, k = 0.00947362)
_math_defaults(::Val{:zlp_lda_xc}, ::Type{Float32}) = (; a = 0.93222f0, k = 0.00947362f0)
_math_defaults(::Val{:zlp_lda_xc}, ::Type{BigFloat}) = (; a = big"0.93222", k = big"0.00947362")

@inline function _math_construct(::Val{:zlp_lda_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; a, k) = _q
    _q2 = -a
    _q1 = 1 / k
    return MathLDA{:zlp_lda_xc, _T, _P}((; _q..., _q2, _q1), (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:zlp_lda_xc}, _p::MathPoint, _a, _b)
    (; _q1, _q2, k) = _f.params
    _n = _p.n
    _v2 = _math_through(
        @inline(
            function (_u1)
                local t = fast_invcbrt(_u1)
                local _eps_ = (t - k * fast_log1p(_q1 * t)) * _math_rpow(_u1, Val(2), Val(3))
                return _u1 * _eps_
            end
        ), _n
    )
    return _q2 * _v2
end

@inline function _math_total(_f::MathLDA{:zlp_lda_xc}, _p::_MathRestricted, _a, _b)
    (; _q1, _q2, k) = _f.params
    _n = _p.n
    _v2 = _math_through(
        @inline(
            function (_u1)
                local t = fast_invcbrt(_u1)
                local _eps_ = (t - k * fast_log1p(_q1 * t)) * _math_rpow(_u1, Val(2), Val(3))
                return _u1 * _eps_
            end
        ), _n
    )
    return _q2 * _v2
end

_math_shape(::MathLDA{:zlp_lda_xc}) = _DensityTotal()
kind(::MathLDA{:zlp_lda_xc}) = :exchange_correlation
