# Written by gen/convert.jl from math/lda/br78_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:br78_c}) = Val(:br78_c)
_math_external(::Val{:br78_c}) = ()
_math_defaults(::Val{:br78_c}, ::Type{Float64}) = (; a = 9.81, b = 21.437)
_math_defaults(::Val{:br78_c}, ::Type{Float32}) = (; a = 9.81f0, b = 21.437f0)
_math_defaults(::Val{:br78_c}, ::Type{BigFloat}) = (; a = big"9.810", b = big"21.437")
_math_constants(::Val{:br78_c}, ::Type{Float64}) = (; rs1 = 0.6203504908994)
_math_constants(::Val{:br78_c}, ::Type{Float32}) = (; rs1 = 0.6203505f0)
_math_constants(::Val{:br78_c}, ::Type{BigFloat}) = (; rs1 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01")

@inline function _math_construct(::Val{:br78_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; rs1) = _math_constants(Val(:br78_c), _R)
    (; b) = _q
    _q1 = rs1 * b / rs1
    return MathLDA{:br78_c, _T, _P}((; _q..., _q1), (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:br78_c}, _p::MathPoint, _a, _b)
    (; _q1, a) = _f.params
    _n = _p.n
    _um = _p.z.um
    _up = _p.z.up
    _eps_ = fast_div(_up * _um, a + _q1 * fast_invcbrt(_n))
    return -_n * _eps_
end

@inline function _math_total(_f::MathLDA{:br78_c}, _p::_MathRestricted, _a, _b)
    (; _q1, a) = _f.params
    _n = _p.n
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _eps_ = fast_inv(a + _q1 * fast_invcbrt(_u1))
                return _u1 * _eps_
            end
        ), _n
    )
    return -_v2
end

_math_shape(::MathLDA{:br78_c}) = _JointTotal()
kind(::MathLDA{:br78_c}) = :correlation
