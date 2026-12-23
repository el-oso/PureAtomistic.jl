# Written by gen/convert.jl from math/lda/wigner_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:wigner_c}) = Val(:wigner_c)
_math_external(::Val{:wigner_c}) = ()
_math_defaults(::Val{:wigner_c}, ::Type{Float64}) = (; a = 0.44, b = 7.8)
_math_defaults(::Val{:wigner_c}, ::Type{Float32}) = (; a = 0.44f0, b = 7.8f0)
_math_defaults(::Val{:wigner_c}, ::Type{BigFloat}) = (; a = big"0.44", b = big"7.8")
_math_constants(::Val{:wigner_c}, ::Type{Float64}) = (; _c1 = 0.6203504908994)
_math_constants(::Val{:wigner_c}, ::Type{Float32}) = (; _c1 = 0.6203505f0)
_math_constants(::Val{:wigner_c}, ::Type{BigFloat}) = (; _c1 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01")

@inline function _math_construct(::Val{:wigner_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; a) = _q
    _q1 = -a
    return MathLDA{:wigner_c, _T, _P}((; _q..., _q1), (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:wigner_c}, _p::MathPoint, _a, _b)
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:wigner_c), _R)
    (; _q1, b) = _f.params
    _n = _p.n
    _um = _p.z.um
    _up = _p.z.up
    return _q1 * (_n * fast_div(_up * _um, b + _c1 * fast_invcbrt(_n)))
end

@inline function _math_total(_f::MathLDA{:wigner_c}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:wigner_c), _R)
    (; _q1, b) = _f.params
    _n = _p.n
    _v2 = _math_through(@inline((_u1) -> _u1 * fast_inv(b + _c1 * fast_invcbrt(_u1))), _n)
    return _q1 * _v2
end

_math_shape(::MathLDA{:wigner_c}) = _JointTotal()
kind(::MathLDA{:wigner_c}) = :correlation
