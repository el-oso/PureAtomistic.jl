# Written by gen/convert.jl from math/lda/mcweeny_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:mcweeny_c}) = Val(:mcweeny_c)
_math_external(::Val{:mcweeny_c}) = ()
_math_defaults(::Val{:mcweeny_c}, ::Type{Float64}) = (; A = 2.946, B = 9.652)
_math_defaults(::Val{:mcweeny_c}, ::Type{Float32}) = (; A = 2.946f0, B = 9.652f0)
_math_defaults(::Val{:mcweeny_c}, ::Type{BigFloat}) = (; A = big"2.946", B = big"9.652")
_math_constants(::Val{:mcweeny_c}, ::Type{Float64}) = (; r1 = 0.6203504908994)
_math_constants(::Val{:mcweeny_c}, ::Type{Float32}) = (; r1 = 0.6203505f0)
_math_constants(::Val{:mcweeny_c}, ::Type{BigFloat}) = (; r1 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01")

@inline function _math_construct(::Val{:mcweeny_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; r1) = _math_constants(Val(:mcweeny_c), _R)
    (; A) = _q
    _q1 = r1 * A / r1
    return MathLDA{:mcweeny_c, _T, _P}((; _q..., _q1), (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:mcweeny_c}, _p::MathPoint, _a, _b)
    (; B, _q1) = _f.params
    _n = _p.n
    _um = _p.z.um
    _up = _p.z.up
    return -_n * fast_div(_up * _um, B + _q1 * fast_invcbrt(_n))
end

@inline function _math_total(_f::MathLDA{:mcweeny_c}, _p::_MathRestricted, _a, _b)
    (; B, _q1) = _f.params
    _n = _p.n
    _v2 = _math_through(@inline((_u1) -> _u1 * fast_inv(B + _q1 * fast_invcbrt(_u1))), _n)
    return -_v2
end

_math_shape(::MathLDA{:mcweeny_c}) = _JointTotal()
kind(::MathLDA{:mcweeny_c}) = :correlation
