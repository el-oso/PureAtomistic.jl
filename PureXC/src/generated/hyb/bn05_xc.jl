# Written by gen/convert.jl from math/hyb/bn05_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:bn05_xc}) = Val(:bn05_xc)
_math_external(::Val{:bn05_xc}) = (:omega,)
_math_defaults(::Val{:bn05_xc}, ::Type{Float64}) = (; A = 3.4602, C0 = 3.2, C1 = 0.9, omega = 1.0)
_math_defaults(::Val{:bn05_xc}, ::Type{Float32}) = (; A = 3.4602f0, C0 = 3.2f0, C1 = 0.9f0, omega = 1.0f0)
_math_defaults(::Val{:bn05_xc}, ::Type{BigFloat}) = (; A = big"3.4602", C0 = big"3.2", C1 = big"0.9", omega = big"1.0")
_math_constants(::Val{:bn05_xc}, ::Type{Float64}) = (; _c1 = 0.38483473155912656, _c2 = 0.6203504908994)
_math_constants(::Val{:bn05_xc}, ::Type{Float32}) = (; _c1 = 0.38483474f0, _c2 = 0.6203505f0)
_math_constants(::Val{:bn05_xc}, ::Type{BigFloat}) = (; _c1 = big"3.848347315591265829009327763367651103887188962429795909707867343141382089439326e-01", _c2 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01")

@inline function _math_construct(::Val{:bn05_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2) = _math_constants(Val(:bn05_xc), _R)
    (; C1, omega) = _q
    _q1 = _c2 * C1
    return MathLDA{:bn05_xc, _T, _P}((; _q..., _q1), (; lda_c_pw_mod = lda_c_pw_mod(_P), sr = _math_build(Val(:yukawa_x), _P, _P, (; omega = omega))), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:bn05_xc}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:bn05_xc), _R)
    (; A, C0, _q1) = _f.params
    n = _p.n
    _v2 = _math_through(@inline((_u1) -> _c1 * _math_rpow(_u1, Val(-2), Val(3)) - _q1 * fast_invcbrt(_u1)), n)
    return n * (_component_per_particle(_c.sr, _p) + A * fast_div(_component_per_particle(_c.lda_c_pw_mod, _p), C0 + _v2))
end

@inline function _math_total(_f::MathLDA{:bn05_xc}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:bn05_xc), _R)
    (; A, C0, _q1) = _f.params
    n = _p.n
    _v2 = _math_through(@inline((_u1) -> _c1 * _math_rpow(_u1, Val(-2), Val(3)) - _q1 * fast_invcbrt(_u1)), n)
    return n * (_component_per_particle(_c.sr, _p) + A * fast_div(_component_per_particle(_c.lda_c_pw_mod, _p), C0 + _v2))
end

_math_shape(::MathLDA{:bn05_xc}) = _JointTotal()
kind(::MathLDA{:bn05_xc}) = :exchange_correlation

@inline function _math_exchange_terms(_f::MathLDA{:bn05_xc, _T, _P}) where {_T, _P}
    (; omega) = _f.params
    return (AttenuatedExchange{:yukawa, _T}(1, -1, omega),)
end
