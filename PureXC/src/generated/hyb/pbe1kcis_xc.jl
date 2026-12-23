# Written by gen/convert.jl from math/hyb/pbe1kcis_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pbe1kcis_xc}) = Val(:pbe1kcis_xc)
_math_external(::Val{:pbe1kcis_xc}) = ()
_math_defaults(::Val{:pbe1kcis_xc}, ::Type{Float64}) = (; a0 = 0.22)
_math_defaults(::Val{:pbe1kcis_xc}, ::Type{Float32}) = (; a0 = 0.22f0)
_math_defaults(::Val{:pbe1kcis_xc}, ::Type{BigFloat}) = (; a0 = big"0.22")

@inline function _math_construct(::Val{:pbe1kcis_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; a0) = _q
    _q1 = 1 - a0
    return MathMGGA{:pbe1kcis_xc, _T, _P}((; _q..., _q1), (; pbe_x = pbe_x(_P), kcis_c = _math_build(Val(:kcis_c), _P, _P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_total(_f::MathMGGA{:pbe1kcis_xc}, _p::MathPoint, _a, _b)
    _c = _f.components
    (; _q1) = _f.params
    _n = _p.n
    return _n * (_q1 * _component_per_particle(_c.pbe_x, _p) + _component_per_particle(_c.kcis_c, _p))
end

@inline function _math_total(_f::MathMGGA{:pbe1kcis_xc}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    (; _q1) = _f.params
    _n = _p.n
    return _n * (_q1 * _component_per_particle(_c.pbe_x, _p) + _component_per_particle(_c.kcis_c, _p))
end

_math_shape(::MathMGGA{:pbe1kcis_xc}) = _JointTotal()
kind(::MathMGGA{:pbe1kcis_xc}) = :exchange_correlation

@inline function _math_exchange_terms(_f::MathMGGA{:pbe1kcis_xc, _T, _P}) where {_T, _P}
    (; a0) = _f.params
    return (AttenuatedExchange{:erf, _T}(a0, 0, 0),)
end
