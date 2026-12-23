# Written by gen/convert.jl from math/hyb/lc_tmlyp_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lc_tmlyp_xc}) = Val(:lc_tmlyp_xc)
_math_density(::Val{:lc_tmlyp_xc}) = 1.0e-14
_math_external(::Val{:lc_tmlyp_xc}) = (:omega,)
_math_defaults(::Val{:lc_tmlyp_xc}, ::Type{Float64}) = (; omega = 0.28)
_math_defaults(::Val{:lc_tmlyp_xc}, ::Type{Float32}) = (; omega = 0.28f0)
_math_defaults(::Val{:lc_tmlyp_xc}, ::Type{BigFloat}) = (; omega = big"0.28")

@inline function _math_construct(::Val{:lc_tmlyp_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; omega) = _q
    return MathMGGA{:lc_tmlyp_xc, _T, _P}(_q, (; lyp_c = lyp_c(_P), sr = _math_build(Val(:pjs18_x), _P, _P, (; omega = omega))), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_total(_f::MathMGGA{:lc_tmlyp_xc}, _p::MathPoint, _a, _b)
    _c = _f.components
    _n = _p.n
    return _n * (_component_per_particle(_c.lyp_c, _p) + _component_per_particle(_c.sr, _p))
end

@inline function _math_total(_f::MathMGGA{:lc_tmlyp_xc}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _n = _p.n
    return _n * (_component_per_particle(_c.lyp_c, _p) + _component_per_particle(_c.sr, _p))
end

_math_shape(::MathMGGA{:lc_tmlyp_xc}) = _JointTotal()
kind(::MathMGGA{:lc_tmlyp_xc}) = :exchange_correlation

@inline function _math_exchange_terms(_f::MathMGGA{:lc_tmlyp_xc, _T, _P}) where {_T, _P}
    (; omega) = _f.params
    return (AttenuatedExchange{:erf, _T}(1, -1, omega),)
end
