# Written by gen/convert.jl from math/mgga/tpsslyp1w_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:tpsslyp1w_xc}) = Val(:tpsslyp1w_xc)
_math_external(::Val{:tpsslyp1w_xc}) = ()
_math_defaults(::Val{:tpsslyp1w_xc}, ::Type{Float64}) = (; w = 0.74)
_math_defaults(::Val{:tpsslyp1w_xc}, ::Type{Float32}) = (; w = 0.74f0)
_math_defaults(::Val{:tpsslyp1w_xc}, ::Type{BigFloat}) = (; w = big"7.400000000000000000000000000000000000000000000000000000000000000000000000000031e-01")

@inline function _math_construct(::Val{:tpsslyp1w_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; w) = _q
    _q1 = 1 - w
    return MathMGGA{:tpsslyp1w_xc, _T, _P}((; _q..., _q1), (; tpss_x = tpss_x(_P), lda_c_vwn = lda_c_vwn(_P), lyp_c = lyp_c(_P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_total(_f::MathMGGA{:tpsslyp1w_xc}, _p::MathPoint, _a, _b)
    _c = _f.components
    (; _q1, w) = _f.params
    _n = _p.n
    return _n * (_component_per_particle(_c.tpss_x, _p) + _q1 * _component_per_particle(_c.lda_c_vwn, _p) + w * _component_per_particle(_c.lyp_c, _p))
end

@inline function _math_total(_f::MathMGGA{:tpsslyp1w_xc}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    (; _q1, w) = _f.params
    _n = _p.n
    return _n * (_component_per_particle(_c.tpss_x, _p) + _q1 * _component_per_particle(_c.lda_c_vwn, _p) + w * _component_per_particle(_c.lyp_c, _p))
end

_math_shape(::MathMGGA{:tpsslyp1w_xc}) = _JointTotal()
kind(::MathMGGA{:tpsslyp1w_xc}) = :exchange_correlation
