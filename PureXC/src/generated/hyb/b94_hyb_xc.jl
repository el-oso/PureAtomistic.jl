# Written by gen/convert.jl from math/hyb/b94_hyb_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:b94_hyb_xc}) = Val(:b94_hyb_xc)
_math_density(::Val{:b94_hyb_xc}) = 1.0e-14
_math_external(::Val{:b94_hyb_xc}) = (:a0, :c_ss, :c_os)
_math_defaults(::Val{:b94_hyb_xc}, ::Type{Float64}) = (; a0 = 0.154, c_os = 0.66, c_ss = 0.88)
_math_defaults(::Val{:b94_hyb_xc}, ::Type{Float32}) = (; a0 = 0.154f0, c_os = 0.66f0, c_ss = 0.88f0)
_math_defaults(::Val{:b94_hyb_xc}, ::Type{BigFloat}) = (; a0 = big"0.154", c_os = big"0.66", c_ss = big"0.88")

@inline function _math_construct(::Val{:b94_hyb_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; a0, c_os, c_ss) = _q
    _q1 = 1 - a0
    return MathLaplacian{:b94_hyb_xc, _T, _P}((; _q..., _q1), (; br89_1_x = _math_build(Val(:br89_1_x), _P, _P), dyn = _math_build(Val(:b94_c), _P, _P, (; c_os = c_os, c_ss = c_ss))), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_total(_f::MathLaplacian{:b94_hyb_xc}, _p::MathPoint, _a, _b)
    _c = _f.components
    (; _q1) = _f.params
    _n = _p.n
    return _n * (_q1 * _component_per_particle(_c.br89_1_x, _p) + _component_per_particle(_c.dyn, _p))
end

@inline function _math_total(_f::MathLaplacian{:b94_hyb_xc}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    (; _q1) = _f.params
    _n = _p.n
    return _n * (_q1 * _component_per_particle(_c.br89_1_x, _p) + _component_per_particle(_c.dyn, _p))
end

_math_shape(::MathLaplacian{:b94_hyb_xc}) = _JointTotal()
kind(::MathLaplacian{:b94_hyb_xc}) = :exchange_correlation

_math_uses_tau(::MathLaplacian{:b94_hyb_xc}) = Val(true)

@inline function _math_exchange_terms(_f::MathLaplacian{:b94_hyb_xc, _T, _P}) where {_T, _P}
    (; a0) = _f.params
    return (AttenuatedExchange{:erf, _T}(a0, 0, 0),)
end
