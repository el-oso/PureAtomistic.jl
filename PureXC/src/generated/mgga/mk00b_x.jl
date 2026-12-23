# Written by gen/convert.jl from math/mgga/mk00b_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:mk00b_x}) = Val(:mk00b_x)
_math_external(::Val{:mk00b_x}) = ()
_math_defaults(::Val{:mk00b_x}, ::Type{Float64}) = (;)
_math_defaults(::Val{:mk00b_x}, ::Type{Float32}) = (;)
_math_defaults(::Val{:mk00b_x}, ::Type{BigFloat}) = (;)
_math_constants(::Val{:mk00b_x}, ::Type{Float64}) = (; _c1 = 0.0016)
_math_constants(::Val{:mk00b_x}, ::Type{Float32}) = (; _c1 = 0.0016f0)
_math_constants(::Val{:mk00b_x}, ::Type{BigFloat}) = (; _c1 = big"0.0016")

@inline function _math_construct(::Val{:mk00b_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1) = _math_constants(Val(:mk00b_x), _R)
    return MathLaplacian{:mk00b_x, _T, _P}(_q, (; slater_x = lda_x(_P), mk00_x = _math_build(Val(:mk00_x), _P, _P), b88r = _math_build(Val(:b88_x), _P, _P, (; beta = _c1, gamma = convert(_R, 6)))), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_total(_f::MathLaplacian{:mk00b_x}, _p::MathPoint, _a, _b)
    _c = _f.components
    _n = _p.n
    return _n * (-_component_per_particle(_c.slater_x, _p) + _component_per_particle(_c.mk00_x, _p) + _component_per_particle(_c.b88r, _p))
end

@inline function _math_total(_f::MathLaplacian{:mk00b_x}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _n = _p.n
    return _n * (-_component_per_particle(_c.slater_x, _p) + _component_per_particle(_c.mk00_x, _p) + _component_per_particle(_c.b88r, _p))
end

_math_shape(::MathLaplacian{:mk00b_x}) = _JointTotal()
kind(::MathLaplacian{:mk00b_x}) = :exchange

_math_uses_tau(::MathLaplacian{:mk00b_x}) = Val(true)
