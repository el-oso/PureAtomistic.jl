# Written by gen/convert.jl from math/mgga/scanl_rvv10_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:scanl_rvv10_c}) = Val(:scanl_rvv10_c)
_math_external(::Val{:scanl_rvv10_c}) = ()
_math_defaults(::Val{:scanl_rvv10_c}, ::Type{Float64}) = (;)
_math_defaults(::Val{:scanl_rvv10_c}, ::Type{Float32}) = (;)
_math_defaults(::Val{:scanl_rvv10_c}, ::Type{BigFloat}) = (;)

@inline function _math_construct(::Val{:scanl_rvv10_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathLaplacian{:scanl_rvv10_c, _T, _P}(_q, (; scanl_c = _math_build(Val(:scanl_c), _P, _P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_total(_f::MathLaplacian{:scanl_rvv10_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _n = _p.n
    return _n * _component_per_particle(_c.scanl_c, _p)
end

@inline function _math_total(_f::MathLaplacian{:scanl_rvv10_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _n = _p.n
    return _n * _component_per_particle(_c.scanl_c, _p)
end

_math_shape(::MathLaplacian{:scanl_rvv10_c}) = _JointTotal()
kind(::MathLaplacian{:scanl_rvv10_c}) = :correlation

# The formula takes the Laplacian and no τ: the τ of the caller is ignored completely, σ is not bounded by 8nτ.
_math_uses_tau(::MathLaplacian{:scanl_rvv10_c}) = Val(false)

@inline function nonlocal_term(_f::MathLaplacian{:scanl_rvv10_c, _T, _P}) where {_T, _P}
    return _throw_no_rvv10()
end
