# Written by gen/convert.jl from math/hyb/edmggah_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:edmggah_xc}) = Val(:edmggah_xc)
_math_external(::Val{:edmggah_xc}) = ()
_math_defaults(::Val{:edmggah_xc}, ::Type{Float64}) = (; a0 = 0.22)
_math_defaults(::Val{:edmggah_xc}, ::Type{Float32}) = (; a0 = 0.22f0)
_math_defaults(::Val{:edmggah_xc}, ::Type{BigFloat}) = (; a0 = big"0.22")

@inline function _math_construct(::Val{:edmggah_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; a0) = _q
    _q1 = 1 - a0
    return MathLaplacian{:edmggah_xc, _T, _P}((; _q..., _q1), (; edmgga_x = _math_build(Val(:edmgga_x), _P, _P), cs_c = _math_build(Val(:cs_c), _P, _P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_total(_f::MathLaplacian{:edmggah_xc}, _p::MathPoint, _a, _b)
    _c = _f.components
    (; _q1) = _f.params
    _n = _p.n
    return _n * (_q1 * _component_per_particle(_c.edmgga_x, _p) + _component_per_particle(_c.cs_c, _p))
end

@inline function _math_total(_f::MathLaplacian{:edmggah_xc}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    (; _q1) = _f.params
    _n = _p.n
    return _n * (_q1 * _component_per_particle(_c.edmgga_x, _p) + _component_per_particle(_c.cs_c, _p))
end

_math_shape(::MathLaplacian{:edmggah_xc}) = _JointTotal()
kind(::MathLaplacian{:edmggah_xc}) = :exchange_correlation

_math_uses_tau(::MathLaplacian{:edmggah_xc}) = Val(true)

@inline function _math_exchange_terms(_f::MathLaplacian{:edmggah_xc, _T, _P}) where {_T, _P}
    (; a0) = _f.params
    return (AttenuatedExchange{:erf, _T}(a0, 0, 0),)
end
