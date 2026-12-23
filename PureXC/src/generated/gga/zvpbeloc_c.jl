# Written by gen/convert.jl from math/gga/zvpbeloc_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:zvpbeloc_c}) = Val(:zvpbeloc_c)
_math_density(::Val{:zvpbeloc_c}) = 1.0e-10
_math_external(::Val{:zvpbeloc_c}) = ()
_math_defaults(::Val{:zvpbeloc_c}, ::Type{Float64}) = (; a = 0.5)
_math_defaults(::Val{:zvpbeloc_c}, ::Type{Float32}) = (; a = 0.5f0)
_math_defaults(::Val{:zvpbeloc_c}, ::Type{BigFloat}) = (; a = big"0.5")
_math_constants(::Val{:zvpbeloc_c}, ::Type{Float64}) = (; _c1 = -3.5549509737468656)
_math_constants(::Val{:zvpbeloc_c}, ::Type{Float32}) = (; _c1 = -3.554951f0)
_math_constants(::Val{:zvpbeloc_c}, ::Type{BigFloat}) = (; _c1 = big"-3.554950973746865635591628199877989525537080740387321783419021379777894718104831e+00")

@inline function _math_construct(::Val{:zvpbeloc_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1) = _math_constants(Val(:zvpbeloc_c), _R)
    (; a) = _q
    _q1 = _c1 * a
    return MathGGA{:zvpbeloc_c, _T, _P}((; _q..., _q1), (; pbeloc_c = _math_build(Val(:pbeloc_c), _P, _P)), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathGGA{:zvpbeloc_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    (; _q1) = _f.params
    _n = _p.n
    zeta = _p.z.zeta
    return _n * (_math_exp(_q1 * (fast_invcbrt(_n) * zeta^2)) * _component_per_particle(_c.pbeloc_c, _p))
end

@inline function _math_total(_f::MathGGA{:zvpbeloc_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _n = _p.n
    return _n * _component_per_particle(_c.pbeloc_c, _p)
end

_math_shape(::MathGGA{:zvpbeloc_c}) = _ReducedTotal()
kind(::MathGGA{:zvpbeloc_c}) = :correlation
