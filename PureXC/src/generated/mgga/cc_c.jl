# Written by gen/convert.jl from math/mgga/cc_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:cc_c}) = Val(:cc_c)
_math_external(::Val{:cc_c}) = ()
_math_defaults(::Val{:cc_c}, ::Type{Float64}) = (;)
_math_defaults(::Val{:cc_c}, ::Type{Float32}) = (;)
_math_defaults(::Val{:cc_c}, ::Type{BigFloat}) = (;)
_math_constants(::Val{:cc_c}, ::Type{Float64}) = (; _r1_8 = 0.125)
_math_constants(::Val{:cc_c}, ::Type{Float32}) = (; _r1_8 = 0.125f0)
_math_constants(::Val{:cc_c}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01")

@inline function _math_construct(::Val{:cc_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathMGGA{:cc_c, _T, _P}(_q, (; lda_c_pw_mod = lda_c_pw_mod(_P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_total(_f::MathMGGA{:cc_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _r1_8) = _math_constants(Val(:cc_c), _R)
    n = _p.n
    sigma = _p.sigma
    tau = _p.tau
    zeta = _p.z.zeta
    return n * (_component_per_particle(_c.lda_c_pw_mod, _p) * (1 - _r1_8 * (fast_div(fast_div(sigma, n), tau) * zeta^2)))
end

@inline function _math_total(_f::MathMGGA{:cc_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    n = _p.n
    return n * _component_per_particle(_c.lda_c_pw_mod, _p)
end

_math_shape(::MathMGGA{:cc_c}) = _ReducedTotal()
kind(::MathMGGA{:cc_c}) = :correlation
