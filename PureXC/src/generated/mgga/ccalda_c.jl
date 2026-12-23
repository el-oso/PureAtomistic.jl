# Written by gen/convert.jl from math/mgga/ccalda_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:ccalda_c}) = Val(:ccalda_c)
_math_external(::Val{:ccalda_c}) = ()
_math_defaults(::Val{:ccalda_c}, ::Type{Float64}) = (; c = 10000.0)
_math_defaults(::Val{:ccalda_c}, ::Type{Float32}) = (; c = 10000.0f0)
_math_defaults(::Val{:ccalda_c}, ::Type{BigFloat}) = (; c = big"10000.0")
_math_constants(::Val{:ccalda_c}, ::Type{Float64}) = (; _r1_8 = 0.125, _c1 = 0.3482823064697813, _c2 = 0.043535288308722664)
_math_constants(::Val{:ccalda_c}, ::Type{Float32}) = (; _r1_8 = 0.125f0, _c1 = 0.3482823f0, _c2 = 0.04353529f0)
_math_constants(::Val{:ccalda_c}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01", _c1 = big"3.482823064697813275702400775822665307609808007554817148981346428090494468492078e-01", _c2 = big"4.353528830872266594628000969778331634512260009443521436226683035113118085615098e-02")

@inline function _math_construct(::Val{:ccalda_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1, _c2) = _math_constants(Val(:ccalda_c), _R)
    (; c) = _q
    _q1 = _c1 * c
    _q2 = _c2 * (1 + c)
    return MathMGGA{:ccalda_c, _T, _P}((; _q..., _q1, _q2), (; lda_c_pw_mod = lda_c_pw_mod(_P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_total(_f::MathMGGA{:ccalda_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _r1_8) = _math_constants(Val(:ccalda_c), _R)
    (; _q1, _q2) = _f.params
    n = _p.n
    sigma = _p.sigma
    tau = _p.tau
    zeta = _p.z.zeta
    _v1 = fast_div(sigma, n)
    _iso_ = (tau - _r1_8 * _v1) * _math_rpow(n, Val(-5), Val(3))
    _fiso_ = fast_div(_iso_, 1 + _q1 * _iso_)
    return n * (_component_per_particle(_c.lda_c_pw_mod, _p) * (1 - _q2 * (fast_div(_fiso_ * _v1, tau) * zeta^2)))
end

@inline function _math_total(_f::MathMGGA{:ccalda_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    n = _p.n
    return n * _component_per_particle(_c.lda_c_pw_mod, _p)
end

_math_shape(::MathMGGA{:ccalda_c}) = _ReducedTotal()
kind(::MathMGGA{:ccalda_c}) = :correlation
