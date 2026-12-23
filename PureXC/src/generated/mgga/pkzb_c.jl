# Written by gen/convert.jl from math/mgga/pkzb_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pkzb_c}) = Val(:pkzb_c)
_math_density(::Val{:pkzb_c}) = 1.0e-13
_math_external(::Val{:pkzb_c}) = ()
_math_defaults(::Val{:pkzb_c}, ::Type{Float64}) = (; c = 0.53)
_math_defaults(::Val{:pkzb_c}, ::Type{Float32}) = (; c = 0.53f0)
_math_defaults(::Val{:pkzb_c}, ::Type{BigFloat}) = (; c = big"0.53")
_math_constants(::Val{:pkzb_c}, ::Type{Float64}) = (; _r1_8 = 0.125, _r1_64 = 0.015625, _r1_16 = 0.0625)
_math_constants(::Val{:pkzb_c}, ::Type{Float32}) = (; _r1_8 = 0.125f0, _r1_64 = 0.015625f0, _r1_16 = 0.0625f0)
_math_constants(::Val{:pkzb_c}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01", _r1_64 = big"1.5625e-02", _r1_16 = big"6.25e-02")

@inline function _math_construct(::Val{:pkzb_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; c) = _q
    _q2 = 1 + c
    _q1 = -_q2
    return MathMGGA{:pkzb_c, _T, _P}((; _q..., _q2, _q1), (; pbe_c = _math_build(Val(:pbe_c), _P, _P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:pkzb_c}, _s::MathChannel)
    _c = _f.components
    return (; energy = nothing, pbe_c = _component_channel(_c.pbe_c, _s))
end

@inline function _math_total(_f::MathMGGA{:pkzb_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _r1_64, _r1_8) = _math_constants(Val(:pkzb_c), _R)
    (; _q1, c) = _f.params
    n = _p.n
    n_a = _p.a.n
    n_b = _p.b.n
    pbe_c_a = _a.pbe_c
    pbe_c_b = _b.pbe_c
    sigma_a = _p.a.sigma
    sigma_b = _p.b.sigma
    tau = _p.tau
    tau_a = _p.a.tau
    tau_b = _p.b.tau
    _v1 = fast_div(sigma_a, n_a)
    _v2 = fast_div(sigma_b, n_b)
    zt = fast_div(_r1_8 * _v1 + _r1_8 * _v2, tau)
    _v3 = _q1 * (_r1_64 * (fast_div(_v1, tau_a)^2 * pbe_c_a) + _r1_64 * (fast_div(_v2, tau_b)^2 * pbe_c_b))
    return (n * _component_per_particle(_c.pbe_c, _p)) * (1 + c * zt^2) + _v3
end

@inline function _math_total(_f::MathMGGA{:pkzb_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _r1_16, _r1_64) = _math_constants(Val(:pkzb_c), _R)
    (; _q2, c) = _f.params
    n = _p.n
    pbe_c_a = _a.pbe_c
    sigma = _p.sigma
    tau = _p.tau
    _v1 = fast_div(sigma, n)
    _v2 = _r1_16 * _v1
    zt = fast_div(_v2 + _v2, tau)
    _v3 = _r1_64 * (fast_div(_v1, tau)^2 * pbe_c_a)
    return (n * _component_per_particle(_c.pbe_c, _p)) * (1 + c * zt^2) - _q2 * (_v3 + _v3)
end

_math_shape(::MathMGGA{:pkzb_c}) = _ChannelsAndTotal()
kind(::MathMGGA{:pkzb_c}) = :correlation
