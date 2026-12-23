# Written by gen/convert.jl from math/gga/tw1_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:tw1_k}) = Val(:tw1_k)
_math_external(::Val{:tw1_k}) = ()
_math_defaults(::Val{:tw1_k}, ::Type{Float64}) = (; kappa = 0.8209, mu = 0.2335)
_math_defaults(::Val{:tw1_k}, ::Type{Float32}) = (; kappa = 0.8209f0, mu = 0.2335f0)
_math_defaults(::Val{:tw1_k}, ::Type{BigFloat}) = (; kappa = big"0.8209", mu = big"0.2335")
_math_file(::Val{:tw2_k}) = Val(:tw1_k)
_math_external(::Val{:tw2_k}) = ()
_math_defaults(::Val{:tw2_k}, ::Type{Float64}) = (; kappa = 0.6774, mu = 0.2371)
_math_defaults(::Val{:tw2_k}, ::Type{Float32}) = (; kappa = 0.6774f0, mu = 0.2371f0)
_math_defaults(::Val{:tw2_k}, ::Type{BigFloat}) = (; kappa = big"0.6774", mu = big"0.2371")
_math_file(::Val{:tw3_k}) = Val(:tw1_k)
_math_external(::Val{:tw3_k}) = ()
_math_defaults(::Val{:tw3_k}, ::Type{Float64}) = (; kappa = 0.8438, mu = 0.2319)
_math_defaults(::Val{:tw3_k}, ::Type{Float32}) = (; kappa = 0.8438f0, mu = 0.2319f0)
_math_defaults(::Val{:tw3_k}, ::Type{BigFloat}) = (; kappa = big"0.8438", mu = big"0.2319")
_math_file(::Val{:tw4_k}) = Val(:tw1_k)
_math_external(::Val{:tw4_k}) = ()
_math_defaults(::Val{:tw4_k}, ::Type{Float64}) = (; kappa = 0.8589, mu = 0.2309)
_math_defaults(::Val{:tw4_k}, ::Type{Float32}) = (; kappa = 0.8589f0, mu = 0.2309f0)
_math_defaults(::Val{:tw4_k}, ::Type{BigFloat}) = (; kappa = big"0.8589", mu = big"0.2309")
_math_constants(::Val{:tw1_k}, ::Type{Float64}) = (; _c1 = 4.557799872345597, _c2 = 0.016455307846020558)
_math_constants(::Val{:tw1_k}, ::Type{Float32}) = (; _c1 = 4.5578f0, _c2 = 0.016455308f0)
_math_constants(::Val{:tw1_k}, ::Type{BigFloat}) = (; _c1 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c2 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02")

@inline function _math_construct(::Val{:tw1_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2) = _math_constants(Val(:tw1_k), _R)
    (; kappa, mu) = _q
    _q1 = _c2 * (kappa * mu)
    _q2 = _c2 * mu
    return MathGGA{:tw1_k, _T, _P}((; _q..., _q1, _q2), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:tw1_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:tw1_k), _R)
    (; _q1, _q2, kappa) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v1 = _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    F = 1 + _q1 * fast_div(_v1, kappa + _q2 * _v1)
    return (; energy = _c1 * (_math_rpow(_n_s, Val(5), Val(3)) * F))
end

_math_shape(::MathGGA{:tw1_k}) = _ChannelSum()
kind(::MathGGA{:tw1_k}) = :kinetic
