# Written by gen/convert.jl from math/gga/lgap_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lgap_k}) = Val(:lgap_k)
_math_external(::Val{:lgap_k}) = ()
_math_defaults(::Val{:lgap_k}, ::Type{Float64}) = (; kappa = 0.8, mu1 = 0.016375, mu2 = 0.2317340703125, mu3 = 0.03653651653161553)
_math_defaults(::Val{:lgap_k}, ::Type{Float32}) = (; kappa = 0.8f0, mu1 = 0.016375f0, mu2 = 0.23173407f0, mu3 = 0.036536515f0)
_math_defaults(::Val{:lgap_k}, ::Type{BigFloat}) = (; kappa = big"0.8", mu1 = big"0.016375000000000000000", mu2 = big"0.23173407031250000000", mu3 = big"0.036536516531615524505")
_math_constants(::Val{:lgap_k}, ::Type{Float64}) = (; _c1 = 4.557799872345597, _c2 = 0.1282782438530422, _c3 = 0.016455307846020558, _c4 = 0.0021108579925487037)
_math_constants(::Val{:lgap_k}, ::Type{Float32}) = (; _c1 = 4.5578f0, _c2 = 0.12827824f0, _c3 = 0.016455308f0, _c4 = 0.002110858f0)
_math_constants(::Val{:lgap_k}, ::Type{BigFloat}) = (; _c1 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c2 = big"1.282782438530421943003109254455883701295729654143265303235955781047127363146449e-01", _c3 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c4 = big"2.110857992548703571747488816869325810507474472338469767616854831128606686713226e-03")

@inline function _math_construct(::Val{:lgap_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2, _c3, _c4) = _math_constants(Val(:lgap_k), _R)
    (; mu1, mu2, mu3) = _q
    _q1 = _c2 * mu1
    _q2 = _c3 * mu2
    _q3 = _c4 * mu3
    return MathGGA{:lgap_k, _T, _P}((; _q..., _q1, _q2, _q3), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:lgap_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:lgap_k), _R)
    (; _q1, _q2, _q3, kappa) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v2 = _math_through(@inline((_u1) -> _math_exp(-(_q1 * fast_sqrt(_u1) + _q2 * _u1 + _q3 * _math_rpow(_u1, Val(3), Val(2))))), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3)))
    F = 1 + kappa * (1 - _v2)
    return (; energy = _c1 * (_math_rpow(_n_s, Val(5), Val(3)) * F))
end

_math_shape(::MathGGA{:lgap_k}) = _ChannelSum()
kind(::MathGGA{:lgap_k}) = :kinetic
