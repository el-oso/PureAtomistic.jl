# Written by gen/convert.jl from math/gga/perdew_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:perdew_k}) = Val(:perdew_k)
_math_density(::Val{:perdew_k}) = 1.0e-14
_math_external(::Val{:perdew_k}) = ()
_math_defaults(::Val{:perdew_k}, ::Type{Float64}) = (; a1 = 88.396, a2 = 16.3683, b1 = 88.2108)
_math_defaults(::Val{:perdew_k}, ::Type{Float32}) = (; a1 = 88.396f0, a2 = 16.3683f0, b1 = 88.2108f0)
_math_defaults(::Val{:perdew_k}, ::Type{BigFloat}) = (; a1 = big"88.3960", a2 = big"16.3683", b1 = big"88.2108")
_math_constants(::Val{:perdew_k}, ::Type{Float64}) = (; _c1 = 4.557799872345597, _c2 = 0.016455307846020558)
_math_constants(::Val{:perdew_k}, ::Type{Float32}) = (; _c1 = 4.5578f0, _c2 = 0.016455308f0)
_math_constants(::Val{:perdew_k}, ::Type{BigFloat}) = (; _c1 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c2 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02")

@inline function _math_construct(::Val{:perdew_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2) = _math_constants(Val(:perdew_k), _R)
    (; a1, a2, b1) = _q
    _q2 = _c2 * (a2 / b1)
    _q0_p = (a1 - a2 / b1) / b1
    _q3 = 1 - _q0_p
    _q4 = _c2 * b1
    return MathGGA{:perdew_k, _T, _P}((; _q..., _q2, _q0_p, _q3, _q4), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:perdew_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:perdew_k), _R)
    (; _q0_p, _q2, _q3, _q4) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v1 = _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    F = _q0_p + _q2 * _v1 + fast_div(_q3, 1 + _q4 * _v1)
    return (; energy = _c1 * (_math_rpow(_n_s, Val(5), Val(3)) * F))
end

_math_shape(::MathGGA{:perdew_k}) = _ChannelSum()
kind(::MathGGA{:perdew_k}) = :kinetic
