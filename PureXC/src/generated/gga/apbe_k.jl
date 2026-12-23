# Written by gen/convert.jl from math/gga/apbe_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:apbe_k}) = Val(:apbe_k)
_math_external(::Val{:apbe_k}) = ()
_math_defaults(::Val{:apbe_k}, ::Type{Float64}) = (; kappa = 0.804, mu = 0.23889)
_math_defaults(::Val{:apbe_k}, ::Type{Float32}) = (; kappa = 0.804f0, mu = 0.23889f0)
_math_defaults(::Val{:apbe_k}, ::Type{BigFloat}) = (; kappa = big"0.8040", mu = big"0.23889")
_math_file(::Val{:revapbe_k}) = Val(:apbe_k)
_math_external(::Val{:revapbe_k}) = ()
_math_defaults(::Val{:revapbe_k}, ::Type{Float64}) = (; kappa = 1.245, mu = 0.23889)
_math_defaults(::Val{:revapbe_k}, ::Type{Float32}) = (; kappa = 1.245f0, mu = 0.23889f0)
_math_defaults(::Val{:revapbe_k}, ::Type{BigFloat}) = (; kappa = big"1.245", mu = big"0.23889")
_math_constants(::Val{:apbe_k}, ::Type{Float64}) = (; _c1 = 4.557799872345597, _c2 = 0.016455307846020558)
_math_constants(::Val{:apbe_k}, ::Type{Float32}) = (; _c1 = 4.5578f0, _c2 = 0.016455308f0)
_math_constants(::Val{:apbe_k}, ::Type{BigFloat}) = (; _c1 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c2 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02")

@inline function _math_construct(::Val{:apbe_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2) = _math_constants(Val(:apbe_k), _R)
    (; kappa, mu) = _q
    _q1 = 1 + kappa
    _q2 = _c2 * mu / kappa
    return MathGGA{:apbe_k, _T, _P}((; _q..., _q1, _q2), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:apbe_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:apbe_k), _R)
    (; _q1, _q2, kappa) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v1 = _c1 * (_math_rpow(_n_s, Val(5), Val(3)) * (_q1 - fast_div(kappa, 1 + _q2 * (_sigma_s * _math_rpow(_n_s, Val(-8), Val(3))))))
    return (; energy = _v1)
end

_math_shape(::MathGGA{:apbe_k}) = _ChannelSum()
kind(::MathGGA{:apbe_k}) = :kinetic
