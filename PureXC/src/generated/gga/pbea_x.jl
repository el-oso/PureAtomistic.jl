# Written by gen/convert.jl from math/gga/pbea_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pbea_x}) = Val(:pbea_x)
_math_external(::Val{:pbea_x}) = ()
_math_defaults(::Val{:pbea_x}, ::Type{Float64}) = (; a = 0.52, kappa = 0.804, mu_x = 0.003612186453650947)
_math_defaults(::Val{:pbea_x}, ::Type{Float32}) = (; a = 0.52f0, kappa = 0.804f0, mu_x = 0.0036121865f0)
_math_defaults(::Val{:pbea_x}, ::Type{BigFloat}) = (; a = big"0.52", kappa = big"0.804", mu_x = big"0.00361218645365094697")
_math_constants(::Val{:pbea_x}, ::Type{Float64}) = (; _c1 = -0.9305257363491001)
_math_constants(::Val{:pbea_x}, ::Type{Float32}) = (; _c1 = -0.9305257f0)
_math_constants(::Val{:pbea_x}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:pbea_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; a, kappa, mu_x) = _q
    _q1 = mu_x / (a * kappa)
    _q2 = -a
    return MathGGA{:pbea_x, _T, _P}((; _q..., _q1, _q2), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:pbea_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:pbea_x), _R)
    (; _q1, _q2, kappa) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    F = 1 + kappa * (1 - _math_pow(1 + _q1 * (_sigma_s * _math_rpow(_n_s, Val(-8), Val(3))), _q2))
    return (; energy = _c1 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathGGA{:pbea_x}) = _ChannelSum()
kind(::MathGGA{:pbea_x}) = :exchange
