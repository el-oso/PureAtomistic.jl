# Written by gen/convert.jl from math/gga/ft97_b_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:ft97_b_x}) = Val(:ft97_b_x)
_math_external(::Val{:ft97_b_x}) = ()
_math_defaults(::Val{:ft97_b_x}, ::Type{Float64}) = (; b0 = 0.002913644, b1 = 0.0009474169, b2 = 6.255746320201e6)
_math_defaults(::Val{:ft97_b_x}, ::Type{Float32}) = (; b0 = 0.002913644f0, b1 = 0.0009474169f0, b2 = 6.2557465f6)
_math_defaults(::Val{:ft97_b_x}, ::Type{BigFloat}) = (; b0 = big"0.002913644", b1 = big"0.0009474169", b2 = big"6255746.320201")
_math_constants(::Val{:ft97_b_x}, ::Type{Float64}) = (; _c1 = 1.0746613026776464, _c2 = -0.9305257363491001)
_math_constants(::Val{:ft97_b_x}, ::Type{Float32}) = (; _c1 = 1.0746613f0, _c2 = -0.9305257f0)
_math_constants(::Val{:ft97_b_x}, ::Type{BigFloat}) = (; _c1 = big"1.074661302677646427144644564426189959296409381549241037128194716919300643371426e+00", _c2 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:ft97_b_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathGGA{:ft97_b_x, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:ft97_b_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2) = _math_constants(Val(:ft97_b_x), _R)
    (; b0, b1, b2) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    bet_s = b0 + b1 * fast_div(sigma_s, b2 + sigma_s)
    _v1 = sigma_s * _math_rpow(n_s, Val(-8), Val(3))
    _v3 = _math_through(@inline((_u2) -> fast_asinh(_u2)^2), _v1)
    F_s = 1 + _c1 * fast_div(bet_s * _v1, fast_sqrt(1 + 9 * ((bet_s^2 * _v1) * _v3)))
    return (; energy = _c2 * (_math_rpow(n_s, Val(4), Val(3)) * F_s))
end

_math_shape(::MathGGA{:ft97_b_x}) = _ChannelSum()
kind(::MathGGA{:ft97_b_x}) = :exchange
