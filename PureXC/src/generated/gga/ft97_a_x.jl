# Written by gen/convert.jl from math/gga/ft97_a_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:ft97_a_x}) = Val(:ft97_a_x)
_math_external(::Val{:ft97_a_x}) = ()
_math_defaults(::Val{:ft97_a_x}, ::Type{Float64}) = (; b0 = 0.00293)
_math_defaults(::Val{:ft97_a_x}, ::Type{Float32}) = (; b0 = 0.00293f0)
_math_defaults(::Val{:ft97_a_x}, ::Type{BigFloat}) = (; b0 = big"0.00293")
_math_constants(::Val{:ft97_a_x}, ::Type{Float64}) = (; _c1 = -0.9305257363491001, Cx = 0.9305257363491001)
_math_constants(::Val{:ft97_a_x}, ::Type{Float32}) = (; _c1 = -0.9305257f0, Cx = 0.9305257f0)
_math_constants(::Val{:ft97_a_x}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", Cx = big"9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:ft97_a_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; Cx) = _math_constants(Val(:ft97_a_x), _R)
    (; b0) = _q
    _q1 = 9 * b0^2
    _q2 = b0 / Cx
    return MathGGA{:ft97_a_x, _T, _P}((; _q..., _q1, _q2), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:ft97_a_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:ft97_a_x), _R)
    (; _q1, _q2) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v2 = _math_through(@inline((_u1) -> fast_div(_u1, fast_sqrt(1 + _q1 * (_u1 * fast_asinh(_u1)^2)))), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3)))
    return (; energy = _c1 * (_math_rpow(_n_s, Val(4), Val(3)) * (1 + _q2 * _v2)))
end

_math_shape(::MathGGA{:ft97_a_x}) = _ChannelSum()
kind(::MathGGA{:ft97_a_x}) = :exchange
