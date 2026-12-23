# Written by gen/convert.jl from math/gga/dk87_r1_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:dk87_r1_x}) = Val(:dk87_r1_x)
_math_external(::Val{:dk87_r1_x}) = ()
_math_defaults(::Val{:dk87_r1_x}, ::Type{Float64}) = (; a1 = 0.861504, b1 = 0.044286, nu = 1.0)
_math_defaults(::Val{:dk87_r1_x}, ::Type{Float32}) = (; a1 = 0.861504f0, b1 = 0.044286f0, nu = 1.0f0)
_math_defaults(::Val{:dk87_r1_x}, ::Type{BigFloat}) = (; a1 = big"0.861504", b1 = big"0.044286", nu = big"1.0")
_math_file(::Val{:dk87_r2_x}) = Val(:dk87_r1_x)
_math_external(::Val{:dk87_r2_x}) = ()
_math_defaults(::Val{:dk87_r2_x}, ::Type{Float64}) = (; a1 = 0.861213, b1 = 0.042076, nu = 0.98)
_math_defaults(::Val{:dk87_r2_x}, ::Type{Float32}) = (; a1 = 0.861213f0, b1 = 0.042076f0, nu = 0.98f0)
_math_defaults(::Val{:dk87_r2_x}, ::Type{BigFloat}) = (; a1 = big"0.861213", b1 = big"0.042076", nu = big"0.98")
_math_constants(::Val{:dk87_r1_x}, ::Type{Float64}) = (; bg = 0.0014220636410141223, _c2 = -0.9305257363491001)
_math_constants(::Val{:dk87_r1_x}, ::Type{Float32}) = (; bg = 0.0014220637f0, _c2 = -0.9305257f0)
_math_constants(::Val{:dk87_r1_x}, ::Type{BigFloat}) = (; bg = big"1.422063641014122253699825863887936763846081835456839621806036219801573024785282e-03", _c2 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:dk87_r1_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathGGA{:dk87_r1_x, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:dk87_r1_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c2, bg) = _math_constants(Val(:dk87_r1_x), _R)
    (; a1, b1, nu) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v2 = _math_through(@inline((_u1) -> fast_div(_u1 * (1 + a1 * _math_pow(fast_sqrt(_u1), nu)), 1 + b1 * _u1)), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3)))
    F = 1 + bg * _v2
    return (; energy = _c2 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathGGA{:dk87_r1_x}) = _ChannelSum()
kind(::MathGGA{:dk87_r1_x}) = :exchange
