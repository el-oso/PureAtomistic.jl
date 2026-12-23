# Written by gen/convert.jl from math/gga/kt1_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:kt1_x}) = Val(:kt1_x)
_math_external(::Val{:kt1_x}) = ()
_math_defaults(::Val{:kt1_x}, ::Type{Float64}) = (; delta = 0.1, gamma = -0.006)
_math_defaults(::Val{:kt1_x}, ::Type{Float32}) = (; delta = 0.1f0, gamma = -0.006f0)
_math_defaults(::Val{:kt1_x}, ::Type{BigFloat}) = (; delta = big"0.1", gamma = big"-0.006")
_math_constants(::Val{:kt1_x}, ::Type{Float64}) = (; _c1 = 0.9305257363491001)
_math_constants(::Val{:kt1_x}, ::Type{Float32}) = (; _c1 = 0.9305257f0)
_math_constants(::Val{:kt1_x}, ::Type{BigFloat}) = (; _c1 = big"9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:kt1_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathGGA{:kt1_x, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:kt1_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:kt1_x), _R)
    (; delta, gamma) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    _v1 = _math_rpow(n_s, Val(4), Val(3))
    return (; energy = -_c1 * _v1 + gamma * fast_div(sigma_s, delta + _v1))
end

_math_shape(::MathGGA{:kt1_x}) = _ChannelSum()
kind(::MathGGA{:kt1_x}) = :exchange
