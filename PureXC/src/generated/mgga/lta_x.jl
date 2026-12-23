# Written by gen/convert.jl from math/mgga/lta_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lta_x}) = Val(:lta_x)
_math_external(::Val{:lta_x}) = ()
_math_defaults(::Val{:lta_x}, ::Type{Float64}) = (;)
_math_defaults(::Val{:lta_x}, ::Type{Float32}) = (;)
_math_defaults(::Val{:lta_x}, ::Type{BigFloat}) = (;)
_math_constants(::Val{:lta_x}, ::Type{Float64}) = (; _c1 = -0.2765184970844998)
_math_constants(::Val{:lta_x}, ::Type{Float32}) = (; _c1 = -0.2765185f0)
_math_constants(::Val{:lta_x}, ::Type{BigFloat}) = (; _c1 = big"-2.765184970844998471439313470965969702762663955560267057835321370354423705307471e-01")

@inline function _math_construct(::Val{:lta_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathMGGA{:lta_x, _T, _P}(_q, (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:lta_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:lta_x), _R)
    _n_s = _s.n
    _tau_s = _s.tau
    return (; energy = _c1 * (_math_rpow(_n_s, Val(4), Val(3)) * _math_rpow(_tau_s * _math_rpow(_n_s, Val(-5), Val(3)), Val(4), Val(5))))
end

_math_shape(::MathMGGA{:lta_x}) = _ChannelSum()
kind(::MathMGGA{:lta_x}) = :exchange
