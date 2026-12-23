# Written by gen/convert.jl from math/gga/rational_p_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:rational_p_k}) = Val(:rational_p_k)
_math_external(::Val{:rational_p_k}) = (:C2, :p)
_math_defaults(::Val{:rational_p_k}, ::Type{Float64}) = (; C2 = 0.7687, p = 1.5)
_math_defaults(::Val{:rational_p_k}, ::Type{Float32}) = (; C2 = 0.7687f0, p = 1.5f0)
_math_defaults(::Val{:rational_p_k}, ::Type{BigFloat}) = (; C2 = big"0.7687", p = big"1.5e+00")
_math_constants(::Val{:rational_p_k}, ::Type{Float64}) = (; _c1 = 4.557799872345597, _c2 = 0.016455307846020558)
_math_constants(::Val{:rational_p_k}, ::Type{Float32}) = (; _c1 = 4.5578f0, _c2 = 0.016455308f0)
_math_constants(::Val{:rational_p_k}, ::Type{BigFloat}) = (; _c1 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c2 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02")

@inline function _math_construct(::Val{:rational_p_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2) = _math_constants(Val(:rational_p_k), _R)
    (; C2, p) = _q
    _q1 = _c2 * (C2 / p)
    _q2 = -p
    return MathGGA{:rational_p_k, _T, _P}((; _q..., _q1, _q2), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:rational_p_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:rational_p_k), _R)
    (; _q1, _q2) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    F = _math_pow0(1 + _q1 * (_sigma_s * _math_rpow(_n_s, Val(-8), Val(3))), _q2)
    return (; energy = _c1 * (_math_rpow(_n_s, Val(5), Val(3)) * F))
end

_math_shape(::MathGGA{:rational_p_k}) = _ChannelSum()
kind(::MathGGA{:rational_p_k}) = :kinetic
