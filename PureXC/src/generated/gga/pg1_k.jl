# Written by gen/convert.jl from math/gga/pg1_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pg1_k}) = Val(:pg1_k)
_math_external(::Val{:pg1_k}) = ()
_math_defaults(::Val{:pg1_k}, ::Type{Float64}) = (; mu = 1.0)
_math_defaults(::Val{:pg1_k}, ::Type{Float32}) = (; mu = 1.0f0)
_math_defaults(::Val{:pg1_k}, ::Type{BigFloat}) = (; mu = big"1.0")
_math_constants(::Val{:pg1_k}, ::Type{Float64}) = (; _c1 = 0.02742551307670093, _c2 = 4.557799872345597, _c3 = -0.016455307846020558)
_math_constants(::Val{:pg1_k}, ::Type{Float32}) = (; _c1 = 0.027425513f0, _c2 = 4.5578f0, _c3 = -0.016455308f0)
_math_constants(::Val{:pg1_k}, ::Type{BigFloat}) = (; _c1 = big"2.742551307670092917849664166069592330274586396952476413483069852474462262085901e-02", _c2 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c3 = big"-1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02")

@inline function _math_construct(::Val{:pg1_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c3) = _math_constants(Val(:pg1_k), _R)
    (; mu) = _q
    _q1 = _c3 * mu
    return MathGGA{:pg1_k, _T, _P}((; _q..., _q1), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:pg1_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2) = _math_constants(Val(:pg1_k), _R)
    (; _q1) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v1 = _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    F = _c1 * _v1 + _math_exp(_q1 * _v1)
    return (; energy = _c2 * (_math_rpow(_n_s, Val(5), Val(3)) * F))
end

_math_shape(::MathGGA{:pg1_k}) = _ChannelSum()
kind(::MathGGA{:pg1_k}) = :kinetic
