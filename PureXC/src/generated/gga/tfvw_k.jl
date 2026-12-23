# Written by gen/convert.jl from math/gga/tfvw_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:tfvw_k}) = Val(:tfvw_k)
_math_external(::Val{:tfvw_k}) = ()
_math_defaults(::Val{:tfvw_k}, ::Type{Float64}) = (; gamma_tf = 1.0, lambda = 1.0)
_math_defaults(::Val{:tfvw_k}, ::Type{Float32}) = (; gamma_tf = 1.0f0, lambda = 1.0f0)
_math_defaults(::Val{:tfvw_k}, ::Type{BigFloat}) = (; gamma_tf = big"1.0", lambda = big"1.0")
_math_file(::Val{:baltin_k}) = Val(:tfvw_k)
_math_external(::Val{:baltin_k}) = ()
_math_defaults(::Val{:baltin_k}, ::Type{Float64}) = (; gamma_tf = 1.0, lambda = 0.5555555555555556)
_math_defaults(::Val{:baltin_k}, ::Type{Float32}) = (; gamma_tf = 1.0f0, lambda = 0.5555556f0)
_math_defaults(::Val{:baltin_k}, ::Type{BigFloat}) = (; gamma_tf = big"1.0", lambda = big"5.555555555555555555555555555555555555555555555555555555555555555555555555555565e-01")
_math_file(::Val{:ge2_k}) = Val(:tfvw_k)
_math_external(::Val{:ge2_k}) = ()
_math_defaults(::Val{:ge2_k}, ::Type{Float64}) = (; gamma_tf = 1.0, lambda = 0.1111111111111111)
_math_defaults(::Val{:ge2_k}, ::Type{Float32}) = (; gamma_tf = 1.0f0, lambda = 0.11111111f0)
_math_defaults(::Val{:ge2_k}, ::Type{BigFloat}) = (; gamma_tf = big"1.0", lambda = big"1.111111111111111111111111111111111111111111111111111111111111111111111111111109e-01")
_math_file(::Val{:golden_k}) = Val(:tfvw_k)
_math_external(::Val{:golden_k}) = ()
_math_defaults(::Val{:golden_k}, ::Type{Float64}) = (; gamma_tf = 1.0, lambda = 0.28888888888888886)
_math_defaults(::Val{:golden_k}, ::Type{Float32}) = (; gamma_tf = 1.0f0, lambda = 0.2888889f0)
_math_defaults(::Val{:golden_k}, ::Type{BigFloat}) = (; gamma_tf = big"1.0", lambda = big"2.888888888888888888888888888888888888888888888888888888888888888888888888888878e-01")
_math_file(::Val{:lieb_k}) = Val(:tfvw_k)
_math_external(::Val{:lieb_k}) = ()
_math_defaults(::Val{:lieb_k}, ::Type{Float64}) = (; gamma_tf = 1.0, lambda = 0.185909191)
_math_defaults(::Val{:lieb_k}, ::Type{Float32}) = (; gamma_tf = 1.0f0, lambda = 0.1859092f0)
_math_defaults(::Val{:lieb_k}, ::Type{BigFloat}) = (; gamma_tf = big"1.0", lambda = big"0.185909191")
_math_file(::Val{:tfvw_opt_k}) = Val(:tfvw_k)
_math_external(::Val{:tfvw_opt_k}) = ()
_math_defaults(::Val{:tfvw_opt_k}, ::Type{Float64}) = (; gamma_tf = 0.697, lambda = 0.599)
_math_defaults(::Val{:tfvw_opt_k}, ::Type{Float32}) = (; gamma_tf = 0.697f0, lambda = 0.599f0)
_math_defaults(::Val{:tfvw_opt_k}, ::Type{BigFloat}) = (; gamma_tf = big"0.697", lambda = big"0.599")
_math_file(::Val{:vw_k}) = Val(:tfvw_k)
_math_external(::Val{:vw_k}) = ()
_math_defaults(::Val{:vw_k}, ::Type{Float64}) = (; gamma_tf = 0.0, lambda = 1.0)
_math_defaults(::Val{:vw_k}, ::Type{Float32}) = (; gamma_tf = 0.0f0, lambda = 1.0f0)
_math_defaults(::Val{:vw_k}, ::Type{BigFloat}) = (; gamma_tf = big"0.0", lambda = big"1.0")
_math_file(::Val{:yt65_k}) = Val(:tfvw_k)
_math_external(::Val{:yt65_k}) = ()
_math_defaults(::Val{:yt65_k}, ::Type{Float64}) = (; gamma_tf = 1.0, lambda = 0.2)
_math_defaults(::Val{:yt65_k}, ::Type{Float32}) = (; gamma_tf = 1.0f0, lambda = 0.2f0)
_math_defaults(::Val{:yt65_k}, ::Type{BigFloat}) = (; gamma_tf = big"1.0", lambda = big"2.000000000000000000000000000000000000000000000000000000000000000000000000000004e-01")
_math_constants(::Val{:tfvw_k}, ::Type{Float64}) = (; _c1 = 4.557799872345597, _c2 = 0.02742551307670093)
_math_constants(::Val{:tfvw_k}, ::Type{Float32}) = (; _c1 = 4.5578f0, _c2 = 0.027425513f0)
_math_constants(::Val{:tfvw_k}, ::Type{BigFloat}) = (; _c1 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c2 = big"2.742551307670092917849664166069592330274586396952476413483069852474462262085901e-02")

@inline function _math_construct(::Val{:tfvw_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2) = _math_constants(Val(:tfvw_k), _R)
    (; lambda) = _q
    _q1 = _c2 * lambda
    return MathGGA{:tfvw_k, _T, _P}((; _q..., _q1), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:tfvw_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:tfvw_k), _R)
    (; _q1, gamma_tf) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    F = gamma_tf + _q1 * (_sigma_s * _math_rpow(_n_s, Val(-8), Val(3)))
    return (; energy = _c1 * (_math_rpow(_n_s, Val(5), Val(3)) * F))
end

_math_shape(::MathGGA{:tfvw_k}) = _ChannelSum()
kind(::MathGGA{:tfvw_k}) = :kinetic
