# Written by gen/convert.jl from math/gga/gds08_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:gds08_k}) = Val(:gds08_k)
_math_external(::Val{:gds08_k}) = ()
_math_defaults(::Val{:gds08_k}, ::Type{Float64}) = (; A = 0.86, B = 0.224, gamma_tf = 0.0)
_math_defaults(::Val{:gds08_k}, ::Type{Float32}) = (; A = 0.86f0, B = 0.224f0, gamma_tf = 0.0f0)
_math_defaults(::Val{:gds08_k}, ::Type{BigFloat}) = (; A = big"0.860", B = big"0.224", gamma_tf = big"0.0")
_math_file(::Val{:ghds10_k}) = Val(:gds08_k)
_math_external(::Val{:ghds10_k}) = ()
_math_defaults(::Val{:ghds10_k}, ::Type{Float64}) = (; A = 1.02, B = 0.163, gamma_tf = 1.0)
_math_defaults(::Val{:ghds10_k}, ::Type{Float32}) = (; A = 1.02f0, B = 0.163f0, gamma_tf = 1.0f0)
_math_defaults(::Val{:ghds10_k}, ::Type{BigFloat}) = (; A = big"1.02", B = big"0.163", gamma_tf = big"1.0")
_math_file(::Val{:ghds10r_k}) = Val(:gds08_k)
_math_external(::Val{:ghds10r_k}) = ()
_math_defaults(::Val{:ghds10r_k}, ::Type{Float64}) = (; A = 0.061434, B = 0.0061317, gamma_tf = 1.0)
_math_defaults(::Val{:ghds10r_k}, ::Type{Float32}) = (; A = 0.061434f0, B = 0.0061317f0, gamma_tf = 1.0f0)
_math_defaults(::Val{:ghds10r_k}, ::Type{BigFloat}) = (; A = big"0.061434", B = big"0.0061317", gamma_tf = big"1.0")
_math_constants(::Val{:gds08_k}, ::Type{Float64}) = (; _r1_8 = 0.125, _c1 = 4.557799872345597)
_math_constants(::Val{:gds08_k}, ::Type{Float32}) = (; _r1_8 = 0.125f0, _c1 = 4.5578f0)
_math_constants(::Val{:gds08_k}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01", _c1 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00")

@inline function _math_construct(::Val{:gds08_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1) = _math_constants(Val(:gds08_k), _R)
    (; gamma_tf) = _q
    _q1 = _c1 * gamma_tf
    return MathGGA{:gds08_k, _T, _P}((; _q..., _q1), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:gds08_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _r1_8) = _math_constants(Val(:gds08_k), _R)
    (; A, B, _q1) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    _v2 = _math_through(@inline((_u1) -> (_u1 * (A + B * fast_log(2 * _u1)), _math_rpow(_u1, Val(5), Val(3)))), n_s)
    _v3 = _v2[1]
    _v4 = _v2[2]
    return (; energy = _v3 + _r1_8 * fast_div(sigma_s, n_s) + _q1 * _v4)
end

_math_shape(::MathGGA{:gds08_k}) = _ChannelSum()
kind(::MathGGA{:gds08_k}) = :kinetic
