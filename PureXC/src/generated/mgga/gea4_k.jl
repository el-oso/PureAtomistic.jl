# Written by gen/convert.jl from math/mgga/gea4_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:gea4_k}) = Val(:gea4_k)
_math_external(::Val{:gea4_k}) = ()
_math_defaults(::Val{:gea4_k}, ::Type{Float64}) = (;)
_math_defaults(::Val{:gea4_k}, ::Type{Float32}) = (;)
_math_defaults(::Val{:gea4_k}, ::Type{BigFloat}) = (;)
_math_constants(::Val{:gea4_k}, ::Type{Float64}) = (; _c1 = 0.0030472792307445476, _c2 = 0.036567350768934574, _c3 = 2.6743422845165998e-5, _c4 = 3.0086350700811747e-5, _c5 = 8.914474281722e-6, _c6 = 4.557799872345597)
_math_constants(::Val{:gea4_k}, ::Type{Float32}) = (; _c1 = 0.0030472793f0, _c2 = 0.03656735f0, _c3 = 2.6743422f-5, _c4 = 3.008635f-5, _c5 = 8.914474f-6, _c6 = 4.5578f0)
_math_constants(::Val{:gea4_k}, ::Type{BigFloat}) = (; _c1 = big"3.047279230744547686499626851188435922527318218836084903870077613860513624539875e-03", _c2 = big"3.65673507689345722379955222142612310703278186260330188464409313663261634944785e-02", _c3 = big"2.674342284516599703029015002624969872159753058838988730063818684258699690133274e-05", _c4 = big"3.008635070081174665907641877953091106179722191193862321321796019791037151399943e-05", _c5 = big"8.914474281721999010096716675416566240532510196129962433546062280862332300444245e-06", _c6 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00")

@inline function _math_construct(::Val{:gea4_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathLaplacian{:gea4_k, _T, _P}(_q, (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathLaplacian{:gea4_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3, _c4, _c5, _c6) = _math_constants(Val(:gea4_k), _R)
    lapl_s = _s.lapl
    n_s = _s.n
    sigma_s = _s.sigma
    _v1 = sigma_s * _math_rpow(n_s, Val(-8), Val(3))
    _v2 = lapl_s * _math_rpow(n_s, Val(-5), Val(3))
    _v3 = 1 + _c1 * _v1 + _c2 * _v2 + _c3 * _v2^2 - _c4 * (_v1 * _v2) + _c5 * _v1^2
    return (; energy = _c6 * (_math_rpow(n_s, Val(5), Val(3)) * _v3))
end

_math_shape(::MathLaplacian{:gea4_k}) = _ChannelSum()
kind(::MathLaplacian{:gea4_k}) = :kinetic

# The formula takes the Laplacian and no τ: the τ of the caller is ignored completely, σ is not bounded by 8nτ.
_math_uses_tau(::MathLaplacian{:gea4_k}) = Val(false)
