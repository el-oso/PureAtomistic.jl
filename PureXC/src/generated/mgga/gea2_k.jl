# Written by gen/convert.jl from math/mgga/gea2_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:gea2_k}) = Val(:gea2_k)
_math_external(::Val{:gea2_k}) = ()
_math_defaults(::Val{:gea2_k}, ::Type{Float64}) = (;)
_math_defaults(::Val{:gea2_k}, ::Type{Float32}) = (;)
_math_defaults(::Val{:gea2_k}, ::Type{BigFloat}) = (;)
_math_constants(::Val{:gea2_k}, ::Type{Float64}) = (; _c1 = 4.557799872345597, _c2 = 0.0030472792307445476, _c3 = 0.036567350768934574)
_math_constants(::Val{:gea2_k}, ::Type{Float32}) = (; _c1 = 4.5578f0, _c2 = 0.0030472793f0, _c3 = 0.03656735f0)
_math_constants(::Val{:gea2_k}, ::Type{BigFloat}) = (; _c1 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c2 = big"3.047279230744547686499626851188435922527318218836084903870077613860513624539875e-03", _c3 = big"3.65673507689345722379955222142612310703278186260330188464409313663261634944785e-02")

@inline function _math_construct(::Val{:gea2_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathLaplacian{:gea2_k, _T, _P}(_q, (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathLaplacian{:gea2_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3) = _math_constants(Val(:gea2_k), _R)
    lapl_s = _s.lapl
    n_s = _s.n
    sigma_s = _s.sigma
    _v1 = _c1 * (_math_rpow(n_s, Val(5), Val(3)) * (1 + _c2 * (sigma_s * _math_rpow(n_s, Val(-8), Val(3))) + _c3 * (lapl_s * _math_rpow(n_s, Val(-5), Val(3)))))
    return (; energy = _v1)
end

_math_shape(::MathLaplacian{:gea2_k}) = _ChannelSum()
kind(::MathLaplacian{:gea2_k}) = :kinetic

# The formula takes the Laplacian and no τ: the τ of the caller is ignored completely, σ is not bounded by 8nτ.
_math_uses_tau(::MathLaplacian{:gea2_k}) = Val(false)
