# Written by gen/convert.jl from math/mgga/l04_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:l04_k}) = Val(:l04_k)
_math_external(::Val{:l04_k}) = ()
_math_defaults(::Val{:l04_k}, ::Type{Float64}) = (; kappa = 0.402)
_math_defaults(::Val{:l04_k}, ::Type{Float32}) = (; kappa = 0.402f0)
_math_defaults(::Val{:l04_k}, ::Type{BigFloat}) = (; kappa = big"0.402")
_math_file(::Val{:l06_k}) = Val(:l04_k)
_math_external(::Val{:l06_k}) = ()
_math_defaults(::Val{:l06_k}, ::Type{Float64}) = (; kappa = 0.623)
_math_defaults(::Val{:l06_k}, ::Type{Float32}) = (; kappa = 0.623f0)
_math_defaults(::Val{:l06_k}, ::Type{BigFloat}) = (; kappa = big"0.623")
_math_constants(::Val{:l04_k}, ::Type{Float64}) = (; _c1 = 0.0030472792307445476, _c2 = 2.6743422845165998e-5, _c3 = 3.0086350700811747e-5, _c4 = 8.914474281722e-6, _c5 = 4.557799872345597, _c6 = 9.285910710127082e-6, _c7 = 0.006094558461489095, _c8 = 2.8296762845518613e-8)
_math_constants(::Val{:l04_k}, ::Type{Float32}) = (; _c1 = 0.0030472793f0, _c2 = 2.6743422f-5, _c3 = 3.008635f-5, _c4 = 8.914474f-6, _c5 = 4.5578f0, _c6 = 9.285911f-6, _c7 = 0.0060945586f0, _c8 = 2.8296762f-8)
_math_constants(::Val{:l04_k}, ::Type{BigFloat}) = (; _c1 = big"3.047279230744547686499626851188435922527318218836084903870077613860513624539875e-03", _c2 = big"2.674342284516599703029015002624969872159753058838988730063818684258699690133274e-05", _c3 = big"3.008635070081174665907641877953091106179722191193862321321796019791037151399943e-05", _c4 = big"8.914474281721999010096716675416566240532510196129962433546062280862332300444245e-06", _c5 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c6 = big"9.285910710127082302184079870225589833888031454302044201610481542564929479629477e-06", _c7 = big"6.09455846148909537299925370237687184505463643767216980774015522772102724907975e-03", _c8 = big"2.829676284551861189621335644774001182034895523969814881344581658340045260883243e-08")

@inline function _math_construct(::Val{:l04_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c6, _c7, _c8) = _math_constants(Val(:l04_k), _R)
    (; kappa) = _q
    _q1 = _c6 / kappa
    _q4 = 1 / kappa
    _q2 = _c7 / kappa
    _q3 = _c8 / kappa^2
    return MathLaplacian{:l04_k, _T, _P}((; _q..., _q1, _q4, _q2, _q3), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathLaplacian{:l04_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3, _c4, _c5) = _math_constants(Val(:l04_k), _R)
    (; _q1, _q2, _q3, _q4, kappa) = _f.params
    lapl_s = _s.lapl
    n_s = _s.n
    sigma_s = _s.sigma
    _g2_s_ = sigma_s * _math_rpow(n_s, Val(-8), Val(3))
    g2_s = _c1 * _g2_s_
    _v1 = lapl_s * _math_rpow(n_s, Val(-5), Val(3))
    _v2 = _g2_s_^2
    g4_s = _c2 * _v1^2 - _c3 * (_g2_s_ * _v1) + _c4 * _v2
    v1_s = g2_s + g4_s + _q1 * _v2
    v2_s = _q2 * (_g2_s_ * g4_s) + _q3 * _g2_s_^3
    _v3 = 2 - fast_inv(1 + _q4 * v1_s) - fast_inv(1 + _q4 * v2_s)
    return (; energy = _c5 * (_math_rpow(n_s, Val(5), Val(3)) * (1 + kappa * _v3)))
end

_math_shape(::MathLaplacian{:l04_k}) = _ChannelSum()
kind(::MathLaplacian{:l04_k}) = :kinetic

# The formula takes the Laplacian and no τ: the τ of the caller is ignored completely, σ is not bounded by 8nτ.
_math_uses_tau(::MathLaplacian{:l04_k}) = Val(false)
