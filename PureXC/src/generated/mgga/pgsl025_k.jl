# Written by gen/convert.jl from math/mgga/pgsl025_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pgsl025_k}) = Val(:pgsl025_k)
_math_external(::Val{:pgsl025_k}) = ()
_math_defaults(::Val{:pgsl025_k}, ::Type{Float64}) = (; beta = 0.25, mu = 1.4814814814814814)
_math_defaults(::Val{:pgsl025_k}, ::Type{Float32}) = (; beta = 0.25f0, mu = 1.4814814f0)
_math_defaults(::Val{:pgsl025_k}, ::Type{BigFloat}) = (; beta = big"0.25", mu = big"1.481481481481481481481481481481481481481481481481481481481481481481481481481484e+00")
_math_constants(::Val{:pgsl025_k}, ::Type{Float64}) = (; _c1 = 0.02742551307670093, _c2 = 4.557799872345597, _c3 = -0.016455307846020558, _c4 = 0.00027077715630730573)
_math_constants(::Val{:pgsl025_k}, ::Type{Float32}) = (; _c1 = 0.027425513f0, _c2 = 4.5578f0, _c3 = -0.016455308f0, _c4 = 0.00027077715f0)
_math_constants(::Val{:pgsl025_k}, ::Type{BigFloat}) = (; _c1 = big"2.742551307670092917849664166069592330274586396952476413483069852474462262085901e-02", _c2 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c3 = big"-1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c4 = big"2.707771563073057199316877690157781995561749972074476089189616417811933436259943e-04")

@inline function _math_construct(::Val{:pgsl025_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c3, _c4) = _math_constants(Val(:pgsl025_k), _R)
    (; beta, mu) = _q
    _q1 = _c3 * mu
    _q2 = _c4 * beta
    return MathLaplacian{:pgsl025_k, _T, _P}((; _q..., _q1, _q2), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathLaplacian{:pgsl025_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2) = _math_constants(Val(:pgsl025_k), _R)
    (; _q1, _q2) = _f.params
    lapl_s = _s.lapl
    n_s = _s.n
    sigma_s = _s.sigma
    _v1 = sigma_s * _math_rpow(n_s, Val(-8), Val(3))
    F_s = _c1 * _v1 + _math_exp(_q1 * _v1) + _q2 * (lapl_s * _math_rpow(n_s, Val(-5), Val(3)))^2
    return (; energy = _c2 * (_math_rpow(n_s, Val(5), Val(3)) * F_s))
end

_math_shape(::MathLaplacian{:pgsl025_k}) = _ChannelSum()
kind(::MathLaplacian{:pgsl025_k}) = :kinetic

# The formula takes the Laplacian and no τ: the τ of the caller is ignored completely, σ is not bounded by 8nτ.
_math_uses_tau(::MathLaplacian{:pgsl025_k}) = Val(false)
