# Written by gen/convert.jl from math/gga/pbe_2d_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pbe_2d_x}) = Val(:pbe_2d_x)
_math_external(::Val{:pbe_2d_x}) = ()
_math_defaults(::Val{:pbe_2d_x}, ::Type{Float64}) = (; kappa = 0.4604, mu = 0.354546875)
_math_defaults(::Val{:pbe_2d_x}, ::Type{Float32}) = (; kappa = 0.4604f0, mu = 0.35454687f0)
_math_defaults(::Val{:pbe_2d_x}, ::Type{BigFloat}) = (; kappa = big"0.4604", mu = big"0.354546875")
_math_constants(::Val{:pbe_2d_x}, ::Type{Float64}) = (; _c1 = -1.5045055561273502, _c2 = 0.019894367886486918)
_math_constants(::Val{:pbe_2d_x}, ::Type{Float32}) = (; _c1 = -1.5045055f0, _c2 = 0.019894367f0)
_math_constants(::Val{:pbe_2d_x}, ::Type{BigFloat}) = (; _c1 = big"-1.504505556127350098528211870828726895584135011543996951584228591228379915843982e+00", _c2 = big"1.989436788648691697111047042156429525430745571755705609345841800736209970427839e-02")

@inline function _math_construct(::Val{:pbe_2d_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2) = _math_constants(Val(:pbe_2d_x), _R)
    (; kappa, mu) = _q
    _q1 = 1 + kappa
    _q2 = kappa^2
    _q3 = _c2 * mu
    return MathGGA{:pbe_2d_x, _T, _P}((; _q..., _q1, _q2, _q3), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:pbe_2d_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:pbe_2d_x), _R)
    (; _q1, _q2, _q3, kappa) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    F = _q1 - fast_div(_q2, kappa + _q3 * (_sigma_s * _math_rpow(_n_s, Val(-3), Val(1))))
    return (; energy = _c1 * (_math_rpow(_n_s, Val(3), Val(2)) * F))
end

_math_shape(::MathGGA{:pbe_2d_x}) = _ChannelSum()
kind(::MathGGA{:pbe_2d_x}) = :exchange
