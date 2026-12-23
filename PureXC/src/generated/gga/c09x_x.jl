# Written by gen/convert.jl from math/gga/c09x_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:c09x_x}) = Val(:c09x_x)
_math_external(::Val{:c09x_x}) = ()
_math_defaults(::Val{:c09x_x}, ::Type{Float64}) = (; a = 0.0483, kappa = 1.245, mu = 0.0617)
_math_defaults(::Val{:c09x_x}, ::Type{Float32}) = (; a = 0.0483f0, kappa = 1.245f0, mu = 0.0617f0)
_math_defaults(::Val{:c09x_x}, ::Type{BigFloat}) = (; a = big"0.0483", kappa = big"1.245", mu = big"0.0617")
_math_constants(::Val{:c09x_x}, ::Type{Float64}) = (; _c1 = -0.9305257363491001, _c2 = -0.016455307846020558, _c3 = 0.016455307846020558)
_math_constants(::Val{:c09x_x}, ::Type{Float32}) = (; _c1 = -0.9305257f0, _c2 = -0.016455308f0, _c3 = 0.016455308f0)
_math_constants(::Val{:c09x_x}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c2 = big"-1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c3 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02")

@inline function _math_construct(::Val{:c09x_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2, _c3) = _math_constants(Val(:c09x_x), _R)
    (; a, mu) = _q
    _q2 = _c2 * a
    _q1 = _c3 * mu
    _q3 = _q2 / 2
    return MathGGA{:c09x_x, _T, _P}((; _q..., _q2, _q1, _q3), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:c09x_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:c09x_x), _R)
    (; _q1, _q2, _q3, kappa) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v2 = _math_through(@inline((_u1) -> 1 + _q1 * (_u1 * _math_exp(_q2 * _u1)) - kappa * _math_expm1(_q3 * _u1)), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3)))
    return (; energy = _c1 * (_math_rpow(_n_s, Val(4), Val(3)) * _v2))
end

_math_shape(::MathGGA{:c09x_x}) = _ChannelSum()
kind(::MathGGA{:c09x_x}) = :exchange
