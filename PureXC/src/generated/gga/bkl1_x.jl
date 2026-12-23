# Written by gen/convert.jl from math/gga/bkl1_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:bkl1_x}) = Val(:bkl1_x)
_math_external(::Val{:bkl1_x}) = ()
_math_defaults(::Val{:bkl1_x}, ::Type{Float64}) = (; fast = 2.5, kappa = 0.804, mu = 0.2195149727645171, slow = 0.01, weight = 0.98)
_math_defaults(::Val{:bkl1_x}, ::Type{Float32}) = (; fast = 2.5f0, kappa = 0.804f0, mu = 0.21951497f0, slow = 0.01f0, weight = 0.98f0)
_math_defaults(::Val{:bkl1_x}, ::Type{BigFloat}) = (; fast = big"2.5", kappa = big"0.8040", mu = big"0.2195149727645171", slow = big"0.01", weight = big"0.98")
_math_file(::Val{:bkl2_x}) = Val(:bkl1_x)
_math_external(::Val{:bkl2_x}) = ()
_math_defaults(::Val{:bkl2_x}, ::Type{Float64}) = (; fast = 0.5, kappa = 0.804, mu = 0.2195149727645171, slow = 0.01, weight = 0.96)
_math_defaults(::Val{:bkl2_x}, ::Type{Float32}) = (; fast = 0.5f0, kappa = 0.804f0, mu = 0.21951497f0, slow = 0.01f0, weight = 0.96f0)
_math_defaults(::Val{:bkl2_x}, ::Type{BigFloat}) = (; fast = big"0.5", kappa = big"0.8040", mu = big"0.2195149727645171", slow = big"0.01", weight = big"0.96")
_math_constants(::Val{:bkl1_x}, ::Type{Float64}) = (; _c1 = -0.9305257363491001, _c2 = 0.016455307846020558)
_math_constants(::Val{:bkl1_x}, ::Type{Float32}) = (; _c1 = -0.9305257f0, _c2 = 0.016455308f0)
_math_constants(::Val{:bkl1_x}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c2 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02")

@inline function _math_construct(::Val{:bkl1_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2) = _math_constants(Val(:bkl1_x), _R)
    (; fast, kappa, mu, slow, weight) = _q
    _q1 = (-slow) * (_c2 * mu / kappa)
    _q2 = (-fast) * (_c2 * mu / kappa)
    _q3 = weight * kappa
    return MathGGA{:bkl1_x, _T, _P}((; _q..., _q1, _q2, _q3), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:bkl1_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:bkl1_x), _R)
    (; _q1, _q2, _q3) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v_ = _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    _v2 = _math_through(@inline((_u1) -> _math_exp(_q1 * _u1) - _math_exp(_q2 * _u1)), _v_)
    F = 1 + _q3 * _v2
    return (; energy = _c1 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathGGA{:bkl1_x}) = _ChannelSum()
kind(::MathGGA{:bkl1_x}) = :exchange
