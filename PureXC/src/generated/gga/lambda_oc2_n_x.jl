# Written by gen/convert.jl from math/gga/lambda_oc2_n_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lambda_oc2_n_x}) = Val(:lambda_oc2_n_x)
_math_external(::Val{:lambda_oc2_n_x}) = (:electrons,)
_math_defaults(::Val{:lambda_oc2_n_x}, ::Type{Float64}) = (; electrons = 1.0e23, lambda_many = 2.0, lambda_one = 1.48, mu = 0.2195149727645171)
_math_defaults(::Val{:lambda_oc2_n_x}, ::Type{Float32}) = (; electrons = 1.0f23, lambda_many = 2.0f0, lambda_one = 1.48f0, mu = 0.21951497f0)
_math_defaults(::Val{:lambda_oc2_n_x}, ::Type{BigFloat}) = (; electrons = big"1e23", lambda_many = big"2.00", lambda_one = big"1.48", mu = big"0.2195149727645171")
_math_file(::Val{:lambda_ch_n_x}) = Val(:lambda_oc2_n_x)
_math_external(::Val{:lambda_ch_n_x}) = (:electrons,)
_math_defaults(::Val{:lambda_ch_n_x}, ::Type{Float64}) = (; electrons = 1.0e23, lambda_many = 2.215, lambda_one = 1.48, mu = 0.2195149727645171)
_math_defaults(::Val{:lambda_ch_n_x}, ::Type{Float32}) = (; electrons = 1.0f23, lambda_many = 2.215f0, lambda_one = 1.48f0, mu = 0.21951497f0)
_math_defaults(::Val{:lambda_ch_n_x}, ::Type{BigFloat}) = (; electrons = big"1e23", lambda_many = big"2.215", lambda_one = big"1.48", mu = big"0.2195149727645171")
_math_file(::Val{:lambda_lo_n_x}) = Val(:lambda_oc2_n_x)
_math_external(::Val{:lambda_lo_n_x}) = (:electrons,)
_math_defaults(::Val{:lambda_lo_n_x}, ::Type{Float64}) = (; electrons = 1.0e23, lambda_many = 2.273, lambda_one = 1.48, mu = 0.2195149727645171)
_math_defaults(::Val{:lambda_lo_n_x}, ::Type{Float32}) = (; electrons = 1.0f23, lambda_many = 2.273f0, lambda_one = 1.48f0, mu = 0.21951497f0)
_math_defaults(::Val{:lambda_lo_n_x}, ::Type{BigFloat}) = (; electrons = big"1e23", lambda_many = big"2.273", lambda_one = big"1.48", mu = big"0.2195149727645171")
_math_constants(::Val{:lambda_oc2_n_x}, ::Type{Float64}) = (; _c1 = -0.9305257363491001, _c2 = 1.2599210498948732, _c3 = 0.016455307846020558)
_math_constants(::Val{:lambda_oc2_n_x}, ::Type{Float32}) = (; _c1 = -0.9305257f0, _c2 = 1.2599211f0, _c3 = 0.016455308f0)
_math_constants(::Val{:lambda_oc2_n_x}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c2 = big"1.259921049894873164767210607278228350570251464701507980081975112155299676513956e+00", _c3 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02")

@inline function _math_construct(::Val{:lambda_oc2_n_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2, _c3) = _math_constants(Val(:lambda_oc2_n_x), _R)
    (; electrons, lambda_many, lambda_one, mu) = _q
    _kappa_p = ((1 - 1 / electrons) * lambda_many + lambda_one / electrons) / _c2 - 1
    _q2 = _c3 * mu
    return MathGGA{:lambda_oc2_n_x, _T, _P}((; _q..., _kappa_p, _q2), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:lambda_oc2_n_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:lambda_oc2_n_x), _R)
    (; _kappa_p, _q2) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    F = 1 + _kappa_p * (1 - fast_div(_kappa_p, _kappa_p + _q2 * (_sigma_s * _math_rpow(_n_s, Val(-8), Val(3)))))
    return (; energy = _c1 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathGGA{:lambda_oc2_n_x}) = _ChannelSum()
kind(::MathGGA{:lambda_oc2_n_x}) = :exchange
