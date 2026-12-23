# Written by gen/convert.jl from math/gga/bcgp_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:bcgp_x}) = Val(:bcgp_x)
_math_external(::Val{:bcgp_x}) = ()
_math_defaults(::Val{:bcgp_x}, ::Type{Float64}) = (; kappa = 0.804, mu = 0.249)
_math_defaults(::Val{:bcgp_x}, ::Type{Float32}) = (; kappa = 0.804f0, mu = 0.249f0)
_math_defaults(::Val{:bcgp_x}, ::Type{BigFloat}) = (; kappa = big"0.804", mu = big"0.249")
_math_constants(::Val{:bcgp_x}, ::Type{Float64}) = (; _c1 = -0.9305257363491001, _c2 = 0.016455307846020558)
_math_constants(::Val{:bcgp_x}, ::Type{Float32}) = (; _c1 = -0.9305257f0, _c2 = 0.016455308f0)
_math_constants(::Val{:bcgp_x}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c2 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02")

@inline function _math_construct(::Val{:bcgp_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2) = _math_constants(Val(:bcgp_x), _R)
    (; mu) = _q
    _q1 = _c2 * mu
    return MathGGA{:bcgp_x, _T, _P}((; _q..., _q1), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:bcgp_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:bcgp_x), _R)
    (; _q1, kappa) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    F = 1 + kappa * (1 - fast_div(kappa, kappa + _q1 * (_sigma_s * _math_rpow(_n_s, Val(-8), Val(3)))))
    return (; energy = _c1 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathGGA{:bcgp_x}) = _ChannelSum()
kind(::MathGGA{:bcgp_x}) = :exchange
