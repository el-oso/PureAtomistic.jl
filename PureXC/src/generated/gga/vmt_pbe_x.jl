# Written by gen/convert.jl from math/gga/vmt_pbe_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:vmt_pbe_x}) = Val(:vmt_pbe_x)
_math_external(::Val{:vmt_pbe_x}) = ()
_math_defaults(::Val{:vmt_pbe_x}, ::Type{Float64}) = (; alpha = 0.002762, mu = 0.2195149727645171)
_math_defaults(::Val{:vmt_pbe_x}, ::Type{Float32}) = (; alpha = 0.002762f0, mu = 0.21951497f0)
_math_defaults(::Val{:vmt_pbe_x}, ::Type{BigFloat}) = (; alpha = big"0.002762", mu = big"0.2195149727645171")
_math_file(::Val{:vmt_ge_x}) = Val(:vmt_pbe_x)
_math_external(::Val{:vmt_ge_x}) = ()
_math_defaults(::Val{:vmt_ge_x}, ::Type{Float64}) = (; alpha = 0.001553, mu = 0.12345679012345678)
_math_defaults(::Val{:vmt_ge_x}, ::Type{Float32}) = (; alpha = 0.001553f0, mu = 0.12345679f0)
_math_defaults(::Val{:vmt_ge_x}, ::Type{BigFloat}) = (; alpha = big"0.001553", mu = big"1.234567901234567901234567901234567901234567901234567901234567901234567901234566e-01")
_math_constants(::Val{:vmt_pbe_x}, ::Type{Float64}) = (; _c1 = -0.9305257363491001, _c2 = -0.016455307846020558, _c3 = 0.016455307846020558)
_math_constants(::Val{:vmt_pbe_x}, ::Type{Float32}) = (; _c1 = -0.9305257f0, _c2 = -0.016455308f0, _c3 = 0.016455308f0)
_math_constants(::Val{:vmt_pbe_x}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c2 = big"-1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c3 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02")

@inline function _math_construct(::Val{:vmt_pbe_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2, _c3) = _math_constants(Val(:vmt_pbe_x), _R)
    (; alpha, mu) = _q
    _q1 = _c2 * alpha
    _q2 = _c3 * mu
    return MathGGA{:vmt_pbe_x, _T, _P}((; _q..., _q1, _q2), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:vmt_pbe_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:vmt_pbe_x), _R)
    (; _q1, _q2) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v2 = _math_through(@inline((_u1) -> fast_div(_u1 * _math_exp(_q1 * _u1), 1 + _q2 * _u1)), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3)))
    F = 1 + _q2 * _v2
    return (; energy = _c1 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathGGA{:vmt_pbe_x}) = _ChannelSum()
kind(::MathGGA{:vmt_pbe_x}) = :exchange
