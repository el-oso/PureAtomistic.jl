# Written by gen/convert.jl from math/gga/b86_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:b86_x}) = Val(:b86_x)
_math_external(::Val{:b86_x}) = ()
_math_defaults(::Val{:b86_x}, ::Type{Float64}) = (; beta = 0.0036, gamma = 0.004, m = 1.0)
_math_defaults(::Val{:b86_x}, ::Type{Float32}) = (; beta = 0.0036f0, gamma = 0.004f0, m = 1.0f0)
_math_defaults(::Val{:b86_x}, ::Type{BigFloat}) = (; beta = big"0.0036", gamma = big"0.004", m = big"1.0")
_math_file(::Val{:b86_mgc_x}) = Val(:b86_x)
_math_external(::Val{:b86_mgc_x}) = ()
_math_defaults(::Val{:b86_mgc_x}, ::Type{Float64}) = (; beta = 0.00375, gamma = 0.007, m = 0.8)
_math_defaults(::Val{:b86_mgc_x}, ::Type{Float32}) = (; beta = 0.00375f0, gamma = 0.007f0, m = 0.8f0)
_math_defaults(::Val{:b86_mgc_x}, ::Type{BigFloat}) = (; beta = big"0.00375", gamma = big"0.007", m = big"8.000000000000000000000000000000000000000000000000000000000000000000000000000017e-01")
_math_file(::Val{:b86_r_x}) = Val(:b86_x)
_math_external(::Val{:b86_r_x}) = ()
_math_defaults(::Val{:b86_r_x}, ::Type{Float64}) = (; beta = 0.0018903811666999262, gamma = 0.0028556641652558784, m = 0.8)
_math_defaults(::Val{:b86_r_x}, ::Type{Float32}) = (; beta = 0.0018903812f0, gamma = 0.0028556641f0, m = 0.8f0)
_math_defaults(::Val{:b86_r_x}, ::Type{BigFloat}) = (; beta = big"1.890381166699926213072127067451501784318011991192567502741574230037974224726592e-03", gamma = big"2.855664165255878255552082139619938077525366150160326964548849792765920367856688e-03", m = big"8.000000000000000000000000000000000000000000000000000000000000000000000000000017e-01")
_math_file(::Val{:optb86b_vdw_x}) = Val(:b86_x)
_math_external(::Val{:optb86b_vdw_x}) = ()
_math_defaults(::Val{:optb86b_vdw_x}, ::Type{Float64}) = (; beta = 0.0018903811666999262, gamma = 0.002031519487163032, m = 0.8)
_math_defaults(::Val{:optb86b_vdw_x}, ::Type{Float32}) = (; beta = 0.0018903812f0, gamma = 0.0020315195f0, m = 0.8f0)
_math_defaults(::Val{:optb86b_vdw_x}, ::Type{BigFloat}) = (; beta = big"1.890381166699926213072127067451501784318011991192567502741574230037974224726592e-03", gamma = big"2.03151948716303179099975123412562394835154547922405660258005174257367574969325e-03", m = big"8.000000000000000000000000000000000000000000000000000000000000000000000000000017e-01")
_math_constants(::Val{:b86_x}, ::Type{Float64}) = (; _c1 = -0.9305257363491001, Ax = 0.9305257363491001)
_math_constants(::Val{:b86_x}, ::Type{Float32}) = (; _c1 = -0.9305257f0, Ax = 0.9305257f0)
_math_constants(::Val{:b86_x}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", Ax = big"9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:b86_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; Ax) = _math_constants(Val(:b86_x), _R)
    (; beta) = _q
    _q1 = beta / Ax
    return MathGGA{:b86_x, _T, _P}((; _q..., _q1), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:b86_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:b86_x), _R)
    (; _q1, gamma, m) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v2 = _math_through(@inline((_u1) -> fast_div(_u1, _math_pow(1 + gamma * _u1, m))), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3)))
    return (; energy = _c1 * (_math_rpow(_n_s, Val(4), Val(3)) * (1 + _q1 * _v2)))
end

_math_shape(::MathGGA{:b86_x}) = _ChannelSum()
kind(::MathGGA{:b86_x}) = :exchange
