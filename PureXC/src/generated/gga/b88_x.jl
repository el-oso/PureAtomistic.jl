# Written by gen/convert.jl from math/gga/b88_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:b88_x}) = Val(:b88_x)
_math_external(::Val{:b88_x}) = ()
_math_defaults(::Val{:b88_x}, ::Type{Float64}) = (; beta = 0.0042, gamma = 6.0)
_math_defaults(::Val{:b88_x}, ::Type{Float32}) = (; beta = 0.0042f0, gamma = 6.0f0)
_math_defaults(::Val{:b88_x}, ::Type{BigFloat}) = (; beta = big"0.0042", gamma = big"6.0")
_math_file(::Val{:b88_6311g_x}) = Val(:b88_x)
_math_external(::Val{:b88_6311g_x}) = ()
_math_defaults(::Val{:b88_6311g_x}, ::Type{Float64}) = (; beta = 0.0051, gamma = 6.0)
_math_defaults(::Val{:b88_6311g_x}, ::Type{Float32}) = (; beta = 0.0051f0, gamma = 6.0f0)
_math_defaults(::Val{:b88_6311g_x}, ::Type{BigFloat}) = (; beta = big"0.0051", gamma = big"6.0")
_math_file(::Val{:b88m_x}) = Val(:b88_x)
_math_external(::Val{:b88m_x}) = ()
_math_defaults(::Val{:b88m_x}, ::Type{Float64}) = (; beta = 0.0045, gamma = 6.0)
_math_defaults(::Val{:b88m_x}, ::Type{Float32}) = (; beta = 0.0045f0, gamma = 6.0f0)
_math_defaults(::Val{:b88m_x}, ::Type{BigFloat}) = (; beta = big"0.0045", gamma = big"6.0")
_math_file(::Val{:eb88_x}) = Val(:b88_x)
_math_external(::Val{:eb88_x}) = ()
_math_defaults(::Val{:eb88_x}, ::Type{Float64}) = (; beta = 0.003968502629920499, gamma = 6.0)
_math_defaults(::Val{:eb88_x}, ::Type{Float32}) = (; beta = 0.003968503f0, gamma = 6.0f0)
_math_defaults(::Val{:eb88_x}, ::Type{BigFloat}) = (; beta = big"3.968502629920498686879264098180770650978733319749632524520714404563041264060539e-03", gamma = big"6.0")
_math_file(::Val{:mb88_x}) = Val(:b88_x)
_math_external(::Val{:mb88_x}) = ()
_math_defaults(::Val{:mb88_x}, ::Type{Float64}) = (; beta = 0.0011, gamma = 6.0)
_math_defaults(::Val{:mb88_x}, ::Type{Float32}) = (; beta = 0.0011f0, gamma = 6.0f0)
_math_defaults(::Val{:mb88_x}, ::Type{BigFloat}) = (; beta = big"0.0011", gamma = big"6.0")
_math_file(::Val{:optb88_vdw_x}) = Val(:b88_x)
_math_external(::Val{:optb88_vdw_x}) = ()
_math_defaults(::Val{:optb88_vdw_x}, ::Type{Float64}) = (; beta = 0.00336865923905927, gamma = 6.98131700797731)
_math_defaults(::Val{:optb88_vdw_x}, ::Type{Float32}) = (; beta = 0.0033686592f0, gamma = 6.981317f0)
_math_defaults(::Val{:optb88_vdw_x}, ::Type{BigFloat}) = (; beta = big"0.00336865923905927", gamma = big"6.98131700797731")
_math_constants(::Val{:b88_x}, ::Type{Float64}) = (; _c1 = -0.9305257363491001, _c2 = 60.77066496460796, cx = 0.9305257363491001)
_math_constants(::Val{:b88_x}, ::Type{Float32}) = (; _c1 = -0.9305257f0, _c2 = 60.770664f0, cx = 0.9305257f0)
_math_constants(::Val{:b88_x}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c2 = big"6.077066496460796183050885012799073811353975175866765459634710498325576670640777e+01", cx = big"9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:b88_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2, cx) = _math_constants(Val(:b88_x), _R)
    (; beta, gamma) = _q
    _q1 = gamma * beta
    _q2 = beta / cx
    _q3 = _c2 * _q1
    _q4 = _c2 * beta / cx
    return MathGGA{:b88_x, _T, _P}((; _q..., _q1, _q2, _q3, _q4), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:b88_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:b88_x), _R)
    (; _q1, _q2) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v2 = _math_through(@inline((_u1) -> fast_div(_u1, 1 + _q1 * (_u1 * _b88_h(_u1)))), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3)))
    F = 1 + _q2 * _v2
    return (; energy = _c1 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

@inline function _math_value(_f::MathGGA{:b88_x}, _s2)
    _R = _math_type(_s2)
    (; _c2) = _math_constants(Val(:b88_x), _R)
    (; _q3, _q4) = _f.params
    _v2 = _math_through(@inline((_u1) -> fast_div(_u1, 1 + _q3 * (_u1 * _b88_h(_c2 * _u1)))), _s2)
    F = 1 + _q4 * _v2
    return F
end

_math_shape(::MathGGA{:b88_x}) = _ChannelSum()
kind(::MathGGA{:b88_x}) = :exchange
