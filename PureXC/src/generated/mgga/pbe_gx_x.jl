# Written by gen/convert.jl from math/mgga/pbe_gx_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pbe_gx_x}) = Val(:pbe_gx_x)
_math_external(::Val{:pbe_gx_x}) = ()
_math_defaults(::Val{:pbe_gx_x}, ::Type{Float64}) = (; mx = 0.001015549)
_math_defaults(::Val{:pbe_gx_x}, ::Type{Float32}) = (; mx = 0.001015549f0)
_math_defaults(::Val{:pbe_gx_x}, ::Type{BigFloat}) = (; mx = big"0.001015549")
_math_constants(::Val{:pbe_gx_x}, ::Type{Float64}) = (; _c1 = 0.016455307846020558, _c2 = 0.21940410461360743, _r1_8 = 0.125, _c3 = -0.9305257363491001)
_math_constants(::Val{:pbe_gx_x}, ::Type{Float32}) = (; _c1 = 0.016455308f0, _c2 = 0.2194041f0, _r1_8 = 0.125f0, _c3 = -0.9305257f0)
_math_constants(::Val{:pbe_gx_x}, ::Type{BigFloat}) = (; _c1 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c2 = big"2.194041046136074334279731332855673864219669117561981130786455881979569809668721e-01", _r1_8 = big"1.25e-01", _c3 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:pbe_gx_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathMGGA{:pbe_gx_x, _T, _P}(_q, (; gx_x = _math_build(Val(:gx_x), _P, _P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:pbe_gx_x}, _s::MathChannel)
    _c = _f.components
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3, _r1_8) = _math_constants(Val(:pbe_gx_x), _R)
    (; mx) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _tau_s = _s.tau
    _v1 = _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    _v2 = fast_div(_component_value(_c.gx_x, _c1 * _v1, _c2 * ((_tau_s - _r1_8 * fast_div(_sigma_s, _n_s)) * _math_rpow(_n_s, Val(-5), Val(3)))), 1 + mx * _v1)
    return (; energy = _c3 * (_math_rpow(_n_s, Val(4), Val(3)) * _v2))
end

_math_shape(::MathMGGA{:pbe_gx_x}) = _ChannelSum()
kind(::MathMGGA{:pbe_gx_x}) = :exchange
