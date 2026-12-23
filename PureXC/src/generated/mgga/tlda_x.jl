# Written by gen/convert.jl from math/mgga/tlda_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:tlda_x}) = Val(:tlda_x)
_math_external(::Val{:tlda_x}) = ()
_math_defaults(::Val{:tlda_x}, ::Type{Float64}) = (; c = 0.25)
_math_defaults(::Val{:tlda_x}, ::Type{Float32}) = (; c = 0.25f0)
_math_defaults(::Val{:tlda_x}, ::Type{BigFloat}) = (; c = big"0.25")
_math_constants(::Val{:tlda_x}, ::Type{Float64}) = (; _c1 = -0.9305257363491001, _c2 = 0.21940410461360743)
_math_constants(::Val{:tlda_x}, ::Type{Float32}) = (; _c1 = -0.9305257f0, _c2 = 0.2194041f0)
_math_constants(::Val{:tlda_x}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c2 = big"2.194041046136074334279731332855673864219669117561981130786455881979569809668721e-01")

@inline function _math_construct(::Val{:tlda_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; c) = _q
    _q1 = 4 * c / 5
    return MathMGGA{:tlda_x, _T, _P}((; _q..., _q1), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:tlda_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2) = _math_constants(Val(:tlda_x), _R)
    (; _q1) = _f.params
    _n_s = _s.n
    _tau_s = _s.tau
    return (; energy = _c1 * (_math_rpow(_n_s, Val(4), Val(3)) * _math_pow(_c2 * (_tau_s * _math_rpow(_n_s, Val(-5), Val(3))), _q1)))
end

_math_shape(::MathMGGA{:tlda_x}) = _ChannelSum()
kind(::MathMGGA{:tlda_x}) = :exchange
