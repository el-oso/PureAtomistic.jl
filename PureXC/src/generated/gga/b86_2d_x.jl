# Written by gen/convert.jl from math/gga/b86_2d_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:b86_2d_x}) = Val(:b86_2d_x)
_math_external(::Val{:b86_2d_x}) = ()
_math_defaults(::Val{:b86_2d_x}, ::Type{Float64}) = (; beta = 0.002105, gamma = 0.000119)
_math_defaults(::Val{:b86_2d_x}, ::Type{Float32}) = (; beta = 0.002105f0, gamma = 0.000119f0)
_math_defaults(::Val{:b86_2d_x}, ::Type{BigFloat}) = (; beta = big"0.002105", gamma = big"0.000119")
_math_constants(::Val{:b86_2d_x}, ::Type{Float64}) = (; _c1 = -1.5045055561273502)
_math_constants(::Val{:b86_2d_x}, ::Type{Float32}) = (; _c1 = -1.5045055f0)
_math_constants(::Val{:b86_2d_x}, ::Type{BigFloat}) = (; _c1 = big"-1.504505556127350098528211870828726895584135011543996951584228591228379915843982e+00")

@inline function _math_construct(::Val{:b86_2d_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathGGA{:b86_2d_x, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:b86_2d_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:b86_2d_x), _R)
    (; beta, gamma) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v1 = _sigma_s * _math_rpow(_n_s, Val(-3), Val(1))
    return (; energy = _c1 * (_math_rpow(_n_s, Val(3), Val(2)) * fast_div(1 + beta * _v1, 1 + gamma * _v1)))
end

_math_shape(::MathGGA{:b86_2d_x}) = _ChannelSum()
kind(::MathGGA{:b86_2d_x}) = :exchange
