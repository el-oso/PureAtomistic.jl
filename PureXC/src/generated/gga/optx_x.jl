# Written by gen/convert.jl from math/gga/optx_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:optx_x}) = Val(:optx_x)
_math_external(::Val{:optx_x}) = ()
_math_defaults(::Val{:optx_x}, ::Type{Float64}) = (; a1 = 1.05151, a2 = 1.43169, gamma = 0.006)
_math_defaults(::Val{:optx_x}, ::Type{Float32}) = (; a1 = 1.05151f0, a2 = 1.43169f0, gamma = 0.006f0)
_math_defaults(::Val{:optx_x}, ::Type{BigFloat}) = (; a1 = big"1.05151", a2 = big"1.43169", gamma = big"0.006")
_math_constants(::Val{:optx_x}, ::Type{Float64}) = (; _c1 = -0.9305257363491001, Cx = 0.9305257363491001)
_math_constants(::Val{:optx_x}, ::Type{Float32}) = (; _c1 = -0.9305257f0, Cx = 0.9305257f0)
_math_constants(::Val{:optx_x}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", Cx = big"9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:optx_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; Cx) = _math_constants(Val(:optx_x), _R)
    (; a2, gamma) = _q
    _q1 = (a2 / Cx) * gamma^2
    return MathGGA{:optx_x, _T, _P}((; _q..., _q1), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:optx_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:optx_x), _R)
    (; _q1, a1, gamma) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _w_ = fast_div(_u1, 1 + gamma * _u1)
                return _w_^2
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    return (; energy = _c1 * (_math_rpow(_n_s, Val(4), Val(3)) * (a1 + _q1 * _v2)))
end

_math_shape(::MathGGA{:optx_x}) = _ChannelSum()
kind(::MathGGA{:optx_x}) = :exchange
