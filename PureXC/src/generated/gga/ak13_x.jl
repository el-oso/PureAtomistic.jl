# Written by gen/convert.jl from math/gga/ak13_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:ak13_x}) = Val(:ak13_x)
_math_external(::Val{:ak13_x}) = ()
_math_defaults(::Val{:ak13_x}, ::Type{Float64}) = (;)
_math_defaults(::Val{:ak13_x}, ::Type{Float32}) = (;)
_math_defaults(::Val{:ak13_x}, ::Type{BigFloat}) = (;)
_math_constants(::Val{:ak13_x}, ::Type{Float64}) = (; _c1 = 0.1282782438530422, _c2 = 0.22443435267279166, _c3 = 0.20859753244402102, _c4 = -0.9305257363491001)
_math_constants(::Val{:ak13_x}, ::Type{Float32}) = (; _c1 = 0.12827824f0, _c2 = 0.22443435f0, _c3 = 0.20859753f0, _c4 = -0.9305257f0)
_math_constants(::Val{:ak13_x}, ::Type{BigFloat}) = (; _c1 = big"1.282782438530421943003109254455883701295729654143265303235955781047127363146449e-01", _c2 = big"2.244343526727916701919149073626889822392502441183168393014608380582832943272228e-01", _c3 = big"2.085975324440210289202715832336039982726362977708691195084243469342446849056623e-01", _c4 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:ak13_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathGGA{:ak13_x, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:ak13_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3, _c4) = _math_constants(Val(:ak13_x), _R)
    _n_s = _s.n
    _sigma_s = _s.sigma
    F = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_sqrt(_u1)
                local _v3 = fast_log1p(_c1 * _v2)
                local F = 1 + _c2 * (_v2 * _v3) - _c3 * (_v2 * fast_log1p(_v3))
                return F
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    return (; energy = _c4 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathGGA{:ak13_x}) = _ChannelSum()
kind(::MathGGA{:ak13_x}) = :exchange
