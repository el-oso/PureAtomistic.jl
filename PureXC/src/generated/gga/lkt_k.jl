# Written by gen/convert.jl from math/gga/lkt_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lkt_k}) = Val(:lkt_k)
_math_external(::Val{:lkt_k}) = ()
_math_defaults(::Val{:lkt_k}, ::Type{Float64}) = (; a = 1.3)
_math_defaults(::Val{:lkt_k}, ::Type{Float32}) = (; a = 1.3f0)
_math_defaults(::Val{:lkt_k}, ::Type{BigFloat}) = (; a = big"1.3")
_math_constants(::Val{:lkt_k}, ::Type{Float64}) = (; _c1 = 0.02742551307670093, _c2 = 4.557799872345597, _c3 = -0.1282782438530422, _c4 = -0.2565564877060844)
_math_constants(::Val{:lkt_k}, ::Type{Float32}) = (; _c1 = 0.027425513f0, _c2 = 4.5578f0, _c3 = -0.12827824f0, _c4 = -0.25655648f0)
_math_constants(::Val{:lkt_k}, ::Type{BigFloat}) = (; _c1 = big"2.742551307670092917849664166069592330274586396952476413483069852474462262085901e-02", _c2 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c3 = big"-1.282782438530421943003109254455883701295729654143265303235955781047127363146449e-01", _c4 = big"-2.565564877060843886006218508911767402591459308286530606471911562094254726292898e-01")

@inline function _math_construct(::Val{:lkt_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c3, _c4) = _math_constants(Val(:lkt_k), _R)
    (; a) = _q
    _q1 = _c3 * a
    _q2 = _c4 * a
    return MathGGA{:lkt_k, _T, _P}((; _q..., _q1, _q2), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:lkt_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2) = _math_constants(Val(:lkt_k), _R)
    (; _q1, _q2) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    F = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_sqrt(_u1)
                local _sech_ = _math_exp(_q1 * _v2) / (1 + _math_exp(_q2 * _v2))
                local sech = 2 * _sech_
                local F = sech + _c1 * _u1
                return F
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    return (; energy = _c2 * (_math_rpow(_n_s, Val(5), Val(3)) * F))
end

_math_shape(::MathGGA{:lkt_k}) = _ChannelSum()
kind(::MathGGA{:lkt_k}) = :kinetic
