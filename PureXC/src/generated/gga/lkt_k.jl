# Written by gen/convert.jl from math/gga/lkt_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lkt_k}) = Val(:lkt_k)
_math_external(::Val{:lkt_k}) = ()
_math_defaults(::Val{:lkt_k}, ::Type{Float64}) = (; a = 1.3)
_math_defaults(::Val{:lkt_k}, ::Type{Float32}) = (; a = 1.3f0)
_math_defaults(::Val{:lkt_k}, ::Type{BigFloat}) = (; a = big"1.3")
_math_constants(::Val{:lkt_k}, ::Type{Float64}) = (; _r1_4 = 0.25, _r1_2 = 0.5, _r1_24 = 0.041666666666666664, _r1_720 = 0.001388888888888889, _r1_40320 = 2.48015873015873e-5, _r1_3628800 = 2.755731922398589e-7, _r1_479001600 = 2.08767569878681e-9, _c1 = 1.1470745597729725e-11, _c2 = 0.02742551307670093, _c3 = 4.557799872345597, _c4 = 0.1282782438530422, _c5 = -0.1282782438530422, _c6 = -0.2565564877060844)
_math_constants(::Val{:lkt_k}, ::Type{Float32}) = (; _r1_4 = 0.25f0, _r1_2 = 0.5f0, _r1_24 = 0.041666668f0, _r1_720 = 0.0013888889f0, _r1_40320 = 2.4801588f-5, _r1_3628800 = 2.755732f-7, _r1_479001600 = 2.0876756f-9, _c1 = 1.1470745f-11, _c2 = 0.027425513f0, _c3 = 4.5578f0, _c4 = 0.12827824f0, _c5 = -0.12827824f0, _c6 = -0.25655648f0)
_math_constants(::Val{:lkt_k}, ::Type{BigFloat}) = (; _r1_4 = big"2.5e-01", _r1_2 = big"5e-01", _r1_24 = big"4.166666666666666666666666666666666666666666666666666666666666666666666666666685e-02", _r1_720 = big"1.388888888888888888888888888888888888888888888888888888888888888888888888888883e-03", _r1_40320 = big"2.480158730158730158730158730158730158730158730158730158730158730158730158730159e-05", _r1_3628800 = big"2.755731922398589065255731922398589065255731922398589065255731922398589065255716e-07", _r1_479001600 = big"2.087675698786809897921009032120143231254342365453476564587675698786809897921014e-09", _c1 = big"1.147074559772972471385169797868210566623265035963448661861360274058686757099453e-11", _c2 = big"2.742551307670092917849664166069592330274586396952476413483069852474462262085901e-02", _c3 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c4 = big"1.282782438530421943003109254455883701295729654143265303235955781047127363146449e-01", _c5 = big"-1.282782438530421943003109254455883701295729654143265303235955781047127363146449e-01", _c6 = big"-2.565564877060843886006218508911767402591459308286530606471911562094254726292898e-01")

@inline function _math_construct(::Val{:lkt_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c4, _c5, _c6) = _math_constants(Val(:lkt_k), _R)
    (; a) = _q
    _q1 = (_c4 * a)^2
    _q2 = _c5 * a
    _q3 = _c6 * a
    return MathGGA{:lkt_k, _T, _P}((; _q..., _q1, _q2, _q3), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:lkt_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3, _r1_2, _r1_24, _r1_3628800, _r1_4, _r1_40320, _r1_479001600, _r1_720) = _math_constants(Val(:lkt_k), _R)
    (; _q1, _q2, _q3) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _as2_ = _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    F = _math_through(
        @inline(
            function (_u1)
                local as2 = _q1 * _u1
                local _v2 = fast_sqrt(_u1)
                local sech = _math_select(_math_lt(as2, _r1_4), fast_inv(_math_poly(as2, (1, _r1_2, _r1_24, _r1_720, _r1_40320, _r1_3628800, _r1_479001600, _c1))), 2 * fast_div(_math_exp(_q2 * _v2), 1 + _math_exp(_q3 * _v2)))
                local F = sech + _c2 * _u1
                return F
            end
        ), _as2_
    )
    return (; energy = _c3 * (_math_rpow(_n_s, Val(5), Val(3)) * F))
end

_math_shape(::MathGGA{:lkt_k}) = _ChannelSum()
kind(::MathGGA{:lkt_k}) = :kinetic
