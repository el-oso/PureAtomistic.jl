# Written by gen/convert.jl from math/mgga/csk1_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:csk1_k}) = Val(:csk1_k)
_math_external(::Val{:csk1_k}) = ()
_math_defaults(::Val{:csk1_k}, ::Type{Float64}) = (; a = 1.0, dmax = 4.503599627370496e15)
_math_defaults(::Val{:csk1_k}, ::Type{Float32}) = (; a = 1.0f0, dmax = 4.5035996f15)
_math_defaults(::Val{:csk1_k}, ::Type{BigFloat}) = (; a = big"1.0", dmax = big"4503599627370496.0")
_math_file(::Val{:csk4_k}) = Val(:csk1_k)
_math_external(::Val{:csk4_k}) = ()
_math_defaults(::Val{:csk4_k}, ::Type{Float64}) = (; a = 4.0, dmax = 8192.0)
_math_defaults(::Val{:csk4_k}, ::Type{Float32}) = (; a = 4.0f0, dmax = 8192.0f0)
_math_defaults(::Val{:csk4_k}, ::Type{BigFloat}) = (; a = big"4.0", dmax = big"8192.0")
_math_constants(::Val{:csk1_k}, ::Type{Float64}) = (; _c1 = 0.036567350768934574, _c2 = 0.02437823384595638, dmin = 0.001, _r1_2 = 0.5, _rm1_6 = -0.16666666666666666, _r1_24 = 0.041666666666666664, _rm1_120 = -0.008333333333333333, _r1_720 = 0.001388888888888889, _rm1_5040 = -0.0001984126984126984, _r1_40320 = 2.48015873015873e-5, _rm1_362880 = -2.7557319223985893e-6, _r1_3628800 = 2.755731922398589e-7, _rm1_39916800 = -2.505210838544172e-8, _r1_479001600 = 2.08767569878681e-9, _c3 = -1.6059043836821613e-10, _c4 = 1.1470745597729725e-11, _c5 = 4.557799872345597, _c6 = 0.02742551307670093)
_math_constants(::Val{:csk1_k}, ::Type{Float32}) = (; _c1 = 0.03656735f0, _c2 = 0.024378235f0, dmin = 0.001f0, _r1_2 = 0.5f0, _rm1_6 = -0.16666667f0, _r1_24 = 0.041666668f0, _rm1_120 = -0.008333334f0, _r1_720 = 0.0013888889f0, _rm1_5040 = -0.0001984127f0, _r1_40320 = 2.4801588f-5, _rm1_362880 = -2.7557319f-6, _r1_3628800 = 2.755732f-7, _rm1_39916800 = -2.5052108f-8, _r1_479001600 = 2.0876756f-9, _c3 = -1.6059044f-10, _c4 = 1.1470745f-11, _c5 = 4.5578f0, _c6 = 0.027425513f0)
_math_constants(::Val{:csk1_k}, ::Type{BigFloat}) = (; _c1 = big"3.65673507689345722379955222142612310703278186260330188464409313663261634944785e-02", _c2 = big"2.4378233845956381491997014809507487380218545750688679230960620910884108996319e-02", dmin = big"9.999999999999999999999999999999999999999999999999999999999999999999999999999961e-04", _r1_2 = big"5e-01", _rm1_6 = big"-1.666666666666666666666666666666666666666666666666666666666666666666666666666674e-01", _r1_24 = big"4.166666666666666666666666666666666666666666666666666666666666666666666666666685e-02", _rm1_120 = big"-8.333333333333333333333333333333333333333333333333333333333333333333333333333396e-03", _r1_720 = big"1.388888888888888888888888888888888888888888888888888888888888888888888888888883e-03", _rm1_5040 = big"-1.984126984126984126984126984126984126984126984126984126984126984126984126984127e-04", _r1_40320 = big"2.480158730158730158730158730158730158730158730158730158730158730158730158730159e-05", _rm1_362880 = big"-2.755731922398589065255731922398589065255731922398589065255731922398589065255725e-06", _r1_3628800 = big"2.755731922398589065255731922398589065255731922398589065255731922398589065255716e-07", _rm1_39916800 = big"-2.505210838544171877505210838544171877505210838544171877505210838544171877505204e-08", _r1_479001600 = big"2.087675698786809897921009032120143231254342365453476564587675698786809897921014e-09", _c3 = big"-1.605904383682161459939237717015494793272571050348828126605904383682161459939241e-10", _c4 = big"1.147074559772972471385169797868210566623265035963448661861360274058686757099453e-11", _c5 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c6 = big"2.742551307670092917849664166069592330274586396952476413483069852474462262085901e-02")

@inline function _math_construct(::Val{:csk1_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; a, dmax) = _q
    _q3 = -dmax
    _q1 = -a
    _q2 = 1 / a
    return MathLaplacian{:csk1_k, _T, _P}((; _q..., _q3, _q1, _q2), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathLaplacian{:csk1_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3, _c4, _c5, _c6, _r1_2, _r1_24, _r1_3628800, _r1_40320, _r1_479001600, _r1_720, _rm1_120, _rm1_362880, _rm1_39916800, _rm1_5040, _rm1_6, dmin) = _math_constants(Val(:csk1_k), _R)
    (; _q1, _q2, _q3) = _f.params
    lapl_s = _s.lapl
    n_s = _s.n
    sigma_s = _s.sigma
    _v1 = sigma_s * _math_rpow(n_s, Val(-8), Val(3))
    d_s = _c1 * (lapl_s * _math_rpow(n_s, Val(-5), Val(3))) - _c2 * _v1
    T_s = _math_through(
        @inline(
            function (_u2)
                local t_s = _math_pow(_math_max(-_u2, dmin), _q1)
                local far_s = _math_min(t_s, _r1_2)
                local near_s = _math_max(t_s, _r1_2)
                local w_s = _math_select(_math_lt(t_s, _r1_2), -far_s * _math_poly(far_s, (_r1_2, _rm1_6, _r1_24, _rm1_120, _r1_720, _rm1_5040, _r1_40320, _rm1_362880, _r1_3628800, _rm1_39916800, _r1_479001600, _c3, _c4)), -_math_exp(-near_s))
                local root_s = _math_expm1(_q2 * _math_log1p(w_s))
                local T_s = _math_select(_math_lt(_u2, _q3), 1, _math_select(_math_lt(t_s, _r1_2), -root_s, 1 + _u2 + _u2 * root_s))
                return T_s
            end
        ), d_s
    )
    return (; energy = _c5 * (_math_rpow(n_s, Val(5), Val(3)) * (_c6 * _v1 + T_s)))
end

_math_shape(::MathLaplacian{:csk1_k}) = _ChannelSum()
kind(::MathLaplacian{:csk1_k}) = :kinetic

# The formula takes the Laplacian and no τ: the τ of the caller is ignored completely, σ is not bounded by 8nτ.
_math_uses_tau(::MathLaplacian{:csk1_k}) = Val(false)
