# Written by gen/convert.jl from math/gga/hjs_pbe_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:hjs_pbe_x}) = Val(:hjs_pbe_x)
_math_density(::Val{:hjs_pbe_x}) = 5.0e-12
_math_external(::Val{:hjs_pbe_x}) = (:omega,)
_math_defaults(::Val{:hjs_pbe_x}, ::Type{Float64}) = (; omega = 0.11, a = (0.0159941, 0.0852995, -0.160368, 0.152645, -0.0971263, 0.0422061), b = (5.33319, -12.478, 11.0988, -5.11013, 1.71468, -0.61038, 0.307555, -0.0770547, 0.033484))
_math_defaults(::Val{:hjs_pbe_x}, ::Type{Float32}) = (; omega = 0.11f0, a = (0.0159941f0, 0.0852995f0, -0.160368f0, 0.152645f0, -0.0971263f0, 0.0422061f0), b = (5.33319f0, -12.478f0, 11.0988f0, -5.11013f0, 1.71468f0, -0.61038f0, 0.307555f0, -0.0770547f0, 0.033484f0))
_math_defaults(::Val{:hjs_pbe_x}, ::Type{BigFloat}) = (; omega = big"0.11", a = (big"0.0159941", big"0.0852995", big"-0.160368", big"0.152645", big"-0.0971263", big"0.0422061"), b = (big"5.33319", big"-12.4780", big"11.0988", big"-5.11013", big"1.71468", big"-0.610380", big"0.307555", big"-0.0770547", big"0.0334840"))
_math_file(::Val{:hjs_b88_x}) = Val(:hjs_pbe_x)
_math_density(::Val{:hjs_b88_x}) = 1.0e-7
_math_external(::Val{:hjs_b88_x}) = (:omega,)
_math_defaults(::Val{:hjs_b88_x}, ::Type{Float64}) = (; omega = 0.11, a = (0.00968615, -0.0242498, 0.0259009, -0.0136606, 0.00309606, -7.32583e-5), b = (-2.50356, 2.79656, -1.79401, 0.714888, -0.165924, 0.0118379, 0.0037806, -0.000157905, 1.45323e-6))
_math_defaults(::Val{:hjs_b88_x}, ::Type{Float32}) = (; omega = 0.11f0, a = (0.00968615f0, -0.0242498f0, 0.0259009f0, -0.0136606f0, 0.00309606f0, -7.32583f-5), b = (-2.50356f0, 2.79656f0, -1.79401f0, 0.714888f0, -0.165924f0, 0.0118379f0, 0.0037806f0, -0.000157905f0, 1.45323f-6))
_math_defaults(::Val{:hjs_b88_x}, ::Type{BigFloat}) = (; omega = big"0.11", a = (big"0.00968615", big"-0.0242498", big"0.0259009", big"-0.0136606", big"0.00309606", big"-7.32583e-5"), b = (big"-2.50356", big"2.79656", big"-1.79401", big"0.714888", big"-0.165924", big"0.0118379", big"0.0037806", big"-1.57905e-4", big"1.45323e-6"))
_math_file(::Val{:hjs_b97x_x}) = Val(:hjs_pbe_x)
_math_density(::Val{:hjs_b97x_x}) = 1.0e-10
_math_external(::Val{:hjs_b97x_x}) = (:omega,)
_math_defaults(::Val{:hjs_b97x_x}, ::Type{Float64}) = (; omega = 0.11, a = (0.0027355, 0.043297, -0.0669379, 0.069906, -0.0474635, 0.0153092), b = (15.8279, -26.8145, 17.8127, -5.98246, 1.25408, -0.270783, 0.0919536, -0.014096, 0.0045466))
_math_defaults(::Val{:hjs_b97x_x}, ::Type{Float32}) = (; omega = 0.11f0, a = (0.0027355f0, 0.043297f0, -0.0669379f0, 0.069906f0, -0.0474635f0, 0.0153092f0), b = (15.8279f0, -26.8145f0, 17.8127f0, -5.98246f0, 1.25408f0, -0.270783f0, 0.0919536f0, -0.014096f0, 0.0045466f0))
_math_defaults(::Val{:hjs_b97x_x}, ::Type{BigFloat}) = (; omega = big"0.11", a = (big"0.0027355", big"0.0432970", big"-0.0669379", big"0.0699060", big"-0.0474635", big"0.0153092"), b = (big"15.8279", big"-26.8145", big"17.8127", big"-5.98246", big"1.25408", big"-0.270783", big"0.0919536", big"-0.0140960", big"0.0045466"))
_math_file(::Val{:hjs_pbe_sol_x}) = Val(:hjs_pbe_x)
_math_density(::Val{:hjs_pbe_sol_x}) = 5.0e-12
_math_external(::Val{:hjs_pbe_sol_x}) = (:omega,)
_math_defaults(::Val{:hjs_pbe_sol_x}, ::Type{Float64}) = (; omega = 0.11, a = (0.0047333, 0.0403304, -0.0574615, 0.0435395, -0.0216251, 0.0063721), b = (8.52056, -13.9885, 9.28583, -3.27287, 0.843499, -0.235543, 0.0847074, -0.0171561, 0.0050552))
_math_defaults(::Val{:hjs_pbe_sol_x}, ::Type{Float32}) = (; omega = 0.11f0, a = (0.0047333f0, 0.0403304f0, -0.0574615f0, 0.0435395f0, -0.0216251f0, 0.0063721f0), b = (8.52056f0, -13.9885f0, 9.28583f0, -3.27287f0, 0.843499f0, -0.235543f0, 0.0847074f0, -0.0171561f0, 0.0050552f0))
_math_defaults(::Val{:hjs_pbe_sol_x}, ::Type{BigFloat}) = (; omega = big"0.11", a = (big"0.0047333", big"0.0403304", big"-0.0574615", big"0.0435395", big"-0.0216251", big"0.0063721"), b = (big"8.52056", big"-13.9885", big"9.28583", big"-3.27287", big"0.843499", big"-0.235543", big"0.0847074", big"-0.0171561", big"0.0050552"))
_math_constants(::Val{:hjs_pbe_x}, ::Type{Float64}) = (; _c1 = 0.1282782438530422, _c2 = 0.00027077715630730573, floor = 1.0e-10, _c4 = 0.118649, _c5 = 0.0006094558461489096, _c6 = 0.0041138269615051395, _r1_2 = 0.5, hD = 0.60965, hA = 0.757211, _r2_5 = 0.4, _c9 = 0.028363733333333332, _c10 = 0.9086532, _c11 = 1.4179630807244128, _r12_5 = 2.4, _c12 = 0.04727288888888889, _r2_9 = 0.2222222222222222, _r1_9 = 0.1111111111111111, _c13 = -0.60965, _c14 = 0.147561, _c15 = -0.9305257363491001, _c16 = 3.897777089720754)
_math_constants(::Val{:hjs_pbe_x}, ::Type{Float32}) = (; _c1 = 0.12827824f0, _c2 = 0.00027077715f0, floor = 1.0f-10, _c4 = 0.118649f0, _c5 = 0.00060945586f0, _c6 = 0.004113827f0, _r1_2 = 0.5f0, hD = 0.60965f0, hA = 0.757211f0, _r2_5 = 0.4f0, _c9 = 0.028363733f0, _c10 = 0.9086532f0, _c11 = 1.417963f0, _r12_5 = 2.4f0, _c12 = 0.047272887f0, _r2_9 = 0.22222222f0, _r1_9 = 0.11111111f0, _c13 = -0.60965f0, _c14 = 0.147561f0, _c15 = -0.9305257f0, _c16 = 3.897777f0)
_math_constants(::Val{:hjs_pbe_x}, ::Type{BigFloat}) = (; _c1 = big"1.282782438530421943003109254455883701295729654143265303235955781047127363146449e-01", _c2 = big"2.707771563073057199316877690157781995561749972074476089189616417811933436259943e-04", floor = big"1e-10", _c4 = big"1.186489999999999999999999999999999999999999999999999999999999999999999999999999e-01", _c5 = big"6.094558461489095372999253702376871845054636437672169807740155227721027249079767e-04", _c6 = big"4.113826961505139376774496249104388495411879595428714620224604778711693393128878e-03", _r1_2 = big"5e-01", hD = big"0.609650", hA = big"0.757211", _r2_5 = big"4.000000000000000000000000000000000000000000000000000000000000000000000000000009e-01", _c9 = big"2.836373333333333333333333333333333333333333333333333333333333333333333333333332e-02", _c10 = big"9.086532000000000000000000000000000000000000000000000000000000000000000000000026e-01", _c11 = big"1.417963080724412821838533986672916146238039564897909702571046231882329027672823e+00", _r12_5 = big"2.400000000000000000000000000000000000000000000000000000000000000000000000000014e+00", _c12 = big"4.727288888888888888888888888888888888888888888888888888888888888888888888888914e-02", _r2_9 = big"2.222222222222222222222222222222222222222222222222222222222222222222222222222217e-01", _r1_9 = big"1.111111111111111111111111111111111111111111111111111111111111111111111111111109e-01", _c13 = big"-6.096500000000000000000000000000000000000000000000000000000000000000000000000002e-01", _c14 = big"1.475609999999999999999999999999999999999999999999999999999999999999999999999992e-01", _c15 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c16 = big"3.897777089720753958963470917799856744015612295839055944812312475788660517359973e+00")

@inline function _math_construct(::Val{:hjs_pbe_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c16) = _math_constants(Val(:hjs_pbe_x), _R)
    (; omega) = _q
    _q2 = omega / _c16
    _q1 = _q2^2
    _q3 = 9 * _q2
    _q4 = 3 * _q1
    return MathGGA{:hjs_pbe_x, _T, _P}((; _q..., _q2, _q1, _q3, _q4), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:hjs_pbe_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c10, _c11, _c12, _c13, _c14, _c15, _c2, _c4, _c5, _c6, _c9, _r12_5, _r1_2, _r1_9, _r2_5, _r2_9, floor, hA, hD) = _math_constants(Val(:hjs_pbe_x), _R)
    (; _q1, _q2, _q3, _q4, a, b) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    _v4 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_sqrt(_u1)
                local _v3 = _c1 * _v2
                local sH_s = _math_max(_c2 * fast_div(_u1^2 * _math_poly(_v3, a), 1 + _c1 * (_v2 * _math_poly(_v3, b))), floor)
                local CF_s = -_c4 - _c5 * fast_div(_u1, 1 + _c6 * _u1) - _r1_2 * sH_s
                local lam_s = hD + sH_s
                local eta_s = _math_max(hA + sH_s, floor)
                local EG_s = -_r2_5 * (CF_s * lam_s) + _c9 * lam_s^2 - _c10 * lam_s^3 - _math_rpow(lam_s, Val(7), Val(2)) * (_c11 + _r12_5 * (fast_sqrt(sH_s) - fast_sqrt(eta_s)))
                return (sH_s, CF_s, EG_s, eta_s)
            end
        ), sigma_s * _math_rpow(n_s, Val(-8), Val(3))
    )
    sH_s = _v4[1]
    CF_s = _v4[2]
    EG_s = _v4[3]
    eta_s = _v4[4]
    lam_s = hD + sH_s
    _v5 = _math_rpow(n_s, Val(-2), Val(3))
    _v6 = _q1 * _v5
    _v7 = lam_s + _v6
    rl_s = fast_sqrt(_v7)
    _nu_s_ = fast_invcbrt(n_s)
    nu_s = _q2 * _nu_s_
    _v8 = rl_s * (rl_s + nu_s)
    w_s = fast_inv(_v8)
    _chi_s_ = fast_div(_nu_s_, rl_s)
    chi_s = _q2 * _chi_s_
    hole_s = _c12 * w_s - _r2_9 * ((CF_s * fast_inv(_v8^2)) * (2 + chi_s)) - _r1_9 * ((EG_s * fast_inv(_v8^3)) * (8 + _q3 * _chi_s_ + _q4 * fast_div(_v5, _v7)))
    rz_s = fast_sqrt(sH_s + _v6)
    re_s = fast_sqrt(eta_s + _v6)
    _v9 = nu_s + rl_s
    _v11 = _math_through(@inline((_u10) -> _math_log1p(fast_div(_c13, _u10))), (rz_s + rl_s) * _v9)
    _v12 = hA * fast_div(fast_div(sH_s, rz_s + nu_s) + fast_div(eta_s, re_s + nu_s), rz_s + re_s) + 2 * (sH_s * _v11)
    _v14 = _math_through(@inline((_u13) -> _math_log1p(fast_div(_c14, _u13))), (re_s + rl_s) * _v9)
    tail_s = _v12 - 2 * (eta_s * _v14)
    return (; energy = _c15 * (_math_rpow(n_s, Val(4), Val(3)) * (hole_s + tail_s)))
end

_math_shape(::MathGGA{:hjs_pbe_x}) = _ChannelSum()
kind(::MathGGA{:hjs_pbe_x}) = :exchange
