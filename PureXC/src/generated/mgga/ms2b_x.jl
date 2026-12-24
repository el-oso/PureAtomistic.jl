# Written by gen/convert.jl from math/mgga/ms2b_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:ms2b_x}) = Val(:ms2b_x)
_math_external(::Val{:ms2b_x}) = ()
_math_defaults(::Val{:ms2b_x}, ::Type{Float64}) = (; b = 1.546875, c = 0.14607, kappa = 0.504)
_math_defaults(::Val{:ms2b_x}, ::Type{Float32}) = (; b = 1.546875f0, c = 0.14607f0, kappa = 0.504f0)
_math_defaults(::Val{:ms2b_x}, ::Type{BigFloat}) = (; b = big"1.546875e+00", c = big"0.14607", kappa = big"0.504")
_math_file(::Val{:ms2bs_x}) = Val(:ms2b_x)
_math_external(::Val{:ms2bs_x}) = ()
_math_defaults(::Val{:ms2bs_x}, ::Type{Float64}) = (; b = 4.3011, c = 0.12268, kappa = 0.6263)
_math_defaults(::Val{:ms2bs_x}, ::Type{Float32}) = (; b = 4.3011f0, c = 0.12268f0, kappa = 0.6263f0)
_math_defaults(::Val{:ms2bs_x}, ::Type{BigFloat}) = (; b = big"4.3011", c = big"0.12268", kappa = big"0.6263")
_math_constants(::Val{:ms2b_x}, ::Type{Float64}) = (; _c1 = 0.002031519487163032, _r1_8 = 0.125, _c2 = 0.21940410461360743, _c3 = 0.02742551307670093, _c4 = 0.19255264448519518, _c5 = 0.08449368110851305, _c6 = -0.9305257363491001, _c7 = 0.007139182147267094)
_math_constants(::Val{:ms2b_x}, ::Type{Float32}) = (; _c1 = 0.0020315195f0, _r1_8 = 0.125f0, _c2 = 0.2194041f0, _c3 = 0.027425513f0, _c4 = 0.19255264f0, _c5 = 0.08449368f0, _c6 = -0.9305257f0, _c7 = 0.007139182f0)
_math_constants(::Val{:ms2b_x}, ::Type{BigFloat}) = (; _c1 = big"2.03151948716303179099975123412562394835154547922405660258005174257367574969325e-03", _r1_8 = big"1.25e-01", _c2 = big"2.194041046136074334279731332855673864219669117561981130786455881979569809668721e-01", _c3 = big"2.742551307670092917849664166069592330274586396952476413483069852474462262085901e-02", _c4 = big"1.925526444851951786180890801889978307955022202364071885645949452666263776895962e-01", _c5 = big"8.44936811085130468243027429392485114553728547624548371865681931849684170827319e-02", _c6 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c7 = big"7.139182147267094537196479349761051817730949327861994358629098337783595380939136e-03")

@inline function _math_construct(::Val{:ms2b_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c7) = _math_constants(Val(:ms2b_x), _R)
    (; b, c, kappa) = _q
    _q1 = 1 + kappa
    _q2 = kappa^2
    _q3 = _c7 * b
    _q4 = kappa + c
    return MathMGGA{:ms2b_x, _T, _P}((; _q..., _q1, _q2, _q3, _q4), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:ms2b_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3, _c4, _c5, _c6, _r1_8) = _math_constants(Val(:ms2b_x), _R)
    (; _q1, _q2, _q3, _q4, kappa) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _tau_s = _s.tau
    _v1 = _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    _v2 = _c1 * _v1
    F1 = _q1 - fast_div(_q2, kappa + _v2)
    _v3 = (_tau_s - _r1_8 * fast_div(_sigma_s, _n_s)) * _math_rpow(_n_s, Val(-5), Val(3))
    _beta_ = fast_div(_v3, 1 + _c2 * _v3 + _c3 * _v1)
    f = _math_through(
        @inline(
            function (_u4)
                local f = fast_div((1 - _c4 * _u4^2)^3, 1 + _c5 * _u4^3 + _q3 * _math_ipow(_u4, Val(6)))
                return f
            end
        ), _beta_
    )
    F0 = _q1 - fast_div(_q2, _q4 + _v2)
    F = F1 + f * (F0 - F1)
    return (; energy = _c6 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathMGGA{:ms2b_x}) = _ChannelSum()
kind(::MathMGGA{:ms2b_x}) = :exchange
