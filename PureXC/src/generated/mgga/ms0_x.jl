# Written by gen/convert.jl from math/mgga/ms0_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:ms0_x}) = Val(:ms0_x)
_math_external(::Val{:ms0_x}) = ()
_math_defaults(::Val{:ms0_x}, ::Type{Float64}) = (; a0 = 0.0, b = 1.0, c = 0.28771, kappa = 0.29)
_math_defaults(::Val{:ms0_x}, ::Type{Float32}) = (; a0 = 0.0f0, b = 1.0f0, c = 0.28771f0, kappa = 0.29f0)
_math_defaults(::Val{:ms0_x}, ::Type{BigFloat}) = (; a0 = big"0.0", b = big"1.0", c = big"0.28771", kappa = big"0.29")
_math_file(::Val{:ms1_x}) = Val(:ms0_x)
_math_external(::Val{:ms1_x}) = ()
_math_defaults(::Val{:ms1_x}, ::Type{Float64}) = (; a0 = 0.0, b = 1.0, c = 0.1815, kappa = 0.404)
_math_defaults(::Val{:ms1_x}, ::Type{Float32}) = (; a0 = 0.0f0, b = 1.0f0, c = 0.1815f0, kappa = 0.404f0)
_math_defaults(::Val{:ms1_x}, ::Type{BigFloat}) = (; a0 = big"0.0", b = big"1.0", c = big"0.18150", kappa = big"0.404")
_math_file(::Val{:ms2_rev_x}) = Val(:ms0_x)
_math_external(::Val{:ms2_rev_x}) = ()
_math_defaults(::Val{:ms2_rev_x}, ::Type{Float64}) = (; a0 = 0.0, b = 4.0, c = 0.14607, kappa = 0.504)
_math_defaults(::Val{:ms2_rev_x}, ::Type{Float32}) = (; a0 = 0.0f0, b = 4.0f0, c = 0.14607f0, kappa = 0.504f0)
_math_defaults(::Val{:ms2_rev_x}, ::Type{BigFloat}) = (; a0 = big"0.0", b = big"4.0", c = big"0.14607", kappa = big"0.504")
_math_file(::Val{:ms2_x}) = Val(:ms0_x)
_math_external(::Val{:ms2_x}) = ()
_math_defaults(::Val{:ms2_x}, ::Type{Float64}) = (; a0 = 0.0, b = 4.0, c = 0.14601, kappa = 0.504)
_math_defaults(::Val{:ms2_x}, ::Type{Float32}) = (; a0 = 0.0f0, b = 4.0f0, c = 0.14601f0, kappa = 0.504f0)
_math_defaults(::Val{:ms2_x}, ::Type{BigFloat}) = (; a0 = big"0.0", b = big"4.0", c = big"0.14601", kappa = big"0.504")
_math_file(::Val{:ms2h_x}) = Val(:ms0_x)
_math_external(::Val{:ms2h_x}) = ()
_math_defaults(::Val{:ms2h_x}, ::Type{Float64}) = (; a0 = 0.09, b = 4.0, c = 0.14601, kappa = 0.504)
_math_defaults(::Val{:ms2h_x}, ::Type{Float32}) = (; a0 = 0.09f0, b = 4.0f0, c = 0.14601f0, kappa = 0.504f0)
_math_defaults(::Val{:ms2h_x}, ::Type{BigFloat}) = (; a0 = big"0.09", b = big"4.0", c = big"0.14601", kappa = big"0.504")
_math_constants(::Val{:ms0_x}, ::Type{Float64}) = (; _c1 = 0.002031519487163032, _r1_8 = 0.125, _c2 = 0.048138161121298796, _c3 = 0.01056171013856413, _c4 = 0.00011154972105104835, _c5 = -0.9305257363491001)
_math_constants(::Val{:ms0_x}, ::Type{Float32}) = (; _c1 = 0.0020315195f0, _r1_8 = 0.125f0, _c2 = 0.04813816f0, _c3 = 0.01056171f0, _c4 = 0.00011154972f0, _c5 = -0.9305257f0)
_math_constants(::Val{:ms0_x}, ::Type{BigFloat}) = (; _c1 = big"2.03151948716303179099975123412562394835154547922405660258005174257367574969325e-03", _r1_8 = big"1.25e-01", _c2 = big"4.813816112129879465452227004724945769887555505910179714114873631665659442239905e-02", _c3 = big"1.056171013856413085303784286740606393192160684530685464832102414812105213534149e-02", _c4 = big"1.11549721051048352143694989840016434652046083247843661853579661527868677827174e-04", _c5 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:ms0_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c4, _c5) = _math_constants(Val(:ms0_x), _R)
    (; a0, b, c, kappa) = _q
    _q1 = 1 + kappa
    _q2 = kappa^2
    _q3 = _c4 * b
    _q4 = kappa + c
    _q5 = _c5 * (1 - a0)
    return MathMGGA{:ms0_x, _T, _P}((; _q..., _q1, _q2, _q3, _q4, _q5), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:ms0_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3, _r1_8) = _math_constants(Val(:ms0_x), _R)
    (; _q1, _q2, _q3, _q4, _q5, kappa) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _tau_s = _s.tau
    _v1 = _c1 * (_sigma_s * _math_rpow(_n_s, Val(-8), Val(3)))
    F1 = _q1 - fast_div(_q2, kappa + _v1)
    f = _math_through(
        @inline(
            function (_u2)
                local f = fast_div((1 - _c2 * _u2^2)^3, 1 + _c3 * _u2^3 + _q3 * _math_ipow(_u2, Val(6)))
                return f
            end
        ), (_tau_s - _r1_8 * fast_div(_sigma_s, _n_s)) * _math_rpow(_n_s, Val(-5), Val(3))
    )
    F0 = _q1 - fast_div(_q2, _q4 + _v1)
    F = F1 + f * (F0 - F1)
    return (; energy = _q5 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathMGGA{:ms0_x}) = _ChannelSum()
kind(::MathMGGA{:ms0_x}) = :exchange

@inline function _math_exchange_terms(_f::MathMGGA{:ms0_x, _T, _P}) where {_T, _P}
    (; a0) = _f.params
    return (AttenuatedExchange{:erf, _T}(a0, 0, 0),)
end
