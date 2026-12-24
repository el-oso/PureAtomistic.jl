# Written by gen/convert.jl from math/mgga/msrpbel_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:msrpbel_x}) = Val(:msrpbel_x)
_math_external(::Val{:msrpbel_x}) = ()
_math_defaults(::Val{:msrpbel_x}, ::Type{Float64}) = (; b = 1.0, c = 0.0767086, eta = 0.0, kappa = 0.804)
_math_defaults(::Val{:msrpbel_x}, ::Type{Float32}) = (; b = 1.0f0, c = 0.0767086f0, eta = 0.0f0, kappa = 0.804f0)
_math_defaults(::Val{:msrpbel_x}, ::Type{BigFloat}) = (; b = big"1.0", c = big"0.0767086", eta = big"0.0", kappa = big"0.804")
_math_file(::Val{:rmsrpbel_x}) = Val(:msrpbel_x)
_math_external(::Val{:rmsrpbel_x}) = ()
_math_defaults(::Val{:rmsrpbel_x}, ::Type{Float64}) = (; b = 1.0, c = 0.0767086, eta = 0.001, kappa = 0.804)
_math_defaults(::Val{:rmsrpbel_x}, ::Type{Float32}) = (; b = 1.0f0, c = 0.0767086f0, eta = 0.001f0, kappa = 0.804f0)
_math_defaults(::Val{:rmsrpbel_x}, ::Type{BigFloat}) = (; b = big"1.0", c = big"0.0767086", eta = big"0.001", kappa = big"0.804")
_math_constants(::Val{:msrpbel_x}, ::Type{Float64}) = (; _r1_8 = 0.125, _c1 = 0.048138161121298796, _c2 = 0.01056171013856413, _c3 = 0.002031519487163032, _c4 = -0.9305257363491001, _c5 = -0.002031519487163032, _c6 = 0.0822765392301028, _c7 = 0.00011154972105104835)
_math_constants(::Val{:msrpbel_x}, ::Type{Float32}) = (; _r1_8 = 0.125f0, _c1 = 0.04813816f0, _c2 = 0.01056171f0, _c3 = 0.0020315195f0, _c4 = -0.9305257f0, _c5 = -0.0020315195f0, _c6 = 0.08227654f0, _c7 = 0.00011154972f0)
_math_constants(::Val{:msrpbel_x}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01", _c1 = big"4.813816112129879465452227004724945769887555505910179714114873631665659442239905e-02", _c2 = big"1.056171013856413085303784286740606393192160684530685464832102414812105213534149e-02", _c3 = big"2.03151948716303179099975123412562394835154547922405660258005174257367574969325e-03", _c4 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c5 = big"-2.03151948716303179099975123412562394835154547922405660258005174257367574969325e-03", _c6 = big"8.227653923010278753548992498208776990823759190857429240449209557423386786257676e-02", _c7 = big"1.11549721051048352143694989840016434652046083247843661853579661527868677827174e-04")

@inline function _math_construct(::Val{:msrpbel_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c5, _c6, _c7) = _math_constants(Val(:msrpbel_x), _R)
    (; b, eta, kappa) = _q
    _q1 = _c5 / kappa
    _q2 = _c6 * eta / 3
    _q3 = _c7 * b
    _q4 = (-1) / kappa
    return MathMGGA{:msrpbel_x, _T, _P}((; _q..., _q1, _q2, _q3, _q4), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:msrpbel_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3, _c4, _r1_8) = _math_constants(Val(:msrpbel_x), _R)
    (; _q1, _q2, _q3, _q4, c, kappa) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _tau_s = _s.tau
    _u1_ = _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    F1 = 1 + kappa * (1 - _math_exp(_q1 * _u1_))
    _ar_ = fast_div((_tau_s - _r1_8 * fast_div(_sigma_s, _n_s)) * _math_rpow(_n_s, Val(-5), Val(3)), 1 + _q2 * _u1_)
    f = _math_through(
        @inline(
            function (_u1)
                local f = fast_div((1 - _c1 * _u1^2)^3, 1 + _c2 * _u1^3 + _q3 * _math_ipow(_u1, Val(6)))
                return f
            end
        ), _ar_
    )
    u1 = _c3 * _u1_
    u0 = c + u1
    F0 = 1 + kappa * (1 - _math_exp(_q4 * u0))
    F = F1 + f * (F0 - F1)
    return (; energy = _c4 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathMGGA{:msrpbel_x}) = _ChannelSum()
kind(::MathMGGA{:msrpbel_x}) = :exchange
