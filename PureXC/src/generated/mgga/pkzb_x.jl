# Written by gen/convert.jl from math/mgga/pkzb_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pkzb_x}) = Val(:pkzb_x)
_math_external(::Val{:pkzb_x}) = ()
_math_defaults(::Val{:pkzb_x}, ::Type{Float64}) = (; D = 0.113, kappa = 0.804)
_math_defaults(::Val{:pkzb_x}, ::Type{Float32}) = (; D = 0.113f0, kappa = 0.804f0)
_math_defaults(::Val{:pkzb_x}, ::Type{BigFloat}) = (; D = big"0.113", kappa = big"0.804")
_math_constants(::Val{:pkzb_x}, ::Type{Float64}) = (; _r9_20 = 0.45, _c1 = 0.21940410461360743, _r1_8 = 0.125, _c2 = 0.010970205230680371, _c3 = 0.002031519487163032, _r146_2025 = 0.07209876543209877, _c4 = 0.0029660184512580266, _c5 = -0.9305257363491001, _c6 = 0.00027077715630730573, _r100_6561 = 0.015241579027587259)
_math_constants(::Val{:pkzb_x}, ::Type{Float32}) = (; _r9_20 = 0.45f0, _c1 = 0.2194041f0, _r1_8 = 0.125f0, _c2 = 0.010970205f0, _c3 = 0.0020315195f0, _r146_2025 = 0.07209876f0, _c4 = 0.0029660184f0, _c5 = -0.9305257f0, _c6 = 0.00027077715f0, _r100_6561 = 0.015241579f0)
_math_constants(::Val{:pkzb_x}, ::Type{BigFloat}) = (; _r9_20 = big"4.499999999999999999999999999999999999999999999999999999999999999999999999999983e-01", _c1 = big"2.194041046136074334279731332855673864219669117561981130786455881979569809668721e-01", _r1_8 = big"1.25e-01", _c2 = big"1.097020523068037167139865666427836932109834558780990565393227940989784904834363e-02", _c3 = big"2.03151948716303179099975123412562394835154547922405660258005174257367574969325e-03", _r146_2025 = big"7.209876543209876543209876543209876543209876543209876543209876543209876543209845e-02", _c4 = big"2.96601845125802641485963680182341096459325639966712263976687554415756659455215e-03", _c5 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c6 = big"2.707771563073057199316877690157781995561749972074476089189616417811933436259943e-04", _r100_6561 = big"1.524157902758725803993293705227861606462429507696997408931565310166133211400698e-02")

@inline function _math_construct(::Val{:pkzb_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c6, _r100_6561) = _math_constants(Val(:pkzb_x), _R)
    (; D, kappa) = _q
    _q2 = 1 + kappa
    _q1 = _c6 * (D + _r100_6561 / kappa)
    _q3 = 1 / kappa
    return MathMGGA{:pkzb_x, _T, _P}((; _q..., _q2, _q1, _q3), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:pkzb_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3, _c4, _c5, _r146_2025, _r1_8, _r9_20) = _math_constants(Val(:pkzb_x), _R)
    (; _q1, _q2, _q3, kappa) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _tau_s = _s.tau
    _p_ = _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    q = _r9_20 * (-1 + _c1 * ((_tau_s - _r1_8 * fast_div(_sigma_s, _n_s)) * _math_rpow(_n_s, Val(-5), Val(3)))) + _c2 * _p_
    x = _c3 * _p_ + _r146_2025 * q^2 - _c4 * (q * _p_) + _q1 * _p_^2
    return (; energy = _c5 * (_math_rpow(_n_s, Val(4), Val(3)) * (_q2 - fast_div(kappa, 1 + _q3 * x))))
end

_math_shape(::MathMGGA{:pkzb_x}) = _ChannelSum()
kind(::MathMGGA{:pkzb_x}) = :exchange
