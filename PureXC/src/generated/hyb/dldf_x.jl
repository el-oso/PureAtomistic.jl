# Written by gen/convert.jl from math/hyb/dldf_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:dldf_x}) = Val(:dldf_x)
_math_external(::Val{:dldf_x}) = ()
_math_defaults(::Val{:dldf_x}, ::Type{Float64}) = (; ax = 0.6144129, kappa = 4.8827323, mu = 0.3511128, aw = (1.0, -0.1637571, -0.1880028, -0.4490609, -0.0082359))
_math_defaults(::Val{:dldf_x}, ::Type{Float32}) = (; ax = 0.6144129f0, kappa = 4.8827324f0, mu = 0.3511128f0, aw = (1.0f0, -0.1637571f0, -0.1880028f0, -0.4490609f0, -0.0082359f0))
_math_defaults(::Val{:dldf_x}, ::Type{BigFloat}) = (; ax = big"0.6144129", kappa = big"4.8827323", mu = big"0.3511128", aw = (big"1.0", big"-0.1637571", big"-0.1880028", big"-0.4490609", big"-0.0082359"))
_math_constants(::Val{:dldf_x}, ::Type{Float64}) = (; _c1 = 0.21940410461360743, _r1_8 = 0.125, _c2 = 0.02742551307670093, _c3 = 0.016455307846020558, _c4 = -0.9305257363491001)
_math_constants(::Val{:dldf_x}, ::Type{Float32}) = (; _c1 = 0.2194041f0, _r1_8 = 0.125f0, _c2 = 0.027425513f0, _c3 = 0.016455308f0, _c4 = -0.9305257f0)
_math_constants(::Val{:dldf_x}, ::Type{BigFloat}) = (; _c1 = big"2.194041046136074334279731332855673864219669117561981130786455881979569809668721e-01", _r1_8 = big"1.25e-01", _c2 = big"2.742551307670092917849664166069592330274586396952476413483069852474462262085901e-02", _c3 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c4 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:dldf_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c3, _c4) = _math_constants(Val(:dldf_x), _R)
    (; ax, mu) = _q
    _q1 = _c3 * mu
    _q2 = _c4 * (1 - ax)
    return MathMGGA{:dldf_x, _T, _P}((; _q..., _q1, _q2), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:dldf_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _r1_8) = _math_constants(Val(:dldf_x), _R)
    (; _q1, _q2, aw, kappa) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _tau_s = _s.tau
    _v1 = _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    Fgrad = 1 + kappa * (1 - fast_div(kappa, kappa + _q1 * _v1))
    r = _c1 * ((_tau_s - _r1_8 * fast_div(_sigma_s, _n_s)) * _math_rpow(_n_s, Val(-5), Val(3))) + _c2 * _v1
    _v3 = _math_through(
        @inline(
            function (_u2)
                local w = fast_div(1 - _u2, 1 + _u2)
                return _math_poly(w, aw)
            end
        ), r
    )
    return (; energy = _q2 * (_math_rpow(_n_s, Val(4), Val(3)) * (Fgrad * _v3)))
end

_math_shape(::MathMGGA{:dldf_x}) = _ChannelSum()
kind(::MathMGGA{:dldf_x}) = :exchange

@inline function _math_exchange_terms(_f::MathMGGA{:dldf_x, _T, _P}) where {_T, _P}
    (; ax) = _f.params
    return (AttenuatedExchange{:erf, _T}(ax, 0, 0),)
end
