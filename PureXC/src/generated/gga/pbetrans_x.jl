# Written by gen/convert.jl from math/gga/pbetrans_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pbetrans_x}) = Val(:pbetrans_x)
_math_external(::Val{:pbetrans_x}) = ()
_math_defaults(::Val{:pbetrans_x}, ::Type{Float64}) = (; b = 3.0, kappa_large = 0.814, kappa_small = 1.227, mu = 0.219)
_math_defaults(::Val{:pbetrans_x}, ::Type{Float32}) = (; b = 3.0f0, kappa_large = 0.814f0, kappa_small = 1.227f0, mu = 0.219f0)
_math_defaults(::Val{:pbetrans_x}, ::Type{BigFloat}) = (; b = big"3.0", kappa_large = big"0.814", kappa_small = big"1.227", mu = big"0.219")
_math_constants(::Val{:pbetrans_x}, ::Type{Float64}) = (; _c1 = 0.1282782438530422, _c2 = 1.0e-5, _c3 = -6.187335452560272, _c4 = -0.9305257363491001, a = 6.187335452560272, _c6 = 0.016455307846020558)
_math_constants(::Val{:pbetrans_x}, ::Type{Float32}) = (; _c1 = 0.12827824f0, _c2 = 1.0f-5, _c3 = -6.1873355f0, _c4 = -0.9305257f0, a = 6.1873355f0, _c6 = 0.016455308f0)
_math_constants(::Val{:pbetrans_x}, ::Type{BigFloat}) = (; _c1 = big"1.282782438530421943003109254455883701295729654143265303235955781047127363146449e-01", _c2 = big"1e-5", _c3 = big"-6.187335452560271861937890414444773915908031260297402677407598306452263258388353e+00", _c4 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", a = big"6.187335452560271861937890414444773915908031260297402677407598306452263258388353e+00", _c6 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02")

@inline function _math_construct(::Val{:pbetrans_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c6, a) = _math_constants(Val(:pbetrans_x), _R)
    (; b, mu) = _q
    _q1 = 1 / (1 + exp(a * b))
    _q2 = _c6 * mu
    return MathGGA{:pbetrans_x, _T, _P}((; _q..., _q1, _q2), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:pbetrans_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3, _c4) = _math_constants(Val(:pbetrans_x), _R)
    (; _q1, _q2, b, kappa_large, kappa_small) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _c1 * fast_sqrt(_u1)
                local g = _math_select(_math_lt(_v2, _c2), _q1, fast_inv(1 + _math_exp(_c3 * (-b + _math_max(_v2, _c2)))))
                local kappa = kappa_small * (1 - g) + kappa_large * g
                return kappa * (1 - fast_div(kappa, kappa + _q2 * _u1))
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    F = 1 + _v3
    return (; energy = _c4 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathGGA{:pbetrans_x}) = _ChannelSum()
kind(::MathGGA{:pbetrans_x}) = :exchange
