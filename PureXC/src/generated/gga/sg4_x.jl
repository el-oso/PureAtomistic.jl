# Written by gen/convert.jl from math/gga/sg4_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:sg4_x}) = Val(:sg4_x)
_math_external(::Val{:sg4_x}) = ()
_math_defaults(::Val{:sg4_x}, ::Type{Float64}) = (; kappa_total = 0.804, mu1 = 0.042, mu_total = 0.26, nu = -0.195)
_math_defaults(::Val{:sg4_x}, ::Type{Float32}) = (; kappa_total = 0.804f0, mu1 = 0.042f0, mu_total = 0.26f0, nu = -0.195f0)
_math_defaults(::Val{:sg4_x}, ::Type{BigFloat}) = (; kappa_total = big"0.804", mu1 = big"0.042", mu_total = big"0.26", nu = big"-0.195")
_math_constants(::Val{:sg4_x}, ::Type{Float64}) = (; _c1 = -0.9305257363491001, _c2 = 0.016455307846020558)
_math_constants(::Val{:sg4_x}, ::Type{Float32}) = (; _c1 = -0.9305257f0, _c2 = 0.016455308f0)
_math_constants(::Val{:sg4_x}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c2 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02")

@inline function _math_construct(::Val{:sg4_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2) = _math_constants(Val(:sg4_x), _R)
    (; kappa_total, mu1, mu_total, nu) = _q
    _k2_p = (-(mu_total - mu1)^2) / nu
    _k1_p = kappa_total - _k2_p
    _q2 = 1 + _k1_p + _k2_p
    _q1 = _c2 * mu1 / _k1_p
    _q5 = _c2 * (mu_total - mu1) / _k2_p
    return MathGGA{:sg4_x, _T, _P}((; _q..., _k2_p, _k1_p, _q2, _q1, _q5), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:sg4_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:sg4_x), _R)
    (; _k1_p, _k2_p, _q1, _q2, _q5) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _w_ = _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    F = _math_through(
        @inline(
            function (_u1)
                local w = _q1 * _u1
                local F = _q2 - fast_div(_k1_p, _math_poly(w, (1, 1, 1, 1, 1))) - fast_div(_k2_p, 1 + _q5 * _u1)
                return F
            end
        ), _w_
    )
    return (; energy = _c1 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathGGA{:sg4_x}) = _ChannelSum()
kind(::MathGGA{:sg4_x}) = :exchange
