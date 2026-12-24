# Written by gen/convert.jl from math/gga/rge2_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:rge2_x}) = Val(:rge2_x)
_math_external(::Val{:rge2_x}) = ()
_math_defaults(::Val{:rge2_x}, ::Type{Float64}) = (; kappa = 0.804, mu = 0.12345679012345678)
_math_defaults(::Val{:rge2_x}, ::Type{Float32}) = (; kappa = 0.804f0, mu = 0.12345679f0)
_math_defaults(::Val{:rge2_x}, ::Type{BigFloat}) = (; kappa = big"0.804", mu = big"1.234567901234567901234567901234567901234567901234567901234567901234567901234566e-01")
_math_constants(::Val{:rge2_x}, ::Type{Float64}) = (; _c1 = -0.9305257363491001, _c2 = 0.016455307846020558)
_math_constants(::Val{:rge2_x}, ::Type{Float32}) = (; _c1 = -0.9305257f0, _c2 = 0.016455308f0)
_math_constants(::Val{:rge2_x}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c2 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02")

@inline function _math_construct(::Val{:rge2_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2) = _math_constants(Val(:rge2_x), _R)
    (; kappa, mu) = _q
    _q1 = _c2 * mu / kappa
    _q2 = _q1^3
    _q3 = _q1^2
    return MathGGA{:rge2_x, _T, _P}((; _q..., _q1, _q2, _q3), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:rge2_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:rge2_x), _R)
    (; _q1, _q2, _q3, kappa) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v_ = _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    F = _math_through(
        @inline(
            function (_u1)
                local v = _q1 * _u1
                local _v2 = _math_max(v, 1)
                local F = _math_select(_math_lt(v, 1), 1 + kappa * (v - _q2 * fast_div(_u1^3, 1 + v + _q3 * _u1^2)), 1 + kappa * (1 - fast_inv(1 + _v2 + _v2^2)))
                return F
            end
        ), _v_
    )
    return (; energy = _c1 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathGGA{:rge2_x}) = _ChannelSum()
kind(::MathGGA{:rge2_x}) = :exchange
