# Written by gen/convert.jl from math/gga/bayesian_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:bayesian_x}) = Val(:bayesian_x)
_math_external(::Val{:bayesian_x}) = ()
_math_defaults(::Val{:bayesian_x}, ::Type{Float64}) = (; theta = (1.0008, 0.1926, 1.8962))
_math_defaults(::Val{:bayesian_x}, ::Type{Float32}) = (; theta = (1.0008f0, 0.1926f0, 1.8962f0))
_math_defaults(::Val{:bayesian_x}, ::Type{BigFloat}) = (; theta = (big"1.0008", big"0.1926", big"1.8962"))
_math_constants(::Val{:bayesian_x}, ::Type{Float64}) = (; _c1 = 0.016455307846020558, _c2 = 0.1282782438530422, _c3 = -0.9305257363491001)
_math_constants(::Val{:bayesian_x}, ::Type{Float32}) = (; _c1 = 0.016455308f0, _c2 = 0.12827824f0, _c3 = -0.9305257f0)
_math_constants(::Val{:bayesian_x}, ::Type{BigFloat}) = (; _c1 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c2 = big"1.282782438530421943003109254455883701295729654143265303235955781047127363146449e-01", _c3 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:bayesian_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathGGA{:bayesian_x, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:bayesian_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3) = _math_constants(Val(:bayesian_x), _R)
    (; theta) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    F = _math_through(
        @inline(
            function (_u1)
                local F = _math_poly(_c1 * fast_div(_u1, (1 + _c2 * fast_sqrt(_u1))^2), theta)
                return F
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    return (; energy = _c3 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathGGA{:bayesian_x}) = _ChannelSum()
kind(::MathGGA{:bayesian_x}) = :exchange
