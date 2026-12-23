# Written by gen/convert.jl from math/gga/pbeint_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pbeint_x}) = Val(:pbeint_x)
_math_density(::Val{:pbeint_x}) = 1.0e-12
_math_external(::Val{:pbeint_x}) = ()
_math_defaults(::Val{:pbeint_x}, ::Type{Float64}) = (; a = 0.197, kappa = 0.804, mu_large = 0.2195149727645171, mu_small = 0.12345679012345678)
_math_defaults(::Val{:pbeint_x}, ::Type{Float32}) = (; a = 0.197f0, kappa = 0.804f0, mu_large = 0.21951497f0, mu_small = 0.12345679f0)
_math_defaults(::Val{:pbeint_x}, ::Type{BigFloat}) = (; a = big"0.197", kappa = big"0.804", mu_large = big"0.2195149727645171", mu_small = big"1.234567901234567901234567901234567901234567901234567901234567901234567901234566e-01")
_math_constants(::Val{:pbeint_x}, ::Type{Float64}) = (; _c1 = 0.016455307846020558, _c2 = -0.9305257363491001)
_math_constants(::Val{:pbeint_x}, ::Type{Float32}) = (; _c1 = 0.016455308f0, _c2 = -0.9305257f0)
_math_constants(::Val{:pbeint_x}, ::Type{BigFloat}) = (; _c1 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c2 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:pbeint_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1) = _math_constants(Val(:pbeint_x), _R)
    (; a, mu_large, mu_small) = _q
    _q1 = _c1 * ((mu_large - mu_small) * a)
    _q2 = _c1 * a
    return MathGGA{:pbeint_x, _T, _P}((; _q..., _q1, _q2), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:pbeint_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2) = _math_constants(Val(:pbeint_x), _R)
    (; _q1, _q2, kappa, mu_small) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v2 = _math_through(
        @inline(
            function (_u1)
                local mu = mu_small + _q1 * fast_div(_u1, 1 + _q2 * _u1)
                return fast_inv(kappa + _c1 * (mu * _u1))
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    F = 1 + kappa * (1 - kappa * _v2)
    return (; energy = _c2 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathGGA{:pbeint_x}) = _ChannelSum()
kind(::MathGGA{:pbeint_x}) = :exchange
