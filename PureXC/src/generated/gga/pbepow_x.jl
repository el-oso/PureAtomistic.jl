# Written by gen/convert.jl from math/gga/pbepow_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pbepow_x}) = Val(:pbepow_x)
_math_density(::Val{:pbepow_x}) = 1.0e-12
_math_external(::Val{:pbepow_x}) = ()
_math_defaults(::Val{:pbepow_x}, ::Type{Float64}) = (; kappa = 0.804, mu = 0.2195149727645171)
_math_defaults(::Val{:pbepow_x}, ::Type{Float32}) = (; kappa = 0.804f0, mu = 0.21951497f0)
_math_defaults(::Val{:pbepow_x}, ::Type{BigFloat}) = (; kappa = big"0.804", mu = big"0.2195149727645171")
_math_constants(::Val{:pbepow_x}, ::Type{Float64}) = (; _c1 = 0.1282782438530422, _r1_100 = 0.01, _c2 = -0.9305257363491001, _c3 = 1.6455307846020557, _c4 = 0.016455307846020558)
_math_constants(::Val{:pbepow_x}, ::Type{Float32}) = (; _c1 = 0.12827824f0, _r1_100 = 0.01f0, _c2 = -0.9305257f0, _c3 = 1.6455308f0, _c4 = 0.016455308f0)
_math_constants(::Val{:pbepow_x}, ::Type{BigFloat}) = (; _c1 = big"1.282782438530421943003109254455883701295729654143265303235955781047127363146449e-01", _r1_100 = big"9.999999999999999999999999999999999999999999999999999999999999999999999999999995e-03", _c2 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c3 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251531e+00", _c4 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02")

@inline function _math_construct(::Val{:pbepow_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c3, _c4) = _math_constants(Val(:pbepow_x), _R)
    (; kappa, mu) = _q
    _q2 = -kappa
    _q3 = 100 * mu
    _q1 = _c3 * mu
    _q4 = _q1^100
    _q5 = _c4 * mu
    return MathGGA{:pbepow_x, _T, _P}((; _q..., _q2, _q3, _q1, _q4, _q5), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:pbepow_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _r1_100) = _math_constants(Val(:pbepow_x), _R)
    (; _q1, _q2, _q3, _q4, _q5, kappa) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v4 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _c1 * fast_sqrt(_u1)
                local _y_ = fast_div(_u1, kappa + _q1 * _u1)
                local _v3 = -_math_expm1(100 * _math_log1p(fast_div(_q2, kappa + _q3 * _math_max(_v2, _r1_100)^2)))
                local rest = _math_select(_math_lt(_v2, _r1_100), 1 - _q4 * _math_ipow(_y_, Val(100)), _v3)
                return _u1 * rest
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    F = 1 + _q5 * _v4
    return (; energy = _c2 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathGGA{:pbepow_x}) = _ChannelSum()
kind(::MathGGA{:pbepow_x}) = :exchange
