# Written by gen/convert.jl from math/gga/bpccac_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:bpccac_x}) = Val(:bpccac_x)
_math_external(::Val{:bpccac_x}) = ()
_math_defaults(::Val{:bpccac_x}, ::Type{Float64}) = (; a = 1.0, x0 = 19.0)
_math_defaults(::Val{:bpccac_x}, ::Type{Float32}) = (; a = 1.0f0, x0 = 19.0f0)
_math_defaults(::Val{:bpccac_x}, ::Type{BigFloat}) = (; a = big"1.0", x0 = big"19.0")
_math_constants(::Val{:bpccac_x}, ::Type{Float64}) = (; _c1 = 1.0e-5, _c2 = 0.016455307846020558, _c3 = -0.9305257363491001)
_math_constants(::Val{:bpccac_x}, ::Type{Float32}) = (; _c1 = 1.0f-5, _c2 = 0.016455308f0, _c3 = -0.9305257f0)
_math_constants(::Val{:bpccac_x}, ::Type{BigFloat}) = (; _c1 = big"1e-5", _c2 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c3 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:bpccac_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; a, x0) = _q
    _q2 = -a
    _q1 = 1 / (1 + exp(a * x0))
    return MathGGA{:bpccac_x, _T, _P}((; _q..., _q2, _q1), (; pbe_tca_x = _math_build(Val(:pbe_tca_x), _P, _P), pw91_x = _math_build(Val(:pw91_x), _P, _P)), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:bpccac_x}, _s::MathChannel)
    _c = _f.components
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3) = _math_constants(Val(:bpccac_x), _R)
    (; _q1, _q2, x0) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v4 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_sqrt(_u1)
                local w = _math_select(_math_lt(_v2, _c1), _q1, fast_inv(1 + _math_exp(_q2 * (-x0 + _math_max(_v2, _c1)))))
                local _v3 = _c2 * _u1
                return (1 - w) * _component_value(_c.pbe_tca_x, _v3) + w * _component_value(_c.pw91_x, _v3)
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    return (; energy = _c3 * (_math_rpow(_n_s, Val(4), Val(3)) * _v4))
end

_math_shape(::MathGGA{:bpccac_x}) = _ChannelSum()
kind(::MathGGA{:bpccac_x}) = :exchange
