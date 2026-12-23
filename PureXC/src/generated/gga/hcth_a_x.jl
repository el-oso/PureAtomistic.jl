# Written by gen/convert.jl from math/gga/hcth_a_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:hcth_a_x}) = Val(:hcth_a_x)
_math_external(::Val{:hcth_a_x}) = ()
_math_defaults(::Val{:hcth_a_x}, ::Type{Float64}) = (; beta = 0.0042, c0 = 1.09878, c1 = -2.51173, c2 = 0.0156233, gamma = 6.0)
_math_defaults(::Val{:hcth_a_x}, ::Type{Float32}) = (; beta = 0.0042f0, c0 = 1.09878f0, c1 = -2.51173f0, c2 = 0.0156233f0, gamma = 6.0f0)
_math_defaults(::Val{:hcth_a_x}, ::Type{BigFloat}) = (; beta = big"0.0042", c0 = big"1.09878", c1 = big"-2.51173", c2 = big"0.0156233", gamma = big"6.0")
_math_constants(::Val{:hcth_a_x}, ::Type{Float64}) = (; _c1 = -0.9305257363491001, Ax = 0.9305257363491001)
_math_constants(::Val{:hcth_a_x}, ::Type{Float32}) = (; _c1 = -0.9305257f0, Ax = 0.9305257f0)
_math_constants(::Val{:hcth_a_x}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", Ax = big"9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:hcth_a_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; Ax) = _math_constants(Val(:hcth_a_x), _R)
    (; beta, c1, c2, gamma) = _q
    _q2 = (c1 / Ax) * beta
    _q1 = gamma * beta
    _q3 = c2 / Ax
    return MathGGA{:hcth_a_x, _T, _P}((; _q..., _q2, _q1, _q3), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:hcth_a_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:hcth_a_x), _R)
    (; _q1, _q2, _q3, c0) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v2 = _math_through(
        @inline(
            function (_u1)
                local D = 1 + _q1 * (_u1 * _b88_h(_u1))
                return c0 - _q2 * fast_div(_u1, D) - _q3 * fast_div(_u1, D^2)
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    return (; energy = _c1 * (_math_rpow(_n_s, Val(4), Val(3)) * _v2))
end

_math_shape(::MathGGA{:hcth_a_x}) = _ChannelSum()
kind(::MathGGA{:hcth_a_x}) = :exchange
