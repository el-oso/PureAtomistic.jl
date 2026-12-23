# Written by gen/convert.jl from math/gga/ev93_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:ev93_x}) = Val(:ev93_x)
_math_external(::Val{:ev93_x}) = ()
_math_defaults(::Val{:ev93_x}, ::Type{Float64}) = (; a = (1.0, 1.647127, 0.980118, 0.017399), b = (1.0, 1.523671, 0.367229, 0.011282))
_math_defaults(::Val{:ev93_x}, ::Type{Float32}) = (; a = (1.0f0, 1.647127f0, 0.980118f0, 0.017399f0), b = (1.0f0, 1.523671f0, 0.367229f0, 0.011282f0))
_math_defaults(::Val{:ev93_x}, ::Type{BigFloat}) = (; a = (big"1.0", big"1.647127", big"0.980118", big"0.017399"), b = (big"1.0", big"1.523671", big"0.367229", big"0.011282"))
_math_constants(::Val{:ev93_x}, ::Type{Float64}) = (; _c1 = 0.016455307846020558, _c2 = -0.9305257363491001)
_math_constants(::Val{:ev93_x}, ::Type{Float32}) = (; _c1 = 0.016455308f0, _c2 = -0.9305257f0)
_math_constants(::Val{:ev93_x}, ::Type{BigFloat}) = (; _c1 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c2 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:ev93_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathGGA{:ev93_x, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:ev93_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2) = _math_constants(Val(:ev93_x), _R)
    (; a, b) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    F = _math_through(
        @inline(
            function (_u1)
                local _v2 = _c1 * _u1
                local F = fast_div(_math_poly(_v2, a), _math_poly(_v2, b))
                return F
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    return (; energy = _c2 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathGGA{:ev93_x}) = _ChannelSum()
kind(::MathGGA{:ev93_x}) = :exchange
