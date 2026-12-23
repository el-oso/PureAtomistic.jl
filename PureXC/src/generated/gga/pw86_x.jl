# Written by gen/convert.jl from math/gga/pw86_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pw86_x}) = Val(:pw86_x)
_math_external(::Val{:pw86_x}) = ()
_math_defaults(::Val{:pw86_x}, ::Type{Float64}) = (; a = 1.296, b = 14.0, c = 0.2)
_math_defaults(::Val{:pw86_x}, ::Type{Float32}) = (; a = 1.296f0, b = 14.0f0, c = 0.2f0)
_math_defaults(::Val{:pw86_x}, ::Type{BigFloat}) = (; a = big"1.296", b = big"14.0", c = big"0.2")
_math_file(::Val{:rpw86_x}) = Val(:pw86_x)
_math_external(::Val{:rpw86_x}) = ()
_math_defaults(::Val{:rpw86_x}, ::Type{Float64}) = (; a = 1.851, b = 17.33, c = 0.163)
_math_defaults(::Val{:rpw86_x}, ::Type{Float32}) = (; a = 1.851f0, b = 17.33f0, c = 0.163f0)
_math_defaults(::Val{:rpw86_x}, ::Type{BigFloat}) = (; a = big"1.851000000000000000000000000000000000000000000000000000000000000000000000000004e+00", b = big"17.33", c = big"0.163")
_math_constants(::Val{:pw86_x}, ::Type{Float64}) = (; _c1 = -0.9305257363491001, _c2 = 0.016455307846020558, _c3 = 0.00027077715630730573, _c4 = 4.455721464706743e-6)
_math_constants(::Val{:pw86_x}, ::Type{Float32}) = (; _c1 = -0.9305257f0, _c2 = 0.016455308f0, _c3 = 0.00027077715f0, _c4 = 4.4557214f-6)
_math_constants(::Val{:pw86_x}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c2 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c3 = big"2.707771563073057199316877690157781995561749972074476089189616417811933436259943e-04", _c4 = big"4.455721464706742703625339959686933221279427887863829304760432062488568869597198e-06")

@inline function _math_construct(::Val{:pw86_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2, _c3, _c4) = _math_constants(Val(:pw86_x), _R)
    (; a, b, c) = _q
    _q1 = _c2 * a
    _q2 = _c3 * b
    _q3 = _c4 * c
    return MathGGA{:pw86_x, _T, _P}((; _q..., _q1, _q2, _q3), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:pw86_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:pw86_x), _R)
    (; _q1, _q2, _q3) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v2 = _math_through(@inline((_u1) -> _math_rpow(1 + _q1 * _u1 + _q2 * _u1^2 + _q3 * _u1^3, Val(1), Val(15))), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3)))
    return (; energy = _c1 * (_math_rpow(_n_s, Val(4), Val(3)) * _v2))
end

@inline function _math_value(_f::MathGGA{:pw86_x}, _s2)
    (; a, b, c) = _f.params
    _v2 = _math_through(@inline((_u1) -> _math_rpow(1 + a * _u1 + b * _u1^2 + c * _u1^3, Val(1), Val(15))), _s2)
    return _v2
end

_math_shape(::MathGGA{:pw86_x}) = _ChannelSum()
kind(::MathGGA{:pw86_x}) = :exchange
