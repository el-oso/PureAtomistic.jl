# Written by gen/convert.jl from math/gga/lv_rpw86_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lv_rpw86_x}) = Val(:lv_rpw86_x)
_math_external(::Val{:lv_rpw86_x}) = ()
_math_defaults(::Val{:lv_rpw86_x}, ::Type{Float64}) = (; Z = 0.8491, a = 0.02178, b = 1.15)
_math_defaults(::Val{:lv_rpw86_x}, ::Type{Float32}) = (; Z = 0.8491f0, a = 0.02178f0, b = 1.15f0)
_math_defaults(::Val{:lv_rpw86_x}, ::Type{BigFloat}) = (; Z = big"0.8491", a = big"0.02178", b = big"1.15")
_math_constants(::Val{:lv_rpw86_x}, ::Type{Float64}) = (; _c1 = 0.016455307846020558, _c2 = -0.9305257363491001, _c3 = 4.455721464706743e-6)
_math_constants(::Val{:lv_rpw86_x}, ::Type{Float32}) = (; _c1 = 0.016455308f0, _c2 = -0.9305257f0, _c3 = 4.4557214f-6)
_math_constants(::Val{:lv_rpw86_x}, ::Type{BigFloat}) = (; _c1 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c2 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c3 = big"4.455721464706742703625339959686933221279427887863829304760432062488568869597198e-06")

@inline function _math_construct(::Val{:lv_rpw86_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1, _c3) = _math_constants(Val(:lv_rpw86_x), _R)
    (; Z, a) = _q
    _q2 = _c1 * (Z / 9)
    _q1 = _c3 * a
    return MathGGA{:lv_rpw86_x, _T, _P}((; _q..., _q2, _q1), (; rpw86_x = _math_build(Val(:rpw86_x), _P, _P)), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:lv_rpw86_x}, _s::MathChannel)
    _c = _f.components
    _R = _math_type(_s.n)
    (; _c1, _c2) = _math_constants(Val(:lv_rpw86_x), _R)
    (; _q1, _q2, b) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v5 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _u1^3
                local _v3 = _q1 * _v2
                local _v4 = fast_div(1 + _q2 * _u1, 1 + _v3) + _q1 * fast_div(_v2 * _component_value(_c.rpw86_x, _c1 * _u1), b + _v3)
                return _v4
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    return (; energy = _c2 * (_math_rpow(_n_s, Val(4), Val(3)) * _v5))
end

_math_shape(::MathGGA{:lv_rpw86_x}) = _ChannelSum()
kind(::MathGGA{:lv_rpw86_x}) = :exchange
