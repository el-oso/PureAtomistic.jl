# Written by gen/convert.jl from math/gga/q2d_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:q2d_x}) = Val(:q2d_x)
_math_external(::Val{:q2d_x}) = ()
_math_defaults(::Val{:q2d_x}, ::Type{Float64}) = (; c = 100.0, d = 0.5217)
_math_defaults(::Val{:q2d_x}, ::Type{Float32}) = (; c = 100.0f0, d = 0.5217f0)
_math_defaults(::Val{:q2d_x}, ::Type{BigFloat}) = (; c = big"100.0", d = big"0.5217")
_math_constants(::Val{:q2d_x}, ::Type{Float64}) = (; _c1 = 0.016455307846020558, _c2 = 0.00027077715630730573, _c3 = 4.455721464706743e-6, _c4 = -0.9305257363491001, _c5 = 0.0007560238915476718)
_math_constants(::Val{:q2d_x}, ::Type{Float32}) = (; _c1 = 0.016455308f0, _c2 = 0.00027077715f0, _c3 = 4.4557214f-6, _c4 = -0.9305257f0, _c5 = 0.0007560239f0)
_math_constants(::Val{:q2d_x}, ::Type{BigFloat}) = (; _c1 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c2 = big"2.707771563073057199316877690157781995561749972074476089189616417811933436259943e-04", _c3 = big"4.455721464706742703625339959686933221279427887863829304760432062488568869597198e-06", _c4 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c5 = big"7.560238915476718449487590926175236284514918316024560659269582545947715498846113e-04")

@inline function _math_construct(::Val{:q2d_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c5) = _math_constants(Val(:q2d_x), _R)
    (; d) = _q
    _q1 = _c5 * d
    return MathGGA{:q2d_x, _T, _P}((; _q..., _q1), (; pbe_sol_x = _math_build(Val(:pbe_sol_x), _P, _P)), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:q2d_x}, _s::MathChannel)
    _c = _f.components
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3, _c4) = _math_constants(Val(:q2d_x), _R)
    (; _q1, c) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    F = _math_through(
        @inline(
            function (_u1)
                local _v2 = _c1 * _u1
                local _v3 = _component_value(_c.pbe_sol_x, _v2) * (c - _c2 * _u1^2) + _q1 * (_math_rpow(_u1, Val(7), Val(4)) * (1 + _v2))
                local F = fast_div(_v3, c + _c3 * _u1^3)
                return F
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    return (; energy = _c4 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathGGA{:q2d_x}) = _ChannelSum()
kind(::MathGGA{:q2d_x}) = :exchange
