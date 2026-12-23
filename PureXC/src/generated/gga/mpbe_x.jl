# Written by gen/convert.jl from math/gga/mpbe_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:mpbe_x}) = Val(:mpbe_x)
_math_external(::Val{:mpbe_x}) = ()
_math_defaults(::Val{:mpbe_x}, ::Type{Float64}) = (; a = 0.157, c1 = 0.21951, c2 = -0.015)
_math_defaults(::Val{:mpbe_x}, ::Type{Float32}) = (; a = 0.157f0, c1 = 0.21951f0, c2 = -0.015f0)
_math_defaults(::Val{:mpbe_x}, ::Type{BigFloat}) = (; a = big"0.157", c1 = big"0.21951", c2 = big"-0.015")
_math_constants(::Val{:mpbe_x}, ::Type{Float64}) = (; _c1 = -0.9305257363491001, _c2 = 0.016455307846020558, _c3 = 0.00027077715630730573)
_math_constants(::Val{:mpbe_x}, ::Type{Float32}) = (; _c1 = -0.9305257f0, _c2 = 0.016455308f0, _c3 = 0.00027077715f0)
_math_constants(::Val{:mpbe_x}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c2 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c3 = big"2.707771563073057199316877690157781995561749972074476089189616417811933436259943e-04")

@inline function _math_construct(::Val{:mpbe_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2, _c3) = _math_constants(Val(:mpbe_x), _R)
    (; a, c1, c2) = _q
    _q1 = _c2 * a
    _q2 = _c2 * c1
    _q3 = _c3 * c2
    return MathGGA{:mpbe_x, _T, _P}((; _q..., _q1, _q2, _q3), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:mpbe_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:mpbe_x), _R)
    (; _q1, _q2, _q3) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    F = _math_through(
        @inline(
            function (_u1)
                local _v_ = fast_div(_u1, 1 + _q1 * _u1)
                local F = 1 + _q2 * _v_ + _q3 * _v_^2
                return F
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    return (; energy = _c1 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathGGA{:mpbe_x}) = _ChannelSum()
kind(::MathGGA{:mpbe_x}) = :exchange
