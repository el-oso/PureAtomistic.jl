# Written by gen/convert.jl from math/gga/ecmv92_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:ecmv92_x}) = Val(:ecmv92_x)
_math_external(::Val{:ecmv92_x}) = ()
_math_defaults(::Val{:ecmv92_x}, ::Type{Float64}) = (; a1 = 27.8428, a2 = 11.7683, b1 = 27.5026, b2 = 5.7728)
_math_defaults(::Val{:ecmv92_x}, ::Type{Float32}) = (; a1 = 27.8428f0, a2 = 11.7683f0, b1 = 27.5026f0, b2 = 5.7728f0)
_math_defaults(::Val{:ecmv92_x}, ::Type{BigFloat}) = (; a1 = big"27.8428", a2 = big"11.7683", b1 = big"27.5026", b2 = big"5.7728")
_math_constants(::Val{:ecmv92_x}, ::Type{Float64}) = (; _c1 = -0.9305257363491001, _c2 = 0.016455307846020558, _c3 = 0.00027077715630730573)
_math_constants(::Val{:ecmv92_x}, ::Type{Float32}) = (; _c1 = -0.9305257f0, _c2 = 0.016455308f0, _c3 = 0.00027077715f0)
_math_constants(::Val{:ecmv92_x}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c2 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c3 = big"2.707771563073057199316877690157781995561749972074476089189616417811933436259943e-04")

@inline function _math_construct(::Val{:ecmv92_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2, _c3) = _math_constants(Val(:ecmv92_x), _R)
    (; a1, a2, b1, b2) = _q
    _q1 = _c2 * a1
    _q2 = _c3 * a2
    _q3 = _c2 * b1
    _q4 = _c3 * b2
    return MathGGA{:ecmv92_x, _T, _P}((; _q..., _q1, _q2, _q3, _q4), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:ecmv92_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:ecmv92_x), _R)
    (; _q1, _q2, _q3, _q4) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    F = _math_through(
        @inline(
            function (_u1)
                local _v2 = _u1^2
                local F = fast_div(1 + _q1 * _u1 + _q2 * _v2, 1 + _q3 * _u1 + _q4 * _v2)
                return F
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    return (; energy = _c1 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathGGA{:ecmv92_x}) = _ChannelSum()
kind(::MathGGA{:ecmv92_x}) = :exchange
