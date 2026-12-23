# Written by gen/convert.jl from math/gga/ssb_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:ssb_x}) = Val(:ssb_x)
_math_external(::Val{:ssb_x}) = ()
_math_defaults(::Val{:ssb_x}, ::Type{Float64}) = (; A = 1.071769, B = 0.137574, C = 0.187883, D = 0.137574, E = 6.635315, F = 0.99501, delta = 0.1, u = -1.205643)
_math_defaults(::Val{:ssb_x}, ::Type{Float32}) = (; A = 1.071769f0, B = 0.137574f0, C = 0.187883f0, D = 0.137574f0, E = 6.635315f0, F = 0.99501f0, delta = 0.1f0, u = -1.205643f0)
_math_defaults(::Val{:ssb_x}, ::Type{BigFloat}) = (; A = big"1.071769", B = big"0.137574", C = big"0.187883", D = big"0.137574", E = big"6.635315", F = big"0.995010", delta = big"0.1", u = big"-1.205643")
_math_file(::Val{:revssb_d_x}) = Val(:ssb_x)
_math_external(::Val{:revssb_d_x}) = ()
_math_defaults(::Val{:revssb_d_x}, ::Type{Float64}) = (; A = 1.082138, B = 0.177998, C = 0.246582, D = 0.177998, E = 6.284673, F = 1.0, delta = 0.1, u = -0.618168)
_math_defaults(::Val{:revssb_d_x}, ::Type{Float32}) = (; A = 1.082138f0, B = 0.177998f0, C = 0.246582f0, D = 0.177998f0, E = 6.284673f0, F = 1.0f0, delta = 0.1f0, u = -0.618168f0)
_math_defaults(::Val{:revssb_d_x}, ::Type{BigFloat}) = (; A = big"1.082138", B = big"0.177998", C = big"0.246582", D = big"0.177998", E = big"6.284673", F = big"1.0", delta = big"0.1", u = big"-0.618168")
_math_file(::Val{:ssb_d_x}) = Val(:ssb_x)
_math_external(::Val{:ssb_d_x}) = ()
_math_defaults(::Val{:ssb_d_x}, ::Type{Float64}) = (; A = 1.079966, B = 0.197465, C = 0.272729, D = 0.197465, E = 5.873645, F = 0.949488, delta = 0.1, u = -0.74994)
_math_defaults(::Val{:ssb_d_x}, ::Type{Float32}) = (; A = 1.079966f0, B = 0.197465f0, C = 0.272729f0, D = 0.197465f0, E = 5.873645f0, F = 0.949488f0, delta = 0.1f0, u = -0.74994f0)
_math_defaults(::Val{:ssb_d_x}, ::Type{BigFloat}) = (; A = big"1.079966", B = big"0.197465", C = big"0.272729", D = big"0.197465", E = big"5.873645", F = big"0.949488", delta = big"0.1", u = big"-0.749940")
_math_file(::Val{:ssb_sw_x}) = Val(:ssb_x)
_math_external(::Val{:ssb_sw_x}) = ()
_math_defaults(::Val{:ssb_sw_x}, ::Type{Float64}) = (; A = 1.05151, B = 0.191458, C = 0.254433, D = 0.180708, E = 4.036674, F = 0.0, delta = 0.1, u = 0.0)
_math_defaults(::Val{:ssb_sw_x}, ::Type{Float32}) = (; A = 1.05151f0, B = 0.191458f0, C = 0.254433f0, D = 0.180708f0, E = 4.036674f0, F = 0.0f0, delta = 0.1f0, u = 0.0f0)
_math_defaults(::Val{:ssb_sw_x}, ::Type{BigFloat}) = (; A = big"1.05151", B = big"0.191458", C = big"0.254433", D = big"0.180708", E = big"4.036674", F = big"0.0", delta = big"0.1", u = big"0.0")
_math_constants(::Val{:ssb_x}, ::Type{Float64}) = (; _c1 = -0.9305257363491001, _c2 = 0.016455307846020558, _c3 = 0.00027077715630730573)
_math_constants(::Val{:ssb_x}, ::Type{Float32}) = (; _c1 = -0.9305257f0, _c2 = 0.016455308f0, _c3 = 0.00027077715f0)
_math_constants(::Val{:ssb_x}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c2 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c3 = big"2.707771563073057199316877690157781995561749972074476089189616417811933436259943e-04")

@inline function _math_construct(::Val{:ssb_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2, _c3) = _math_constants(Val(:ssb_x), _R)
    (; B, C, D, E, F, u) = _q
    _q1 = _c2 * B
    _q2 = _c2 * C
    _q4 = _c2 * ((1 - u) * D)
    _q3 = _c3 * E
    _q5 = _c2 * ((u * F) * B)
    return MathGGA{:ssb_x, _T, _P}((; _q..., _q1, _q2, _q4, _q3, _q5), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:ssb_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:ssb_x), _R)
    (; A, _q1, _q2, _q3, _q4, _q5, delta) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    _v1 = _math_rpow(n_s, Val(4), Val(3))
    _v2 = sigma_s * _math_rpow(n_s, Val(-8), Val(3))
    _v4 = _math_through(
        @inline(
            function (_u3)
                local pbe_part_s = A + _q1 * fast_div(_u3, 1 + _q2 * _u3)
                local _switch_part_s_ = fast_div(_u3, 1 + _q3 * _u3^2)
                return pbe_part_s - _q4 * _switch_part_s_
            end
        ), _v2
    )
    _kt_part_s_ = fast_div(_v2 * _v1, delta + _v1)
    return (; energy = _c1 * (_v1 * (_v4 - _q5 * _kt_part_s_)))
end

_math_shape(::MathGGA{:ssb_x}) = _ChannelSum()
kind(::MathGGA{:ssb_x}) = :exchange
