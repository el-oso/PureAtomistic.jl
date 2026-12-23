# Written by gen/convert.jl from math/gga/gam_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:gam_x}) = Val(:gam_x)
_math_density(::Val{:gam_x}) = 1.0e-14
_math_external(::Val{:gam_x}) = ()
_math_defaults(::Val{:gam_x}, ::Type{Float64}) = (; gamma_x = 0.004, omega_n = 2.5, cvu = ((1.3273, 0.886102, -5.73833, 8.60197), (-0.786018, -4.78787, 3.90989, -2.11611), (0.802575, 14.4363, 8.42735, -6.21552), (-0.142331, -13.4598, 1.52355, -10.053)))
_math_defaults(::Val{:gam_x}, ::Type{Float32}) = (; gamma_x = 0.004f0, omega_n = 2.5f0, cvu = ((1.3273f0, 0.886102f0, -5.73833f0, 8.60197f0), (-0.786018f0, -4.78787f0, 3.90989f0, -2.11611f0), (0.802575f0, 14.4363f0, 8.42735f0, -6.21552f0), (-0.142331f0, -13.4598f0, 1.52355f0, -10.053f0)))
_math_defaults(::Val{:gam_x}, ::Type{BigFloat}) = (; gamma_x = big"0.004", omega_n = big"2.5", cvu = ((big"1.32730", big"0.886102", big"-5.73833", big"8.60197"), (big"-0.786018", big"-4.78787", big"3.90989", big"-2.11611"), (big"0.802575", big"14.4363", big"8.42735", big"-6.21552"), (big"-0.142331", big"-13.4598", big"1.52355", big"-10.0530")))
_math_constants(::Val{:gam_x}, ::Type{Float64}) = (; _c1 = -0.9305257363491001)
_math_constants(::Val{:gam_x}, ::Type{Float32}) = (; _c1 = -0.9305257f0)
_math_constants(::Val{:gam_x}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:gam_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathGGA{:gam_x, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:gam_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:gam_x), _R)
    (; cvu, gamma_x, omega_n) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_cbrt(_u1)
                local _vden_s_ = fast_div(_v2, 1 + omega_n * _v2)
                return (_math_rpow(_u1, Val(4), Val(3)), _vden_s_, _math_rpow(_u1, Val(-8), Val(3)))
            end
        ), n_s
    )
    _v4 = _v3[1]
    _vden_s_ = _v3[2]
    _v5 = _v3[3]
    vden_s = omega_n * _vden_s_
    _v6 = sigma_s * _v5
    _ugrad_s_ = fast_div(_v6, 1 + gamma_x * _v6)
    ugrad_s = gamma_x * _ugrad_s_
    return (; energy = _c1 * (_v4 * _math_poly2(vden_s, ugrad_s, cvu)))
end

_math_shape(::MathGGA{:gam_x}) = _ChannelSum()
kind(::MathGGA{:gam_x}) = :exchange
