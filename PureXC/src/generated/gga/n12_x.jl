# Written by gen/convert.jl from math/gga/n12_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:n12_x}) = Val(:n12_x)
_math_density(::Val{:n12_x}) = 1.0e-14
_math_external(::Val{:n12_x}) = ()
_math_defaults(::Val{:n12_x}, ::Type{Float64}) = (; gx = 0.004, hfsr = 0.0, omega = 0.0, wn = 2.5, cx = ((1.0, 0.50788, 0.168233, 0.128887), (0.0860211, -17.1008, 65.0814, -70.1726), (-0.390755, 51.3392, -166.22, 142.738), (0.403611, -34.4631, 76.1661, -2.41834)))
_math_defaults(::Val{:n12_x}, ::Type{Float32}) = (; gx = 0.004f0, hfsr = 0.0f0, omega = 0.0f0, wn = 2.5f0, cx = ((1.0f0, 0.50788f0, 0.168233f0, 0.128887f0), (0.0860211f0, -17.1008f0, 65.0814f0, -70.1726f0), (-0.390755f0, 51.3392f0, -166.22f0, 142.738f0), (0.403611f0, -34.4631f0, 76.1661f0, -2.41834f0)))
_math_defaults(::Val{:n12_x}, ::Type{BigFloat}) = (; gx = big"0.004", hfsr = big"0.0", omega = big"0.0", wn = big"2.5", cx = ((big"1.00000e+00", big"5.07880e-01", big"1.68233e-01", big"1.28887e-01"), (big"8.60211e-02", big"-1.71008e+01", big"6.50814e+01", big"-7.01726e+01"), (big"-3.90755e-01", big"5.13392e+01", big"-1.66220e+02", big"1.42738e+02"), (big"4.03611e-01", big"-3.44631e+01", big"7.61661e+01", big"-2.41834e+00")))
_math_file(::Val{:n12_sx_x}) = Val(:n12_x)
_math_density(::Val{:n12_sx_x}) = 1.0e-14
_math_external(::Val{:n12_sx_x}) = ()
_math_defaults(::Val{:n12_sx_x}, ::Type{Float64}) = (; gx = 0.004, hfsr = 0.25, omega = 0.11, wn = 2.5, cx = ((0.681116, 1.88858, 1.7859, 0.879456), (-0.081227, -1.08723, -4.18682, -30.0), (0.536236, -5.45678, 30.0, 55.1105), (-0.709913, 13.0001, -72.4877, 29.8363)))
_math_defaults(::Val{:n12_sx_x}, ::Type{Float32}) = (; gx = 0.004f0, hfsr = 0.25f0, omega = 0.11f0, wn = 2.5f0, cx = ((0.681116f0, 1.88858f0, 1.7859f0, 0.879456f0), (-0.081227f0, -1.08723f0, -4.18682f0, -30.0f0), (0.536236f0, -5.45678f0, 30.0f0, 55.1105f0), (-0.709913f0, 13.0001f0, -72.4877f0, 29.8363f0)))
_math_defaults(::Val{:n12_sx_x}, ::Type{BigFloat}) = (; gx = big"0.004", hfsr = big"0.25", omega = big"0.11", wn = big"2.5", cx = ((big"6.81116e-01", big"1.88858e+00", big"1.78590e+00", big"8.79456e-01"), (big"-8.12270e-02", big"-1.08723e+00", big"-4.18682e+00", big"-3.00000e+01"), (big"5.36236e-01", big"-5.45678e+00", big"3.00000e+01", big"5.51105e+01"), (big"-7.09913e-01", big"1.30001e+01", big"-7.24877e+01", big"2.98363e+01")))
_math_constants(::Val{:n12_x}, ::Type{Float64}) = (; _c1 = -0.9305257363491001)
_math_constants(::Val{:n12_x}, ::Type{Float32}) = (; _c1 = -0.9305257f0)
_math_constants(::Val{:n12_x}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:n12_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathGGA{:n12_x, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:n12_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:n12_x), _R)
    (; cx, gx, wn) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_cbrt(_u1)
                local _vn_s_ = fast_div(_v2, 1 + wn * _v2)
                return (_math_rpow(_u1, Val(4), Val(3)), _vn_s_, _math_rpow(_u1, Val(-8), Val(3)))
            end
        ), n_s
    )
    _v4 = _v3[1]
    _vn_s_ = _v3[2]
    _v5 = _v3[3]
    vn_s = wn * _vn_s_
    _v6 = sigma_s * _v5
    _ux_s_ = fast_div(_v6, 1 + gx * _v6)
    ux_s = gx * _ux_s_
    return (; energy = _c1 * (_v4 * _math_poly2(vn_s, ux_s, cx)))
end

_math_shape(::MathGGA{:n12_x}) = _ChannelSum()
kind(::MathGGA{:n12_x}) = :exchange

@inline function _math_exchange_terms(_f::MathGGA{:n12_x, _T, _P}) where {_T, _P}
    (; hfsr, omega) = _f.params
    return (AttenuatedExchange{:erf, _T}(0, hfsr, omega),)
end
