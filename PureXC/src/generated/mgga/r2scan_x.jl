# Written by gen/convert.jl from math/mgga/r2scan_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:r2scan_x}) = Val(:r2scan_x)
_math_density(::Val{:r2scan_x}) = 1.0e-11
_math_external(::Val{:r2scan_x}) = ()
_math_defaults(::Val{:r2scan_x}, ::Type{Float64}) = (; c1x = 0.667, c2x = 0.8, dp2 = 0.361, dx = 1.24, eta = 0.001, k1 = 0.065, cf = (1.0, -0.667, -0.4445555, -0.663086601049, 1.45129704449, -0.887998041597, 0.234528941479, -0.023185843322), kk = (0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0))
_math_defaults(::Val{:r2scan_x}, ::Type{Float32}) = (; c1x = 0.667f0, c2x = 0.8f0, dp2 = 0.361f0, dx = 1.24f0, eta = 0.001f0, k1 = 0.065f0, cf = (1.0f0, -0.667f0, -0.4445555f0, -0.6630866f0, 1.451297f0, -0.88799804f0, 0.23452894f0, -0.023185844f0), kk = (0.0f0, 1.0f0, 2.0f0, 3.0f0, 4.0f0, 5.0f0, 6.0f0, 7.0f0))
_math_defaults(::Val{:r2scan_x}, ::Type{BigFloat}) = (; c1x = big"0.667", c2x = big"0.8", dp2 = big"0.361", dx = big"1.24", eta = big"0.001", k1 = big"0.065", cf = (big"1.0", big"-0.667", big"-0.4445555", big"-0.663086601049", big"1.451297044490", big"-0.887998041597", big"0.234528941479", big"-0.023185843322"), kk = (big"0.0", big"1.0", big"2.0", big"3.0", big"4.0", big"5.0", big"6.0", big"7.0"))
_math_file(::Val{:r2scan01_x}) = Val(:r2scan_x)
_math_density(::Val{:r2scan01_x}) = 1.0e-11
_math_external(::Val{:r2scan01_x}) = ()
_math_defaults(::Val{:r2scan01_x}, ::Type{Float64}) = (; c1x = 0.667, c2x = 0.8, dp2 = 0.361, dx = 1.24, eta = 0.01, k1 = 0.065, cf = (1.0, -0.667, -0.4445555, -0.663086601049, 1.45129704449, -0.887998041597, 0.234528941479, -0.023185843322), kk = (0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0))
_math_defaults(::Val{:r2scan01_x}, ::Type{Float32}) = (; c1x = 0.667f0, c2x = 0.8f0, dp2 = 0.361f0, dx = 1.24f0, eta = 0.01f0, k1 = 0.065f0, cf = (1.0f0, -0.667f0, -0.4445555f0, -0.6630866f0, 1.451297f0, -0.88799804f0, 0.23452894f0, -0.023185844f0), kk = (0.0f0, 1.0f0, 2.0f0, 3.0f0, 4.0f0, 5.0f0, 6.0f0, 7.0f0))
_math_defaults(::Val{:r2scan01_x}, ::Type{BigFloat}) = (; c1x = big"0.667", c2x = big"0.8", dp2 = big"0.361", dx = big"1.24", eta = big"0.01", k1 = big"0.065", cf = (big"1.0", big"-0.667", big"-0.4445555", big"-0.663086601049", big"1.451297044490", big"-0.887998041597", big"0.234528941479", big"-0.023185843322"), kk = (big"0.0", big"1.0", big"2.0", big"3.0", big"4.0", big"5.0", big"6.0", big"7.0"))
_math_constants(::Val{:r2scan_x}, ::Type{Float64}) = (; mu = 0.12345679012345678, _c1 = 0.016455307846020558, _c2 = -13.814793921328283, _r1_8 = 0.125, _c3 = 0.21940410461360743, _r5_2 = 2.5, h0x = 1.174, _c5 = 0.9305257363491001, _c6 = -4.9479, _c7 = -0.00027077715630730573, _r20_27 = 0.7407407407407407, _c8 = 0.174, _c9 = 0.0822765392301028)
_math_constants(::Val{:r2scan_x}, ::Type{Float32}) = (; mu = 0.12345679f0, _c1 = 0.016455308f0, _c2 = -13.814794f0, _r1_8 = 0.125f0, _c3 = 0.2194041f0, _r5_2 = 2.5f0, h0x = 1.174f0, _c5 = 0.9305257f0, _c6 = -4.9479f0, _c7 = -0.00027077715f0, _r20_27 = 0.7407407f0, _c8 = 0.174f0, _c9 = 0.08227654f0)
_math_constants(::Val{:r2scan_x}, ::Type{BigFloat}) = (; mu = big"1.234567901234567901234567901234567901234567901234567901234567901234567901234566e-01", _c1 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c2 = big"-1.381479392132828343141425494350275943078652430410016787494164293244477419124036e+01", _r1_8 = big"1.25e-01", _c3 = big"2.194041046136074334279731332855673864219669117561981130786455881979569809668721e-01", _r5_2 = big"2.5e+00", h0x = big"1.174", _c5 = big"9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c6 = big"-4.947900000000000000000000000000000000000000000000000000000000000000000000000006e+00", _c7 = big"-2.707771563073057199316877690157781995561749972074476089189616417811933436259943e-04", _r20_27 = big"7.40740740740740740740740740740740740740740740740740740740740740740740740740742e-01", _c8 = big"1.73999999999999999999999999999999999999999999999999999999999999999999999999999e-01", _c9 = big"8.227653923010278753548992498208776990823759190857429240449209557423386786257676e-02")

@inline function _math_construct(::Val{:r2scan_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c7, _c8, _c9, _r20_27) = _math_constants(Val(:r2scan_x), _R)
    (; c1x, cf, dp2, dx, eta, k1, kk) = _q
    _q3 = 1 + k1
    _q4 = k1^2
    _q9 = 5 * eta / 3
    _q2 = _c7 / dp2^4
    _q1 = (_r20_27 + _q9) * (_c8 * _math_sum(@inline((cf, kk) -> (1 + kk) * cf), cf, kk))
    _q5 = _c9 * eta / 3
    _q6 = -c1x
    _q7 = -dx
    _q8 = (-1) / dp2^4
    return MathMGGA{:r2scan_x, _T, _P}((; _q..., _q3, _q4, _q9, _q2, _q1, _q5, _q6, _q7, _q8), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:r2scan_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3, _c5, _r1_8, _r5_2, h0x, mu) = _math_constants(Val(:r2scan_x), _R)
    (; _q1, _q2, _q3, _q4, _q5, _q6, _q7, c2x, cf, k1) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _tau_s = _s.tau
    _p_ = _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _x_ = (mu + _q1 * _math_exp(_q2 * _u1^2)) * _u1
                local x = _c1 * _x_
                local _gx_ = _math_expm1(_c2 * _math_rpow(_u1, Val(-1), Val(4)))
                return (fast_inv(k1 + x), _gx_)
            end
        ), _p_
    )
    _v3 = _v2[1]
    _gx_ = _v2[2]
    h1x = _q3 - _q4 * _v3
    _ar_ = fast_div((_tau_s - _r1_8 * fast_div(_sigma_s, _n_s)) * _math_rpow(_n_s, Val(-5), Val(3)), 1 + _q5 * _p_)
    f = _math_through(
        @inline(
            function (_u4)
                local ar = _c3 * _u4
                local lo = _math_min(ar, 0)
                local hi = _math_max(ar, _r5_2)
                local f = _math_select(_math_le(ar, 0), _math_exp(_q6 * fast_div(lo, 1 - lo)), _math_select(_math_le(ar, _r5_2), _math_poly(_math_min(ar, _r5_2), cf), _q7 * _math_exp(fast_div(c2x, 1 - hi))))
                return f
            end
        ), _ar_
    )
    _F_ = (h1x + f * (h0x - h1x)) * _gx_
    return (; energy = _c5 * (_math_rpow(_n_s, Val(4), Val(3)) * _F_))
end

@inline function _math_value(_f::MathMGGA{:r2scan_x}, _s2, alpha)
    _R = _math_type(_s2)
    (; _c6, _r5_2, h0x, mu) = _math_constants(Val(:r2scan_x), _R)
    (; _q1, _q3, _q4, _q6, _q7, _q8, _q9, c2x, cf, k1) = _f.params
    _v2 = _math_through(
        @inline(
            function (_u1)
                local x = (mu + _q1 * _math_exp(_q8 * _u1^2)) * _u1
                local _gx_ = _math_expm1(_c6 * _math_rpow(_u1, Val(-1), Val(4)))
                return (fast_inv(k1 + x), _gx_)
            end
        ), _s2
    )
    _v3 = _v2[1]
    _gx_ = _v2[2]
    h1x = _q3 - _q4 * _v3
    ar = fast_div(alpha, 1 + _q9 * _s2)
    f = _math_through(
        @inline(
            function (_u4)
                local lo = _math_min(_u4, 0)
                local hi = _math_max(_u4, _r5_2)
                local f = _math_select(_math_le(_u4, 0), _math_exp(_q6 * fast_div(lo, 1 - lo)), _math_select(_math_le(_u4, _r5_2), _math_poly(_math_min(_u4, _r5_2), cf), _q7 * _math_exp(fast_div(c2x, 1 - hi))))
                return f
            end
        ), ar
    )
    _F_ = (h1x + f * (h0x - h1x)) * _gx_
    F = -_F_
    return F
end

_math_shape(::MathMGGA{:r2scan_x}) = _ChannelSum()
kind(::MathMGGA{:r2scan_x}) = :exchange
