# Written by gen/convert.jl from math/mgga/lak_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lak_x}) = Val(:lak_x)
_math_external(::Val{:lak_x}) = ()
_math_defaults(::Val{:lak_x}, ::Type{Float64}) = (;)
_math_defaults(::Val{:lak_x}, ::Type{Float32}) = (;)
_math_defaults(::Val{:lak_x}, ::Type{BigFloat}) = (;)
_math_constants(::Val{:lak_x}, ::Type{Float64}) = (; _c1 = -13.814793921328283, _c2 = 0.016455307846020558, _c3 = -73.53250460717564, _c4 = 0.0005269440869130404, _c5 = 2.401700321898052e-5, h0 = 1.174, ax = 1.1, _c8 = -1519.266624115199, _r1_8 = 0.125, _c9 = 0.21940410461360743, _r1_2 = 0.5, _c10 = 1.5707963267948966, _c11 = 1.2063067191025636, _c12 = 1.1103356059345266, _c13 = 0.6366197723675814, _c14 = -0.9305257363491001)
_math_constants(::Val{:lak_x}, ::Type{Float32}) = (; _c1 = -13.814794f0, _c2 = 0.016455308f0, _c3 = -73.5325f0, _c4 = 0.00052694406f0, _c5 = 2.4017003f-5, h0 = 1.174f0, ax = 1.1f0, _c8 = -1519.2666f0, _r1_8 = 0.125f0, _c9 = 0.2194041f0, _r1_2 = 0.5f0, _c10 = 1.5707964f0, _c11 = 1.2063067f0, _c12 = 1.1103356f0, _c13 = 0.63661975f0, _c14 = -0.9305257f0)
_math_constants(::Val{:lak_x}, ::Type{BigFloat}) = (; _c1 = big"-1.381479392132828343141425494350275943078652430410016787494164293244477419124036e+01", _c2 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c3 = big"-7.353250460717563381491570865486879311738309962798786206157999702973947771475353e+01", _c4 = big"5.269440869130403939092529604401969348930317793681513753565437214602259319864306e-04", _c5 = big"2.401700321898052027057472831762611979042004704309385265695713363020441484622445e-05", h0 = big"1.174", ax = big"1.1", _c8 = big"-1.519266624115199045762721253199768452838493793966691364908677624581394167660184e+03", _r1_8 = big"1.25e-01", _c9 = big"2.194041046136074334279731332855673864219669117561981130786455881979569809668721e-01", _r1_2 = big"5e-01", _c10 = big"1.570796326794896619231321691639751442098584699687552910487472296153908203143099e+00", _c11 = big"1.206306719102563656175629734405491532550949846508186600950803088705652568137989e+00", _c12 = big"1.110335605934526525360999873843045812627739198617817378619455977358825927514079e+00", _c13 = big"6.366197723675813430755350534900574481378385829618257949906693762355871905369086e-01", _c14 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:lak_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathMGGA{:lak_x, _T, _P}(_q, (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:lak_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c10, _c11, _c12, _c13, _c14, _c2, _c3, _c4, _c5, _c8, _c9, _r1_2, _r1_8, ax, h0) = _math_constants(Val(:lak_x), _R)
    _n_s = _s.n
    _sigma_s = _s.sigma
    _tau_s = _s.tau
    _v4 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _c1 * _math_rpow(_u1, Val(-1), Val(4))
                local _vk_ = fast_inv(_u1 * (1 + _c2 * _u1))
                local _v3 = _c3 * _vk_
                local dg = _math_exp(_v2)
                local hge = 1 - _c4 * _u1 - _c5 * _u1^2 + h0 * dg
                local h1 = ax * _math_exp(_v3) - hge * _math_expm1(_v3)
                local _gd_ = _math_expm1(fast_div(_c8, _u1))
                return (_math_expm1(_v2), h1, _gd_)
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    _v5 = _v4[1]
    h1 = _v4[2]
    _gd_ = _v4[3]
    om = _math_through(
        @inline(
            function (_u6)
                local _v7 = _c9 * _u6
                local lo = _math_min(_v7, _r1_2)
                local _v8 = -1 + lo
                local hi = _math_max(_v7, _r1_2)
                local _v9 = -1 + hi
                local _fhi_ = fast_atan(_c10 * (-_c11 * fast_div(_v9, hi) - _c12 * _v9^2))
                local om = _math_select(_math_lt(_v7, _r1_2), _c13 * fast_atan(_c13 * fast_div(lo, _v8 * (-_c11 - _c12 * (lo * _v8)))), 1 - _c13 * _fhi_)
                return om
            end
        ), (_tau_s - _r1_8 * fast_div(_sigma_s, _n_s)) * _math_rpow(_n_s, Val(-5), Val(3))
    )
    F = -h0 * _v5 - (om * (-h0 + h1)) * _gd_
    return (; energy = _c14 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathMGGA{:lak_x}) = _ChannelSum()
kind(::MathMGGA{:lak_x}) = :exchange
