# Written by gen/convert.jl from math/mgga/m08_hx_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:m08_hx_x}) = Val(:m08_hx_x)
_math_external(::Val{:m08_hx_x}) = ()
_math_defaults(::Val{:m08_hx_x}, ::Type{Float64}) = (; a0 = 0.5223, kappa_p = 0.804, kappa_r = 0.552, mu_p = 0.21951, mu_r = 0.12345679012345678, a = (1.3340172, -9.4751087, -12.541893, 9.1369974, 34.717204, 58.831807, 71.369574, 23.312961, 4.8314679, -6.5044167, -14.058265, 12.88057), b = (-0.85631823, 9.2810354, 12.260749, -5.5189665, -35.534989, -82.049996, -68.586558, 36.085694, -9.3740983, -59.731688, 16.587868, 13.993203))
_math_defaults(::Val{:m08_hx_x}, ::Type{Float32}) = (; a0 = 0.5223f0, kappa_p = 0.804f0, kappa_r = 0.552f0, mu_p = 0.21951f0, mu_r = 0.12345679f0, a = (1.3340172f0, -9.475109f0, -12.541893f0, 9.136997f0, 34.717205f0, 58.831806f0, 71.369576f0, 23.312962f0, 4.831468f0, -6.5044165f0, -14.058265f0, 12.88057f0), b = (-0.85631824f0, 9.281035f0, 12.260749f0, -5.5189667f0, -35.53499f0, -82.049995f0, -68.586555f0, 36.085693f0, -9.374098f0, -59.73169f0, 16.587868f0, 13.993203f0))
_math_defaults(::Val{:m08_hx_x}, ::Type{BigFloat}) = (; a0 = big"0.5223", kappa_p = big"0.804", kappa_r = big"0.552", mu_p = big"0.21951", mu_r = big"1.234567901234567901234567901234567901234567901234567901234567901234567901234566e-01", a = (big"1.3340172e+00", big"-9.4751087e+00", big"-1.2541893e+01", big"9.1369974e+00", big"3.4717204e+01", big"5.8831807e+01", big"7.1369574e+01", big"2.3312961e+01", big"4.8314679e+00", big"-6.5044167e+00", big"-1.4058265e+01", big"1.2880570e+01"), b = (big"-8.5631823e-01", big"9.2810354e+00", big"1.2260749e+01", big"-5.5189665e+00", big"-3.5534989e+01", big"-8.2049996e+01", big"-6.8586558e+01", big"3.6085694e+01", big"-9.3740983e+00", big"-5.9731688e+01", big"1.6587868e+01", big"1.3993203e+01"))
_math_file(::Val{:m08_so_x}) = Val(:m08_hx_x)
_math_external(::Val{:m08_so_x}) = ()
_math_defaults(::Val{:m08_so_x}, ::Type{Float64}) = (; a0 = 0.5679, kappa_p = 0.804, kappa_r = 0.552, mu_p = 0.21951, mu_r = 0.12345679012345678, a = (-0.34888428, -5.8157416, 37.55081, 63.727406, -53.742313, -98.595529, 16.282216, 17.513468, -6.7627553, 11.106658, 1.5663545, 8.760347), b = (0.78098428, 5.4538178, -37.853348, -62.29508, 46.713254, 87.321376, 16.053446, 20.12692, -40.343695, -58.577565, 20.890272, 10.946903))
_math_defaults(::Val{:m08_so_x}, ::Type{Float32}) = (; a0 = 0.5679f0, kappa_p = 0.804f0, kappa_r = 0.552f0, mu_p = 0.21951f0, mu_r = 0.12345679f0, a = (-0.34888428f0, -5.8157415f0, 37.55081f0, 63.727406f0, -53.742313f0, -98.59553f0, 16.282215f0, 17.513468f0, -6.7627554f0, 11.106658f0, 1.5663545f0, 8.760347f0), b = (0.7809843f0, 5.453818f0, -37.853348f0, -62.29508f0, 46.713253f0, 87.32137f0, 16.053446f0, 20.12692f0, -40.343697f0, -58.577564f0, 20.890272f0, 10.946903f0))
_math_defaults(::Val{:m08_so_x}, ::Type{BigFloat}) = (; a0 = big"0.5679", kappa_p = big"0.804", kappa_r = big"0.552", mu_p = big"0.21951", mu_r = big"1.234567901234567901234567901234567901234567901234567901234567901234567901234566e-01", a = (big"-3.4888428e-01", big"-5.8157416e+00", big"3.7550810e+01", big"6.3727406e+01", big"-5.3742313e+01", big"-9.8595529e+01", big"1.6282216e+01", big"1.7513468e+01", big"-6.7627553e+00", big"1.1106658e+01", big"1.5663545e+00", big"8.7603470e+00"), b = (big"7.8098428e-01", big"5.4538178e+00", big"-3.7853348e+01", big"-6.2295080e+01", big"4.6713254e+01", big"8.7321376e+01", big"1.6053446e+01", big"2.0126920e+01", big"-4.0343695e+01", big"-5.8577565e+01", big"2.0890272e+01", big"1.0946903e+01"))
_math_constants(::Val{:m08_hx_x}, ::Type{Float64}) = (; cf = 4.557799872345597, _c2 = -0.9305257363491001, _c3 = 0.016455307846020558, _c4 = -0.016455307846020558)
_math_constants(::Val{:m08_hx_x}, ::Type{Float32}) = (; cf = 4.5578f0, _c2 = -0.9305257f0, _c3 = 0.016455308f0, _c4 = -0.016455308f0)
_math_constants(::Val{:m08_hx_x}, ::Type{BigFloat}) = (; cf = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c2 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c3 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c4 = big"-1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02")

@inline function _math_construct(::Val{:m08_hx_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c3, _c4) = _math_constants(Val(:m08_hx_x), _R)
    (; kappa_p, kappa_r, mu_p, mu_r) = _q
    _q1 = 1 + kappa_p
    _q2 = _c3 * mu_p / kappa_p
    _q3 = _c4 * mu_r / kappa_r
    return MathMGGA{:m08_hx_x, _T, _P}((; _q..., _q1, _q2, _q3), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:m08_hx_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c2, cf) = _math_constants(Val(:m08_hx_x), _R)
    (; _q1, _q2, _q3, a, b, kappa_p, kappa_r) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _tau_s = _s.tau
    _v1 = _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    Fp = _q1 - fast_div(kappa_p, 1 + _q2 * _v1)
    _v3 = _math_through(
        @inline(
            function (_u2)
                local w = fast_div(cf - _u2, cf + _u2)
                return (_math_poly(w, a), _math_poly(w, b))
            end
        ), _tau_s * _math_rpow(_n_s, Val(-5), Val(3))
    )
    _v4 = _v3[1]
    _v5 = _v3[2]
    Fr = 1 - kappa_r * _math_expm1(_q3 * _v1)
    return (; energy = _c2 * (_math_rpow(_n_s, Val(4), Val(3)) * (Fp * _v4 + Fr * _v5)))
end

_math_shape(::MathMGGA{:m08_hx_x}) = _ChannelSum()
kind(::MathMGGA{:m08_hx_x}) = :exchange

@inline function _math_exchange_terms(_f::MathMGGA{:m08_hx_x, _T, _P}) where {_T, _P}
    (; a0) = _f.params
    return (AttenuatedExchange{:erf, _T}(a0, 0, 0),)
end
