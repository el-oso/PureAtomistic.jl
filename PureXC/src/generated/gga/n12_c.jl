# Written by gen/convert.jl from math/gga/n12_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:n12_c}) = Val(:n12_c)
_math_density(::Val{:n12_c}) = 1.0e-14
_math_external(::Val{:n12_c}) = ()
_math_defaults(::Val{:n12_c}, ::Type{Float64}) = (; gos = 0.006, gss = 0.2, cop = (1.0, 3.24511, -25.2893, 14.4407, 19.687), css = (1.0, -5.5317, 30.7958, -56.4196, 32.125))
_math_defaults(::Val{:n12_c}, ::Type{Float32}) = (; gos = 0.006f0, gss = 0.2f0, cop = (1.0f0, 3.24511f0, -25.2893f0, 14.4407f0, 19.687f0), css = (1.0f0, -5.5317f0, 30.7958f0, -56.4196f0, 32.125f0))
_math_defaults(::Val{:n12_c}, ::Type{BigFloat}) = (; gos = big"0.006", gss = big"0.2", cop = (big"1.00000e+00", big"3.24511e+00", big"-2.52893e+01", big"1.44407e+01", big"1.96870e+01"), css = (big"1.00000e+00", big"-5.53170e+00", big"3.07958e+01", big"-5.64196e+01", big"3.21250e+01"))
_math_file(::Val{:n12_sx_c}) = Val(:n12_c)
_math_density(::Val{:n12_sx_c}) = 1.0e-14
_math_external(::Val{:n12_sx_c}) = ()
_math_defaults(::Val{:n12_sx_c}, ::Type{Float64}) = (; gos = 0.006, gss = 0.2, cop = (0.833615, 3.24128, -10.6407, -16.0471, 25.1047), css = (2.63373, -1.0545, -0.729853, 4.94024, -7.3176))
_math_defaults(::Val{:n12_sx_c}, ::Type{Float32}) = (; gos = 0.006f0, gss = 0.2f0, cop = (0.833615f0, 3.24128f0, -10.6407f0, -16.0471f0, 25.1047f0), css = (2.63373f0, -1.0545f0, -0.729853f0, 4.94024f0, -7.3176f0))
_math_defaults(::Val{:n12_sx_c}, ::Type{BigFloat}) = (; gos = big"0.006", gss = big"0.2", cop = (big"8.33615e-01", big"3.24128e+00", big"-1.06407e+01", big"-1.60471e+01", big"2.51047e+01"), css = (big"2.63373e+00", big"-1.05450e+00", big"-7.29853e-01", big"4.94024e+00", big"-7.31760e+00"))
_math_constants(::Val{:n12_c}, ::Type{Float64}) = (; _c1 = 1.5874010519681996, _r1_2 = 0.5)
_math_constants(::Val{:n12_c}, ::Type{Float32}) = (; _c1 = 1.587401f0, _r1_2 = 0.5f0)
_math_constants(::Val{:n12_c}, ::Type{BigFloat}) = (; _c1 = big"1.587401051968199474751705639272308260391493327899853009808285761825216505624223e+00", _r1_2 = big"5e-01")

@inline function _math_construct(::Val{:n12_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _r1_2) = _math_constants(Val(:n12_c), _R)
    (; gos) = _q
    _q1 = _r1_2 * gos
    return MathGGA{:n12_c, _T, _P}((; _q..., _q1), (; lda_c_pw = lda_c_pw(_P)), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:n12_c}, _s::MathChannel)
    _c = _f.components
    (; css, gss) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    _v2 = _math_through(@inline((_u1) -> (_component_same(_c.lda_c_pw, _u1), _math_rpow(_u1, Val(-8), Val(3)))), n_s)
    _v3 = _v2[1]
    _v4 = _v2[2]
    _v6 = _math_through(@inline((_u5) -> _math_poly(gss * fast_div(_u5, 1 + gss * _u5), css)), sigma_s * _v4)
    ess_s = _component_channel_of(_s, _v3) * _v6
    return (; energy = nothing, ess = ess_s, _same_lda_c_pw = _v3)
end

@inline function _math_total(_f::MathGGA{:n12_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    (; _q1, cop) = _f.params
    _same_lda_c_pw_a = _a._same_lda_c_pw
    _same_lda_c_pw_b = _b._same_lda_c_pw
    ess_a = _a.ess
    ess_b = _b.ess
    n_a = _p.a.n
    n_b = _p.b.n
    sigma_a = _p.a.sigma
    sigma_b = _p.b.sigma
    eos = _component_opposite(_c.lda_c_pw, _p, _same_lda_c_pw_a, _same_lda_c_pw_b)
    _xav2_ = sigma_a * _math_rpow(n_a, Val(-8), Val(3)) + sigma_b * _math_rpow(n_b, Val(-8), Val(3))
    _v2 = _math_through(@inline((_u1) -> _math_poly(_q1 * fast_div(_u1, 1 + _q1 * _u1), cop)), _xav2_)
    return ess_a + ess_b + eos * _v2
end

@inline function _math_total(_f::MathGGA{:n12_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:n12_c), _R)
    (; _q1, cop) = _f.params
    _same_lda_c_pw_a = _a._same_lda_c_pw
    ess_a = _a.ess
    n = _p.n
    sigma = _p.sigma
    eos = _component_opposite(_c.lda_c_pw, _p, _same_lda_c_pw_a, _same_lda_c_pw_a)
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _c1 * _u1
                local _xav2_ = _v2 + _v2
                return _math_poly(_q1 * fast_div(_xav2_, 1 + _q1 * _xav2_), cop)
            end
        ), sigma * _math_rpow(n, Val(-8), Val(3))
    )
    return ess_a + ess_a + eos * _v3
end

_math_shape(::MathGGA{:n12_c}) = _ChannelsAndTotal()
kind(::MathGGA{:n12_c}) = :correlation
