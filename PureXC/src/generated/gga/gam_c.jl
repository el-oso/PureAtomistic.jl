# Written by gen/convert.jl from math/gga/gam_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:gam_c}) = Val(:gam_c)
_math_density(::Val{:gam_c}) = 1.0e-14
_math_external(::Val{:gam_c}) = ()
_math_defaults(::Val{:gam_c}, ::Type{Float64}) = (; g_opp = 0.006, g_par = 0.2, c_opp = (0.860548, -2.94135, 15.4176, -5.99825, -23.4119), c_par = (0.231765, 0.575592, -3.43391, -5.77281, 9.52448))
_math_defaults(::Val{:gam_c}, ::Type{Float32}) = (; g_opp = 0.006f0, g_par = 0.2f0, c_opp = (0.860548f0, -2.94135f0, 15.4176f0, -5.99825f0, -23.4119f0), c_par = (0.231765f0, 0.575592f0, -3.43391f0, -5.77281f0, 9.52448f0))
_math_defaults(::Val{:gam_c}, ::Type{BigFloat}) = (; g_opp = big"0.006", g_par = big"0.2", c_opp = (big"0.860548", big"-2.94135", big"15.4176", big"-5.99825", big"-23.4119"), c_par = (big"0.231765", big"0.575592", big"-3.43391", big"-5.77281", big"9.52448"))
_math_constants(::Val{:gam_c}, ::Type{Float64}) = (; _c1 = 1.5874010519681996, _r1_2 = 0.5)
_math_constants(::Val{:gam_c}, ::Type{Float32}) = (; _c1 = 1.587401f0, _r1_2 = 0.5f0)
_math_constants(::Val{:gam_c}, ::Type{BigFloat}) = (; _c1 = big"1.587401051968199474751705639272308260391493327899853009808285761825216505624223e+00", _r1_2 = big"5e-01")

@inline function _math_construct(::Val{:gam_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _r1_2) = _math_constants(Val(:gam_c), _R)
    (; g_opp) = _q
    _q1 = _r1_2 * g_opp
    return MathGGA{:gam_c, _T, _P}((; _q..., _q1), (; lda_c_pw = lda_c_pw(_P)), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:gam_c}, _s::MathChannel)
    _c = _f.components
    (; c_par, g_par) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    _v2 = _math_through(@inline((_u1) -> (_component_same(_c.lda_c_pw, _u1), _math_rpow(_u1, Val(-8), Val(3)))), n_s)
    _v3 = _v2[1]
    _v4 = _v2[2]
    _v6 = _math_through(@inline((_u5) -> _math_poly(g_par * fast_div(_u5, 1 + g_par * _u5), c_par)), sigma_s * _v4)
    epar_s = _component_channel_of(_s, _v3) * _v6
    return (; energy = nothing, epar = epar_s, _same_lda_c_pw = _v3)
end

@inline function _math_total(_f::MathGGA{:gam_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    (; _q1, c_opp) = _f.params
    _same_lda_c_pw_a = _a._same_lda_c_pw
    _same_lda_c_pw_b = _b._same_lda_c_pw
    epar_a = _a.epar
    epar_b = _b.epar
    n_a = _p.a.n
    n_b = _p.b.n
    sigma_a = _p.a.sigma
    sigma_b = _p.b.sigma
    eopp = _component_opposite(_c.lda_c_pw, _p, _same_lda_c_pw_a, _same_lda_c_pw_b)
    _xav2_ = sigma_a * _math_rpow(n_a, Val(-8), Val(3)) + sigma_b * _math_rpow(n_b, Val(-8), Val(3))
    _v2 = _math_through(@inline((_u1) -> _math_poly(_q1 * fast_div(_u1, 1 + _q1 * _u1), c_opp)), _xav2_)
    return epar_a + epar_b + eopp * _v2
end

@inline function _math_total(_f::MathGGA{:gam_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:gam_c), _R)
    (; _q1, c_opp) = _f.params
    _same_lda_c_pw_a = _a._same_lda_c_pw
    epar_a = _a.epar
    n = _p.n
    sigma = _p.sigma
    eopp = _component_opposite(_c.lda_c_pw, _p, _same_lda_c_pw_a, _same_lda_c_pw_a)
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _c1 * _u1
                local _xav2_ = _v2 + _v2
                return _math_poly(_q1 * fast_div(_xav2_, 1 + _q1 * _xav2_), c_opp)
            end
        ), sigma * _math_rpow(n, Val(-8), Val(3))
    )
    return epar_a + epar_a + eopp * _v3
end

_math_shape(::MathGGA{:gam_c}) = _ChannelsAndTotal()
kind(::MathGGA{:gam_c}) = :correlation
