# Written by gen/convert.jl from math/gga/hcth_a_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:hcth_a_c}) = Val(:hcth_a_c)
_math_external(::Val{:hcth_a_c}) = ()
_math_defaults(::Val{:hcth_a_c}, ::Type{Float64}) = (; gamma_os = 0.006, gamma_ss = 0.2, copp = (0.836897, 1.72051, -2.78498, -4.57504), css = (0.0136823, 0.26892, -0.550769, 1.03947))
_math_defaults(::Val{:hcth_a_c}, ::Type{Float32}) = (; gamma_os = 0.006f0, gamma_ss = 0.2f0, copp = (0.836897f0, 1.72051f0, -2.78498f0, -4.57504f0), css = (0.0136823f0, 0.26892f0, -0.550769f0, 1.03947f0))
_math_defaults(::Val{:hcth_a_c}, ::Type{BigFloat}) = (; gamma_os = big"0.006", gamma_ss = big"0.2", copp = (big"0.836897", big"1.72051", big"-2.78498", big"-4.57504"), css = (big"0.0136823", big"0.268920", big"-0.550769", big"1.03947"))
_math_constants(::Val{:hcth_a_c}, ::Type{Float64}) = (; _c1 = 1.5874010519681996, _r1_2 = 0.5)
_math_constants(::Val{:hcth_a_c}, ::Type{Float32}) = (; _c1 = 1.587401f0, _r1_2 = 0.5f0)
_math_constants(::Val{:hcth_a_c}, ::Type{BigFloat}) = (; _c1 = big"1.587401051968199474751705639272308260391493327899853009808285761825216505624223e+00", _r1_2 = big"5e-01")

@inline function _math_construct(::Val{:hcth_a_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _r1_2) = _math_constants(Val(:hcth_a_c), _R)
    (; gamma_os) = _q
    _q1 = _r1_2 * gamma_os
    return MathGGA{:hcth_a_c, _T, _P}((; _q..., _q1), (; lda_c_vwn = lda_c_vwn(_P)), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:hcth_a_c}, _s::MathChannel)
    _c = _f.components
    (; css, gamma_ss) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    _v1 = _component_channel(_c.lda_c_vwn, _s)
    _v3 = _math_through(
        @inline(
            function (_u2)
                local _wss_s_ = fast_div(_u2, 1 + gamma_ss * _u2)
                local wss_s = gamma_ss * _wss_s_
                return _math_poly(wss_s, css)
            end
        ), sigma_s * _math_rpow(n_s, Val(-8), Val(3))
    )
    Epar_s = _v1 * _v3
    return (; energy = nothing, Epar = Epar_s, lda_c_vwn = _v1)
end

@inline function _math_total(_f::MathGGA{:hcth_a_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    (; _q1, copp) = _f.params
    Epar_a = _a.Epar
    Epar_b = _b.Epar
    lda_c_vwn_a = _a.lda_c_vwn
    lda_c_vwn_b = _b.lda_c_vwn
    n = _p.n
    n_a = _p.a.n
    n_b = _p.b.n
    sigma_a = _p.a.sigma
    sigma_b = _p.b.sigma
    _xav2_ = sigma_a * _math_rpow(n_a, Val(-8), Val(3)) + sigma_b * _math_rpow(n_b, Val(-8), Val(3))
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _wos_ = fast_div(_u1, 1 + _q1 * _u1)
                local wos = _q1 * _wos_
                return _math_poly(wos, copp)
            end
        ), _xav2_
    )
    Eopp = (n * _component_per_particle(_c.lda_c_vwn, _p) - lda_c_vwn_a - lda_c_vwn_b) * _v2
    return Epar_a + Epar_b + Eopp
end

@inline function _math_total(_f::MathGGA{:hcth_a_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:hcth_a_c), _R)
    (; _q1, copp) = _f.params
    Epar_a = _a.Epar
    lda_c_vwn_a = _a.lda_c_vwn
    n = _p.n
    sigma = _p.sigma
    _v1 = -lda_c_vwn_a
    _v4 = _math_through(
        @inline(
            function (_u2)
                local _v3 = _c1 * _u2
                local _xav2_ = _v3 + _v3
                local _wos_ = fast_div(_xav2_, 1 + _q1 * _xav2_)
                local wos = _q1 * _wos_
                return _math_poly(wos, copp)
            end
        ), sigma * _math_rpow(n, Val(-8), Val(3))
    )
    Eopp = (n * _component_per_particle(_c.lda_c_vwn, _p) + _v1 + _v1) * _v4
    return Epar_a + Epar_a + Eopp
end

_math_shape(::MathGGA{:hcth_a_c}) = _ChannelsAndTotal()
kind(::MathGGA{:hcth_a_c}) = :correlation
