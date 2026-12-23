# Written by gen/convert.jl from math/gga/tau_hcth_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:tau_hcth_c}) = Val(:tau_hcth_c)
_math_density(::Val{:tau_hcth_c}) = 1.0e-14
_math_external(::Val{:tau_hcth_c}) = ()
_math_defaults(::Val{:tau_hcth_c}, ::Type{Float64}) = (; g_opp = 0.006, g_par = 0.2, c_opp = (0.65262, 6.3638, -14.08, -3.3755, 0.0), c_par = (0.41385, -0.9086, -0.0549, 1.748, 0.0))
_math_defaults(::Val{:tau_hcth_c}, ::Type{Float32}) = (; g_opp = 0.006f0, g_par = 0.2f0, c_opp = (0.65262f0, 6.3638f0, -14.08f0, -3.3755f0, 0.0f0), c_par = (0.41385f0, -0.9086f0, -0.0549f0, 1.748f0, 0.0f0))
_math_defaults(::Val{:tau_hcth_c}, ::Type{BigFloat}) = (; g_opp = big"0.006", g_par = big"0.2", c_opp = (big"0.65262", big"6.3638", big"-14.080", big"-3.3755", big"0.0"), c_par = (big"0.41385", big"-0.9086", big"-0.0549", big"1.7480", big"0.0"))
_math_file(::Val{:bmk_c}) = Val(:tau_hcth_c)
_math_density(::Val{:bmk_c}) = 1.0e-14
_math_external(::Val{:bmk_c}) = ()
_math_defaults(::Val{:bmk_c}, ::Type{Float64}) = (; g_opp = 0.006, g_par = 0.2, c_opp = (1.22334, -3.4631, 10.0731, -11.1974, 0.0), c_par = (-2.19098, 23.8939, -44.3303, 22.5982, 0.0))
_math_defaults(::Val{:bmk_c}, ::Type{Float32}) = (; g_opp = 0.006f0, g_par = 0.2f0, c_opp = (1.22334f0, -3.4631f0, 10.0731f0, -11.1974f0, 0.0f0), c_par = (-2.19098f0, 23.8939f0, -44.3303f0, 22.5982f0, 0.0f0))
_math_defaults(::Val{:bmk_c}, ::Type{BigFloat}) = (; g_opp = big"0.006", g_par = big"0.2", c_opp = (big"1.22334", big"-3.4631", big"10.0731", big"-11.1974", big"0.0"), c_par = (big"-2.19098", big"23.8939", big"-44.3303", big"22.5982", big"0.0"))
_math_file(::Val{:hyb_tau_hcth_c}) = Val(:tau_hcth_c)
_math_density(::Val{:hyb_tau_hcth_c}) = 1.0e-14
_math_external(::Val{:hyb_tau_hcth_c}) = ()
_math_defaults(::Val{:hyb_tau_hcth_c}, ::Type{Float64}) = (; g_opp = 0.006, g_par = 0.2, c_opp = (0.8049, 3.8388, -13.547, 3.9133, 0.0), c_par = (0.186, 3.9782, -7.0694, 3.4747, 0.0))
_math_defaults(::Val{:hyb_tau_hcth_c}, ::Type{Float32}) = (; g_opp = 0.006f0, g_par = 0.2f0, c_opp = (0.8049f0, 3.8388f0, -13.547f0, 3.9133f0, 0.0f0), c_par = (0.186f0, 3.9782f0, -7.0694f0, 3.4747f0, 0.0f0))
_math_defaults(::Val{:hyb_tau_hcth_c}, ::Type{BigFloat}) = (; g_opp = big"0.006", g_par = big"0.2", c_opp = (big"0.80490", big"3.8388", big"-13.547", big"3.9133", big"0.0"), c_par = (big"0.18600", big"3.9782", big"-7.0694", big"3.4747", big"0.0"))
_math_constants(::Val{:tau_hcth_c}, ::Type{Float64}) = (; _c1 = 1.5874010519681996, _r1_2 = 0.5)
_math_constants(::Val{:tau_hcth_c}, ::Type{Float32}) = (; _c1 = 1.587401f0, _r1_2 = 0.5f0)
_math_constants(::Val{:tau_hcth_c}, ::Type{BigFloat}) = (; _c1 = big"1.587401051968199474751705639272308260391493327899853009808285761825216505624223e+00", _r1_2 = big"5e-01")

@inline function _math_construct(::Val{:tau_hcth_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _r1_2) = _math_constants(Val(:tau_hcth_c), _R)
    (; g_opp) = _q
    _q1 = _r1_2 * g_opp
    return MathGGA{:tau_hcth_c, _T, _P}((; _q..., _q1), (; lda_c_pw = lda_c_pw(_P)), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:tau_hcth_c}, _s::MathChannel)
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

@inline function _math_total(_f::MathGGA{:tau_hcth_c}, _p::MathPoint, _a, _b)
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

@inline function _math_total(_f::MathGGA{:tau_hcth_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:tau_hcth_c), _R)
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

_math_shape(::MathGGA{:tau_hcth_c}) = _ChannelsAndTotal()
kind(::MathGGA{:tau_hcth_c}) = :correlation
