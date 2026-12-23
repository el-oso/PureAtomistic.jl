# Written by gen/convert.jl from math/mgga/m05_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:m05_c}) = Val(:m05_c)
_math_external(::Val{:m05_c}) = ()
_math_defaults(::Val{:m05_c}, ::Type{Float64}) = (; g_opp = 0.0031, g_par = 0.06, y_cut = 1.0e-10, c_opp = (1.0, 3.78569, -14.15261, -7.46589, 17.94491), c_par = (1.0, 3.77344, -26.04463, 30.69913, -9.22695))
_math_defaults(::Val{:m05_c}, ::Type{Float32}) = (; g_opp = 0.0031f0, g_par = 0.06f0, y_cut = 1.0f-10, c_opp = (1.0f0, 3.78569f0, -14.15261f0, -7.46589f0, 17.94491f0), c_par = (1.0f0, 3.77344f0, -26.04463f0, 30.69913f0, -9.22695f0))
_math_defaults(::Val{:m05_c}, ::Type{BigFloat}) = (; g_opp = big"0.0031", g_par = big"0.06", y_cut = big"1e-10", c_opp = (big"1.00000e0", big"3.78569e0", big"-14.15261e0", big"-7.46589e0", big"17.94491e0"), c_par = (big"1.00000e0", big"3.77344e0", big"-26.04463e0", big"30.69913e0", big"-9.22695e0"))
_math_file(::Val{:m05_2x_c}) = Val(:m05_c)
_math_external(::Val{:m05_2x_c}) = ()
_math_defaults(::Val{:m05_2x_c}, ::Type{Float64}) = (; g_opp = 0.0031, g_par = 0.06, y_cut = 1.0e-10, c_opp = (1.0, 1.09297, -3.79171, 2.8281, -10.58909), c_par = (1.0, -3.0543, 7.61854, 1.47665, -11.92365))
_math_defaults(::Val{:m05_2x_c}, ::Type{Float32}) = (; g_opp = 0.0031f0, g_par = 0.06f0, y_cut = 1.0f-10, c_opp = (1.0f0, 1.09297f0, -3.79171f0, 2.8281f0, -10.58909f0), c_par = (1.0f0, -3.0543f0, 7.61854f0, 1.47665f0, -11.92365f0))
_math_defaults(::Val{:m05_2x_c}, ::Type{BigFloat}) = (; g_opp = big"0.0031", g_par = big"0.06", y_cut = big"1e-10", c_opp = (big"1.00000e0", big"1.09297e0", big"-3.79171e0", big"2.82810e0", big"-10.58909e0"), c_par = (big"1.00000e0", big"-3.05430e0", big"7.61854e0", big"1.47665e0", big"-11.92365e0"))
_math_constants(::Val{:m05_c}, ::Type{Float64}) = (; _r1_8 = 0.125, _c1 = 1.5874010519681996)
_math_constants(::Val{:m05_c}, ::Type{Float32}) = (; _r1_8 = 0.125f0, _c1 = 1.587401f0)
_math_constants(::Val{:m05_c}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01", _c1 = big"1.587401051968199474751705639272308260391493327899853009808285761825216505624223e+00")

@inline function _math_construct(::Val{:m05_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; y_cut) = _q
    _q1 = (-4) * (1 / y_cut)^2
    return MathMGGA{:m05_c, _T, _P}((; _q..., _q1), (; lda_c_pw_mod = lda_c_pw_mod(_P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:m05_c}, _s::MathChannel)
    _c = _f.components
    _R = _math_type(_s.n)
    (; _r1_8) = _math_constants(Val(:m05_c), _R)
    (; _q1, c_par, g_par) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    tau_s = _s.tau
    _v2 = _math_through(@inline((_u1) -> (_component_same(_c.lda_c_pw_mod, _u1), _math_rpow(_u1, Val(-5), Val(3)), _math_rpow(_u1, Val(-8), Val(3)))), n_s)
    _v3 = _v2[1]
    _v4 = _v2[2]
    _v5 = _v2[3]
    _v7 = _math_through(@inline((_u6) -> _math_expm1(_q1 * _u6^2)), tau_s * _v4)
    _hole_s_ = (1 - _r1_8 * fast_div(fast_div(sigma_s, n_s), tau_s)) * _v7
    _v9 = _math_through(
        @inline(
            function (_u8)
                local _v_s_ = fast_div(_u8, 1 + g_par * _u8)
                local v_s = g_par * _v_s_
                return _math_poly(v_s, c_par)
            end
        ), sigma_s * _v5
    )
    _Epar_s_ = (_component_channel_of(_s, _v3) * _hole_s_) * _v9
    Epar_s = -_Epar_s_
    return (; energy = nothing, Epar = Epar_s, _same_lda_c_pw_mod = _v3)
end

@inline function _math_total(_f::MathMGGA{:m05_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    (; c_opp, g_opp) = _f.params
    Epar_a = _a.Epar
    Epar_b = _b.Epar
    _same_lda_c_pw_mod_a = _a._same_lda_c_pw_mod
    _same_lda_c_pw_mod_b = _b._same_lda_c_pw_mod
    n_a = _p.a.n
    n_b = _p.b.n
    sigma_a = _p.a.sigma
    sigma_b = _p.b.sigma
    X2 = sigma_a * _math_rpow(n_a, Val(-8), Val(3)) + sigma_b * _math_rpow(n_b, Val(-8), Val(3))
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _vopp_ = fast_div(_u1, 1 + g_opp * _u1)
                local vopp = g_opp * _vopp_
                return _math_poly(vopp, c_opp)
            end
        ), X2
    )
    Eopp = _component_opposite(_c.lda_c_pw_mod, _p, _same_lda_c_pw_mod_a, _same_lda_c_pw_mod_b) * _v2
    return Epar_a + Epar_b + Eopp
end

@inline function _math_total(_f::MathMGGA{:m05_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:m05_c), _R)
    (; c_opp, g_opp) = _f.params
    Epar_a = _a.Epar
    _same_lda_c_pw_mod_a = _a._same_lda_c_pw_mod
    n = _p.n
    sigma = _p.sigma
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _c1 * _u1
                local X2 = _v2 + _v2
                local _vopp_ = fast_div(X2, 1 + g_opp * X2)
                local vopp = g_opp * _vopp_
                return _math_poly(vopp, c_opp)
            end
        ), sigma * _math_rpow(n, Val(-8), Val(3))
    )
    Eopp = _component_opposite(_c.lda_c_pw_mod, _p, _same_lda_c_pw_mod_a, _same_lda_c_pw_mod_a) * _v3
    return Epar_a + Epar_a + Eopp
end

_math_shape(::MathMGGA{:m05_c}) = _ChannelsAndTotal()
kind(::MathMGGA{:m05_c}) = :correlation
