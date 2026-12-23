# Written by gen/convert.jl from math/hyb/b98_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:b98_xc}) = Val(:b98_xc)
_math_external(::Val{:b98_xc}) = ()
_math_defaults(::Val{:b98_xc}, ::Type{Float64}) = (; a0 = 0.1985, g_ex = 0.11, g_opp = 0.14, g_par = 1.6, c_ex = (0.8085, 0.6682, 0.142), c_opp = (1.2033, -2.2717, 0.9596), c_par = (0.2606, -0.9608, 0.9023))
_math_defaults(::Val{:b98_xc}, ::Type{Float32}) = (; a0 = 0.1985f0, g_ex = 0.11f0, g_opp = 0.14f0, g_par = 1.6f0, c_ex = (0.8085f0, 0.6682f0, 0.142f0), c_opp = (1.2033f0, -2.2717f0, 0.9596f0), c_par = (0.2606f0, -0.9608f0, 0.9023f0))
_math_defaults(::Val{:b98_xc}, ::Type{BigFloat}) = (; a0 = big"0.1985", g_ex = big"0.11", g_opp = big"0.14", g_par = big"1.6", c_ex = (big"0.8085", big"0.6682", big"0.1420"), c_opp = (big"1.2033", big"-2.2717", big"0.9596"), c_par = (big"0.2606", big"-0.9608", big"0.9023"))
_math_constants(::Val{:b98_xc}, ::Type{Float64}) = (; _r1_8 = 0.125, _r1_4 = 0.25, _c1 = 0.21940410461360743, _c2 = -0.9305257363491001, _r1_2 = 0.5)
_math_constants(::Val{:b98_xc}, ::Type{Float32}) = (; _r1_8 = 0.125f0, _r1_4 = 0.25f0, _c1 = 0.2194041f0, _c2 = -0.9305257f0, _r1_2 = 0.5f0)
_math_constants(::Val{:b98_xc}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01", _r1_4 = big"2.5e-01", _c1 = big"2.194041046136074334279731332855673864219669117561981130786455881979569809668721e-01", _c2 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _r1_2 = big"5e-01")

@inline function _math_construct(::Val{:b98_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _r1_2, _r1_4) = _math_constants(Val(:b98_xc), _R)
    (; g_ex, g_opp, g_par) = _q
    _q1 = g_ex^2
    _q2 = g_par^2
    _q3 = _r1_2 * g_opp
    _q4 = _r1_4 * g_opp^2
    return MathLaplacian{:b98_xc, _T, _P}((; _q..., _q1, _q2, _q3, _q4), (; lda_c_pw = lda_c_pw(_P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathLaplacian{:b98_xc}, _s::MathChannel)
    _c = _f.components
    _R = _math_type(_s.n)
    (; _c1, _c2, _r1_4, _r1_8) = _math_constants(Val(:b98_xc), _R)
    (; _q1, _q2, c_ex, c_par, g_ex, g_par) = _f.params
    lapl_s = _s.lapl
    n_s = _s.n
    sigma_s = _s.sigma
    tau_s = _s.tau
    _v2 = _math_through(@inline((_u1) -> (_math_rpow(_u1, Val(4), Val(3)), _math_rpow(_u1, Val(-5), Val(3)), _math_rpow(_u1, Val(-8), Val(3)), _component_same(_c.lda_c_pw, _u1))), n_s)
    _v3 = _v2[1]
    _v4 = _v2[2]
    _v5 = _v2[3]
    _v6 = _v2[4]
    _v7 = tau_s * _v4 - _r1_8 * (sigma_s * _v5) - _r1_4 * (lapl_s * _v4)
    _v10 = _math_through(
        @inline(
            function (_u8)
                local curv_s = 1 - _c1 * _u8
                local _v9 = curv_s^2
                local gex_s = _math_poly(g_ex * fast_div(curv_s, fast_sqrt(1 + _q1 * _v9)), c_ex)
                local gpar_s = _math_poly(g_par * fast_div(curv_s, fast_sqrt(1 + _q2 * _v9)), c_par)
                return (gex_s, gpar_s)
            end
        ), _v7
    )
    gex_s = _v10[1]
    gpar_s = _v10[2]
    epar_s = (_component_channel_of(_s, _v6) * gpar_s) * (1 - _r1_8 * fast_div(fast_div(sigma_s, n_s), tau_s))
    curv_s = 1 - _c1 * _v7
    return (; energy = _c2 * (_v3 * gex_s), epar = epar_s, _same_lda_c_pw = _v6, curv = curv_s)
end

@inline function _math_total(_f::MathLaplacian{:b98_xc}, _p::MathPoint, _a, _b)
    _c = _f.components
    (; _q3, _q4, c_opp) = _f.params
    _same_lda_c_pw_a = _a._same_lda_c_pw
    _same_lda_c_pw_b = _b._same_lda_c_pw
    curv_a = _a.curv
    curv_b = _b.curv
    epar_a = _a.epar
    epar_b = _b.epar
    eopp = _component_opposite(_c.lda_c_pw, _p, _same_lda_c_pw_a, _same_lda_c_pw_b)
    _qav_ = curv_a + curv_b
    _v2 = _math_through(@inline((_u1) -> _math_poly(_q3 * fast_div(_u1, fast_sqrt(1 + _q4 * _u1^2)), c_opp)), _qav_)
    return epar_a + epar_b + eopp * _v2
end

@inline function _math_total(_f::MathLaplacian{:b98_xc}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    (; _q3, _q4, c_opp) = _f.params
    _same_lda_c_pw_a = _a._same_lda_c_pw
    curv_a = _a.curv
    epar_a = _a.epar
    eopp = _component_opposite(_c.lda_c_pw, _p, _same_lda_c_pw_a, _same_lda_c_pw_a)
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _qav_ = _u1 + _u1
                return _math_poly(_q3 * fast_div(_qav_, fast_sqrt(1 + _q4 * _qav_^2)), c_opp)
            end
        ), curv_a
    )
    return epar_a + epar_a + eopp * _v2
end

_math_shape(::MathLaplacian{:b98_xc}) = _ChannelsAndTotal()
kind(::MathLaplacian{:b98_xc}) = :exchange_correlation

_math_uses_tau(::MathLaplacian{:b98_xc}) = Val(true)

@inline function _math_exchange_terms(_f::MathLaplacian{:b98_xc, _T, _P}) where {_T, _P}
    (; a0) = _f.params
    return (AttenuatedExchange{:erf, _T}(a0, 0, 0),)
end
