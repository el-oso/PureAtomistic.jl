# Written by gen/convert.jl from math/mgga/bc95_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:bc95_c}) = Val(:bc95_c)
_math_density(::Val{:bc95_c}) = 1.0e-14
_math_external(::Val{:bc95_c}) = ()
_math_defaults(::Val{:bc95_c}, ::Type{Float64}) = (; c_os = 0.0031, c_ss = 0.038)
_math_defaults(::Val{:bc95_c}, ::Type{Float32}) = (; c_os = 0.0031f0, c_ss = 0.038f0)
_math_defaults(::Val{:bc95_c}, ::Type{BigFloat}) = (; c_os = big"0.0031", c_ss = big"0.038")
_math_constants(::Val{:bc95_c}, ::Type{Float64}) = (; _r1_8 = 0.125, _c1 = 0.21940410461360743, _c2 = 3.174802103936399)
_math_constants(::Val{:bc95_c}, ::Type{Float32}) = (; _r1_8 = 0.125f0, _c1 = 0.2194041f0, _c2 = 3.174802f0)
_math_constants(::Val{:bc95_c}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01", _c1 = big"2.194041046136074334279731332855673864219669117561981130786455881979569809668721e-01", _c2 = big"3.174802103936398949503411278544616520782986655799706019616571523650433011248446e+00")

@inline function _math_construct(::Val{:bc95_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2) = _math_constants(Val(:bc95_c), _R)
    (; c_os) = _q
    _q1 = _c2 * c_os
    return MathMGGA{:bc95_c, _T, _P}((; _q..., _q1), (; lda_c_pw_mod = lda_c_pw_mod(_P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:bc95_c}, _s::MathChannel)
    _c = _f.components
    _R = _math_type(_s.n)
    (; _c1, _r1_8) = _math_constants(Val(:bc95_c), _R)
    (; c_ss) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    tau_s = _s.tau
    _v2 = _math_through(@inline((_u1) -> (_component_same(_c.lda_c_pw_mod, _u1), _math_rpow(_u1, Val(-5), Val(3)), _math_rpow(_u1, Val(-8), Val(3)))), n_s)
    _v3 = _v2[1]
    _v4 = _v2[2]
    _v5 = _v2[3]
    _epar_s_ = fast_div(_component_channel_of(_s, _v3) * ((tau_s - _r1_8 * fast_div(sigma_s, n_s)) * _v4), (1 + c_ss * (sigma_s * _v5))^2)
    epar_s = _c1 * _epar_s_
    return (; energy = nothing, epar = epar_s, _same_lda_c_pw_mod = _v3)
end

@inline function _math_total(_f::MathMGGA{:bc95_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    (; c_os) = _f.params
    _same_lda_c_pw_mod_a = _a._same_lda_c_pw_mod
    _same_lda_c_pw_mod_b = _b._same_lda_c_pw_mod
    epar_a = _a.epar
    epar_b = _b.epar
    n_a = _p.a.n
    n_b = _p.b.n
    sigma_a = _p.a.sigma
    sigma_b = _p.b.sigma
    eopp = fast_div(_component_opposite(_c.lda_c_pw_mod, _p, _same_lda_c_pw_mod_a, _same_lda_c_pw_mod_b), 1 + c_os * (sigma_a * _math_rpow(n_a, Val(-8), Val(3)) + sigma_b * _math_rpow(n_b, Val(-8), Val(3))))
    return epar_a + epar_b + eopp
end

@inline function _math_total(_f::MathMGGA{:bc95_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    (; _q1) = _f.params
    _same_lda_c_pw_mod_a = _a._same_lda_c_pw_mod
    epar_a = _a.epar
    n = _p.n
    sigma = _p.sigma
    eopp = fast_div(_component_opposite(_c.lda_c_pw_mod, _p, _same_lda_c_pw_mod_a, _same_lda_c_pw_mod_a), 1 + _q1 * (sigma * _math_rpow(n, Val(-8), Val(3))))
    return 2 * epar_a + eopp
end

_math_shape(::MathMGGA{:bc95_c}) = _ChannelsAndTotal()
kind(::MathMGGA{:bc95_c}) = :correlation
