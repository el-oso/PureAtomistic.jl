# Written by gen/convert.jl from math/mgga/revtm_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:revtm_c}) = Val(:revtm_c)
_math_density(::Val{:revtm_c}) = 1.0e-13
_math_external(::Val{:revtm_c}) = ()
_math_defaults(::Val{:revtm_c}, ::Type{Float64}) = (; d = 2.8, c = (0.0, 0.1, 0.32, 0.0))
_math_defaults(::Val{:revtm_c}, ::Type{Float32}) = (; d = 2.8f0, c = (0.0f0, 0.1f0, 0.32f0, 0.0f0))
_math_defaults(::Val{:revtm_c}, ::Type{BigFloat}) = (; d = big"2.8", c = (big"0.0", big"0.1", big"0.32", big"0.0"))
_math_constants(::Val{:revtm_c}, ::Type{Float64}) = (; _c1 = 0.0522423459704672, _r1_8 = 0.125, _r1_16 = 0.0625, _c2 = 0.1044846919409344, _r1_2 = 0.5)
_math_constants(::Val{:revtm_c}, ::Type{Float32}) = (; _c1 = 0.052242346f0, _r1_8 = 0.125f0, _r1_16 = 0.0625f0, _c2 = 0.10448469f0, _r1_2 = 0.5f0)
_math_constants(::Val{:revtm_c}, ::Type{BigFloat}) = (; _c1 = big"5.224234597046719913553601163733997961414712011332225723472019642135741702738118e-02", _r1_8 = big"1.25e-01", _r1_16 = big"6.25e-02", _c2 = big"1.044846919409343982710720232746799592282942402266445144694403928427148340547624e-01", _r1_2 = big"5e-01")

@inline function _math_construct(::Val{:revtm_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; c) = _q
    _q1 = _math_poly(0, c)
    return MathMGGA{:revtm_c, _T, _P}((; _q..., _q1), (; regtpss_c = _math_build(Val(:regtpss_c), _P, _P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:revtm_c}, _s::MathChannel)
    _c = _f.components
    return (; energy = nothing, regtpss_c = _component_channel(_c.regtpss_c, _s))
end

@inline function _math_total(_f::MathMGGA{:revtm_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1, _r1_8) = _math_constants(Val(:revtm_c), _R)
    (; c, d) = _f.params
    _z = _p.z
    n = _p.n
    n_a = _p.a.n
    n_b = _p.b.n
    regtpss_c_a = _a.regtpss_c
    regtpss_c_b = _b.regtpss_c
    sigma = _p.sigma
    sigma_a = _p.a.sigma
    sigma_ab = _p.sigma_ab
    sigma_b = _p.b.sigma
    tau = _p.tau
    _v1 = _component_per_particle(_c.regtpss_c, _p)
    _v3 = _math_through(
        @inline(
            function (_u2)
                local _u2_zeta = _u2.zeta
                local _u2_upf = _u2.upf
                local _u2_umf = _u2.umf
                return (_math_poly(_u2_zeta^2, c), _math_rpow(_u2_upf, Val(-4), Val(3)) + _math_rpow(_u2_umf, Val(-4), Val(3)))
            end
        ), _z
    )
    _v4 = _v3[1]
    _v5 = _v3[2]
    _xi2_ = (n_b^2 * sigma_a - 2 * ((n_a * n_b) * sigma_ab) + n_a^2 * sigma_b) * _math_rpow(n, Val(-14), Val(3))
    C0 = fast_div(_v4, _math_ipow(1 + _c1 * (_xi2_ * _v5), Val(4)))
    zw = _math_min(_r1_8 * fast_div(fast_div(sigma, n), tau), 1)
    _v6 = zw^2
    epar = fast_div(_math_max(regtpss_c_a, n_a * _v1) + _math_max(regtpss_c_b, n_b * _v1), n)
    erev = _v1 * (1 + C0 * _v6) - ((1 + C0) * _v6) * epar
    return n * (erev * (1 + d * (erev * zw^3)))
end

@inline function _math_total(_f::MathMGGA{:revtm_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c2, _r1_16, _r1_2, _r1_8) = _math_constants(Val(:revtm_c), _R)
    (; _q1, d) = _f.params
    n = _p.n
    regtpss_c_a = _a.regtpss_c
    sigma = _p.sigma
    tau = _p.tau
    _v1 = _component_per_particle(_c.regtpss_c, _p)
    _v2 = n^2 * sigma
    _v3 = _r1_16 * _v2
    _xi2_ = (_v3 - _r1_8 * _v2 + _v3) * _math_rpow(n, Val(-14), Val(3))
    xi2 = _c2 * _xi2_
    _C0_ = fast_inv(_math_ipow(1 + xi2, Val(4)))
    zw = _math_min(_r1_8 * fast_div(fast_div(sigma, n), tau), 1)
    _v4 = zw^2
    C0 = _q1 * _C0_
    _v5 = _math_max(regtpss_c_a, _r1_2 * (n * _v1))
    epar = fast_div(_v5 + _v5, n)
    erev = _v1 * (1 + _q1 * (_C0_ * _v4)) - ((1 + C0) * _v4) * epar
    return n * (erev * (1 + d * (erev * zw^3)))
end

_math_shape(::MathMGGA{:revtm_c}) = _ChannelsAndTotal()
kind(::MathMGGA{:revtm_c}) = :correlation
