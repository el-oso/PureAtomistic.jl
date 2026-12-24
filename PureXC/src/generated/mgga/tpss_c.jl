# Written by gen/convert.jl from math/mgga/tpss_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:tpss_c}) = Val(:tpss_c)
_math_external(::Val{:tpss_c}) = ()
_math_defaults(::Val{:tpss_c}, ::Type{Float64}) = (; beta = 0.06672455060314922, c0 = 0.53, c1 = 0.87, c2 = 0.5, c3 = 2.26, d = 2.8)
_math_defaults(::Val{:tpss_c}, ::Type{Float32}) = (; beta = 0.06672455f0, c0 = 0.53f0, c1 = 0.87f0, c2 = 0.5f0, c3 = 2.26f0, d = 2.8f0)
_math_defaults(::Val{:tpss_c}, ::Type{BigFloat}) = (; beta = big"0.06672455060314922", c0 = big"0.53", c1 = big"0.87", c2 = big"0.50", c3 = big"2.26", d = big"2.8")
_math_file(::Val{:tpss_gaussian_c}) = Val(:tpss_c)
_math_external(::Val{:tpss_gaussian_c}) = ()
_math_defaults(::Val{:tpss_gaussian_c}, ::Type{Float64}) = (; beta = 0.0667263212, c0 = 0.53, c1 = 0.87, c2 = 0.5, c3 = 2.26, d = 2.8)
_math_defaults(::Val{:tpss_gaussian_c}, ::Type{Float32}) = (; beta = 0.06672632f0, c0 = 0.53f0, c1 = 0.87f0, c2 = 0.5f0, c3 = 2.26f0, d = 2.8f0)
_math_defaults(::Val{:tpss_gaussian_c}, ::Type{BigFloat}) = (; beta = big"6.672632120000000000000000000000000000000000000000000000000000000000000000000013e-02", c0 = big"0.53", c1 = big"0.87", c2 = big"0.50", c3 = big"2.26", d = big"2.8")
_math_constants(::Val{:tpss_c}, ::Type{Float64}) = (; _c1 = 0.0130605864926168, _r1_8 = 0.125, _r1_4 = 0.25, _r1_2 = 0.5, _c2 = 0.0261211729852336)
_math_constants(::Val{:tpss_c}, ::Type{Float32}) = (; _c1 = 0.0130605865f0, _r1_8 = 0.125f0, _r1_4 = 0.25f0, _r1_2 = 0.5f0, _c2 = 0.026121173f0)
_math_constants(::Val{:tpss_c}, ::Type{BigFloat}) = (; _c1 = big"1.306058649261679978388400290933499490353678002833056430868004910533935425684529e-02", _r1_8 = big"1.25e-01", _r1_4 = big"2.5e-01", _r1_2 = big"5e-01", _c2 = big"2.612117298523359956776800581866998980707356005666112861736009821067870851369059e-02")

@inline function _math_construct(::Val{:tpss_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; beta) = _q
    return MathMGGA{:tpss_c, _T, _P}(_q, (; pbe = _math_build(Val(:pbe_c), _P, _P, (; beta = beta))), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:tpss_c}, _s::MathChannel)
    _c = _f.components
    return (; energy = nothing, pbe = _component_channel(_c.pbe, _s))
end

@inline function _math_total(_f::MathMGGA{:tpss_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1, _r1_8) = _math_constants(Val(:tpss_c), _R)
    (; c0, c1, c2, c3, d) = _f.params
    _z = _p.z
    n = _p.n
    n_a = _p.a.n
    n_b = _p.b.n
    pbe_a = _a.pbe
    pbe_b = _b.pbe
    sigma = _p.sigma
    sigma_a = _p.a.sigma
    sigma_ab = _p.sigma_ab
    sigma_b = _p.b.sigma
    tau = _p.tau
    _v1 = _component_per_particle(_c.pbe, _p)
    _v3 = _math_through(
        @inline(
            function (_u2)
                local _u2_zeta = _u2.zeta
                local _u2_um = _u2.um
                local _u2_up = _u2.up
                local _u2_upf = _u2.upf
                local _u2_umf = _u2.umf
                return (_math_poly(_u2_zeta^2, (c0, c1, c2, c3)), _u2_um^2, _u2_up^2, _u2_up * _u2_um, _math_rpow(_u2_upf, Val(-4), Val(3)) + _math_rpow(_u2_umf, Val(-4), Val(3)))
            end
        ), _z
    )
    _v4 = _v3[1]
    _v5 = _v3[2]
    _v6 = _v3[3]
    _v7 = _v3[4]
    _v8 = _v3[5]
    _xi2_ = (_v5 * sigma_a + _v6 * sigma_b - 2 * (_v7 * sigma_ab)) * _math_rpow(n, Val(-8), Val(3))
    C = fast_div(_v4, _math_ipow(1 + _c1 * (_xi2_ * _v8), Val(4)))
    z = _math_min(_r1_8 * fast_div(fast_div(sigma, n), tau), 1)
    _v9 = z^2
    e_a = _math_max(pbe_a, n_a * _v1)
    e_b = _math_max(pbe_b, n_b * _v1)
    e_pkzb = _v1 * (1 + C * _v9) - fast_div(((1 + C) * _v9) * (e_a + e_b), n)
    return n * (e_pkzb * (1 + d * (e_pkzb * z^3)))
end

@inline function _math_total(_f::MathMGGA{:tpss_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c2, _r1_2, _r1_4, _r1_8) = _math_constants(Val(:tpss_c), _R)
    (; c0, d) = _f.params
    n = _p.n
    pbe_a = _a.pbe
    sigma = _p.sigma
    tau = _p.tau
    _v1 = _component_per_particle(_c.pbe, _p)
    _v2 = _r1_4 * sigma
    _xi2_ = (_v2 + _v2 - _r1_2 * sigma) * _math_rpow(n, Val(-8), Val(3))
    xi2 = _c2 * _xi2_
    _C_ = fast_inv(_math_ipow(1 + xi2, Val(4)))
    z = _math_min(_r1_8 * fast_div(fast_div(sigma, n), tau), 1)
    _v3 = z^2
    C = c0 * _C_
    e_a = _math_max(pbe_a, _r1_2 * (n * _v1))
    e_pkzb = _v1 * (1 + c0 * (_C_ * _v3)) - fast_div(((1 + C) * _v3) * (e_a + e_a), n)
    return n * (e_pkzb * (1 + d * (e_pkzb * z^3)))
end

_math_shape(::MathMGGA{:tpss_c}) = _ChannelsAndTotal()
kind(::MathMGGA{:tpss_c}) = :correlation
