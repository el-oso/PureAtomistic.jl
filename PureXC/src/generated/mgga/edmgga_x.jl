# Written by gen/convert.jl from math/mgga/edmgga_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:edmgga_x}) = Val(:edmgga_x)
_math_density(::Val{:edmgga_x}) = 1.0e-14
_math_external(::Val{:edmgga_x}) = ()
_math_defaults(::Val{:edmgga_x}, ::Type{Float64}) = (; a = 0.704, mu = 0.21)
_math_defaults(::Val{:edmgga_x}, ::Type{Float32}) = (; a = 0.704f0, mu = 0.21f0)
_math_defaults(::Val{:edmgga_x}, ::Type{BigFloat}) = (; a = big"0.704", mu = big"0.21")
_math_constants(::Val{:edmgga_x}, ::Type{Float64}) = (; _r1_8 = 0.125, _r1_4 = 0.25, _c1 = 0.21940410461360743, c1 = 0.7869701128889899, c2 = 0.21302988711101017, _c4 = 0.9305257363491001, _c5 = -0.3692793831910112, _c6 = 1.5295299225454604, _c7 = 0.09076346560505948, _c8 = 2.339461783961922, kap = 0.09834)
_math_constants(::Val{:edmgga_x}, ::Type{Float32}) = (; _r1_8 = 0.125f0, _r1_4 = 0.25f0, _c1 = 0.2194041f0, c1 = 0.78697014f0, c2 = 0.21302989f0, _c4 = 0.9305257f0, _c5 = -0.36927938f0, _c6 = 1.5295299f0, _c7 = 0.090763465f0, _c8 = 2.3394618f0, kap = 0.09834f0)
_math_constants(::Val{:edmgga_x}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01", _r1_4 = big"2.5e-01", _c1 = big"2.194041046136074334279731332855673864219669117561981130786455881979569809668721e-01", c1 = big"7.869701128889898273858060290381621024865255050464959898752689586384417358311566e-01", c2 = big"2.130298871110101726141939709618378975134744949535040101247310413615582641688391e-01", _c4 = big"9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c5 = big"-3.692793831910112029421150163404181338911600603445055185309878803416749783056974e-01", _c6 = big"1.529529922545460384489772481934541736593906319211744101413838832207827248075433e+00", _c7 = big"9.076346560505947613605546176799271666426720023740677106456008363635737570224849e-02", _c8 = big"2.339461783961922042982990459229902491333617637271891111446127259548455069017897e+00", kap = big"0.09834")

@inline function _math_construct(::Val{:edmgga_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c6, _c7, _c8, c2, kap) = _math_constants(Val(:edmgga_x), _R)
    (; a, mu) = _q
    _q1 = a^2
    _c3_p = c2 * sqrt(2 * a) / _c6
    _c4_p = (_c7 * a / _c8 - kap * mu) / ((_c7 * a / _c8) * _c3_p)
    return MathLaplacian{:edmgga_x, _T, _P}((; _q..., _q1, _c3_p, _c4_p), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathLaplacian{:edmgga_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _r1_4, _r1_8) = _math_constants(Val(:edmgga_x), _R)
    (; _q1, a) = _f.params
    lapl_s = _s.lapl
    n_s = _s.n
    sigma_s = _s.sigma
    tau_s = _s.tau
    X_s = _math_through(
        @inline(
            function (_u1)
                local Q_s = 1 - _c1 * _u1
                local yq_s = a * Q_s
                local wq_s = _math_abs(yq_s) + fast_sqrt(1 + _q1 * Q_s^2)
                local X_s = _math_select(_math_lt(yq_s, 0), fast_inv(wq_s), wq_s)
                return X_s
            end
        ), (tau_s - _r1_8 * fast_div(sigma_s, n_s) - _r1_4 * lapl_s) * _math_rpow(n_s, Val(-5), Val(3))
    )
    return (; energy = nothing, X = X_s)
end

@inline function _math_total(_f::MathLaplacian{:edmgga_x}, _p::MathPoint, _a, _b)
    _R = _math_type(_p.n)
    (; _c4, c1, c2) = _math_constants(Val(:edmgga_x), _R)
    (; _c3_p, _c4_p) = _f.params
    X_a = _a.X
    X_b = _b.X
    n_a = _p.a.n
    n_b = _p.b.n
    _v2 = _math_through(@inline((_u1) -> fast_div(_u1, 1 + _c3_p * (fast_sqrt(_u1) * fast_asinh(_c4_p * (-1 + _u1))))), X_a)
    Fup = c1 + c2 * _v2
    _v4 = _math_through(@inline((_u3) -> fast_div(_u3, 1 + _c3_p * (fast_sqrt(_u3) * fast_asinh(_c4_p * (-1 + _u3))))), X_b)
    Fdn = c1 + c2 * _v4
    return -_c4 * (_math_rpow(n_a, Val(4), Val(3)) * Fup) - _c4 * (_math_rpow(n_b, Val(4), Val(3)) * Fdn)
end

@inline function _math_total(_f::MathLaplacian{:edmgga_x}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _c5, c1, c2) = _math_constants(Val(:edmgga_x), _R)
    (; _c3_p, _c4_p) = _f.params
    X_a = _a.X
    n = _p.n
    _v2 = _math_through(@inline((_u1) -> fast_div(_u1, 1 + _c3_p * (fast_sqrt(_u1) * fast_asinh(_c4_p * (-1 + _u1))))), X_a)
    Fup = c1 + c2 * _v2
    _v3 = _c5 * (_math_rpow(n, Val(4), Val(3)) * Fup)
    return _v3 + _v3
end

_math_shape(::MathLaplacian{:edmgga_x}) = _ChannelsAndTotal()
kind(::MathLaplacian{:edmgga_x}) = :exchange

_math_uses_tau(::MathLaplacian{:edmgga_x}) = Val(true)
