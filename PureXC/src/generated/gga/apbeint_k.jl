# Written by gen/convert.jl from math/gga/apbeint_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:apbeint_k}) = Val(:apbeint_k)
_math_external(::Val{:apbeint_k}) = ()
_math_defaults(::Val{:apbeint_k}, ::Type{Float64}) = (; a = 1.6666666666666667, kappa = 0.804, mu_apbe = 0.23899, mu_ge = 0.18518518518518517)
_math_defaults(::Val{:apbeint_k}, ::Type{Float32}) = (; a = 1.6666666f0, kappa = 0.804f0, mu_apbe = 0.23899f0, mu_ge = 0.18518518f0)
_math_defaults(::Val{:apbeint_k}, ::Type{BigFloat}) = (; a = big"1.666666666666666666666666666666666666666666666666666666666666666666666666666661e+00", kappa = big"0.8040", mu_apbe = big"0.23899", mu_ge = big"1.851851851851851851851851851851851851851851851851851851851851851851851851851855e-01")
_math_file(::Val{:revapbeint_k}) = Val(:apbeint_k)
_math_external(::Val{:revapbeint_k}) = ()
_math_defaults(::Val{:revapbeint_k}, ::Type{Float64}) = (; a = 1.6666666666666667, kappa = 1.245, mu_apbe = 0.23899, mu_ge = 0.18518518518518517)
_math_defaults(::Val{:revapbeint_k}, ::Type{Float32}) = (; a = 1.6666666f0, kappa = 1.245f0, mu_apbe = 0.23899f0, mu_ge = 0.18518518f0)
_math_defaults(::Val{:revapbeint_k}, ::Type{BigFloat}) = (; a = big"1.666666666666666666666666666666666666666666666666666666666666666666666666666661e+00", kappa = big"1.245", mu_apbe = big"0.23899", mu_ge = big"1.851851851851851851851851851851851851851851851851851851851851851851851851851855e-01")
_math_constants(::Val{:apbeint_k}, ::Type{Float64}) = (; _c1 = 4.557799872345597, _c2 = 0.016455307846020558)
_math_constants(::Val{:apbeint_k}, ::Type{Float32}) = (; _c1 = 4.5578f0, _c2 = 0.016455308f0)
_math_constants(::Val{:apbeint_k}, ::Type{BigFloat}) = (; _c1 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c2 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02")

@inline function _math_construct(::Val{:apbeint_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2) = _math_constants(Val(:apbeint_k), _R)
    (; a, kappa, mu_apbe, mu_ge) = _q
    _q4 = 1 + kappa
    _q1 = _c2 * ((mu_apbe - mu_ge) * a)
    _q2 = _c2 * a
    _q3 = _c2 / kappa
    return MathGGA{:apbeint_k, _T, _P}((; _q..., _q4, _q1, _q2, _q3), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:apbeint_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:apbeint_k), _R)
    (; _q1, _q2, _q3, _q4, kappa, mu_ge) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v2 = _math_through(
        @inline(
            function (_u1)
                local mu_s2 = mu_ge + _q1 * fast_div(_u1, 1 + _q2 * _u1)
                return fast_inv(1 + _q3 * (mu_s2 * _u1))
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    return (; energy = _c1 * (_math_rpow(_n_s, Val(5), Val(3)) * (_q4 - kappa * _v2)))
end

_math_shape(::MathGGA{:apbeint_k}) = _ChannelSum()
kind(::MathGGA{:apbeint_k}) = :kinetic
