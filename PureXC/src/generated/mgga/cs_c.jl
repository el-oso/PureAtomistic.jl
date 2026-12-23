# Written by gen/convert.jl from math/mgga/cs_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:cs_c}) = Val(:cs_c)
_math_external(::Val{:cs_c}) = ()
_math_defaults(::Val{:cs_c}, ::Type{Float64}) = (; a = 0.04918, b = 0.132, c = 0.2533, d = 0.349)
_math_defaults(::Val{:cs_c}, ::Type{Float32}) = (; a = 0.04918f0, b = 0.132f0, c = 0.2533f0, d = 0.349f0)
_math_defaults(::Val{:cs_c}, ::Type{BigFloat}) = (; a = big"0.04918", b = big"0.132", c = big"0.2533", d = big"0.349")
_math_constants(::Val{:cs_c}, ::Type{Float64}) = (; _r1_8 = 0.125, _r1_4 = 0.25)
_math_constants(::Val{:cs_c}, ::Type{Float32}) = (; _r1_8 = 0.125f0, _r1_4 = 0.25f0)
_math_constants(::Val{:cs_c}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01", _r1_4 = big"2.5e-01")

@inline function _math_construct(::Val{:cs_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; a, b, c) = _q
    _q3 = -a
    _q2 = -c
    _q1 = 2 * b
    return MathLaplacian{:cs_c, _T, _P}((; _q..., _q3, _q2, _q1), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_total(_f::MathLaplacian{:cs_c}, _p::MathPoint, _a, _b)
    _R = _math_type(_p.n)
    (; _r1_8) = _math_constants(Val(:cs_c), _R)
    (; _q1, _q2, _q3, d) = _f.params
    _um = _p.z.um
    _up = _p.z.up
    lapl_a = _p.a.lapl
    lapl_b = _p.b.lapl
    n = _p.n
    n_a = _p.a.n
    n_b = _p.b.n
    sigma = _p.sigma
    tau_a = _p.a.tau
    tau_b = _p.b.tau
    v = fast_invcbrt(n)
    kin = n_a * tau_a + n_b * tau_b - _r1_8 * (n * fast_div(sigma, n)) + _r1_8 * (n_b * lapl_a + n_a * lapl_b)
    _v1 = fast_div(_up * _um, 1 + d * v) * (1 + _q1 * ((_math_exp(_q2 * v) * kin) * _math_rpow(n, Val(-8), Val(3))))
    return _q3 * (n * _v1)
end

@inline function _math_total(_f::MathLaplacian{:cs_c}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _r1_4, _r1_8) = _math_constants(Val(:cs_c), _R)
    (; _q1, _q2, _q3, d) = _f.params
    lapl = _p.lapl
    n = _p.n
    sigma = _p.sigma
    tau = _p.tau
    _v2 = _math_through(
        @inline(
            function (_u1)
                local v = fast_invcbrt(_u1)
                return (fast_inv(1 + d * v), _math_exp(_q2 * v), _math_rpow(_u1, Val(-8), Val(3)))
            end
        ), n
    )
    _v3 = _v2[1]
    _v4 = _v2[2]
    _v5 = _v2[3]
    _v6 = _r1_4 * (n * tau)
    _v7 = _r1_4 * (n * lapl)
    kin = _v6 + _v6 - _r1_8 * (n * fast_div(sigma, n)) + _r1_8 * (_v7 + _v7)
    return _q3 * (n * (_v3 * (1 + _q1 * ((_v4 * kin) * _v5))))
end

_math_shape(::MathLaplacian{:cs_c}) = _JointTotal()
kind(::MathLaplacian{:cs_c}) = :correlation

_math_uses_tau(::MathLaplacian{:cs_c}) = Val(true)
