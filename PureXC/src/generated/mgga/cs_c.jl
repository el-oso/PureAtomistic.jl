# Written by gen/convert.jl from math/mgga/cs_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:cs_c}) = Val(:cs_c)
_math_external(::Val{:cs_c}) = ()
_math_defaults(::Val{:cs_c}, ::Type{Float64}) = (; a = 0.04918, b = 0.132, c = 0.2533, d = 0.349)
_math_defaults(::Val{:cs_c}, ::Type{Float32}) = (; a = 0.04918f0, b = 0.132f0, c = 0.2533f0, d = 0.349f0)
_math_defaults(::Val{:cs_c}, ::Type{BigFloat}) = (; a = big"0.04918", b = big"0.132", c = big"0.2533", d = big"0.349")
_math_constants(::Val{:cs_c}, ::Type{Float64}) = (; _r1_8 = 0.125, _r1_2 = 0.5, _r1_16 = 0.0625)
_math_constants(::Val{:cs_c}, ::Type{Float32}) = (; _r1_8 = 0.125f0, _r1_2 = 0.5f0, _r1_16 = 0.0625f0)
_math_constants(::Val{:cs_c}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01", _r1_2 = big"5e-01", _r1_16 = big"6.25e-02")

@inline function _math_construct(::Val{:cs_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; a, b, c) = _q
    _q1 = -c
    _q3 = 2 * b
    _q2 = (-4) * a
    _q4 = -a
    return MathLaplacian{:cs_c, _T, _P}((; _q..., _q1, _q3, _q2, _q4), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_total(_f::MathLaplacian{:cs_c}, _p::MathPoint, _a, _b)
    _R = _math_type(_p.n)
    (; _r1_8) = _math_constants(Val(:cs_c), _R)
    (; _q1, _q2, _q3, d) = _f.params
    lapl_a = _p.a.lapl
    lapl_b = _p.b.lapl
    n = _p.n
    n_a = _p.a.n
    n_b = _p.b.n
    sigma = _p.sigma
    tau_a = _p.a.tau
    tau_b = _p.b.tau
    _v2 = _math_through(
        @inline(
            function (_u1)
                local ci = fast_invcbrt(_u1)
                local whole = fast_div(fast_inv(_u1), 1 + d * ci)
                local part = (whole * _math_exp(_q1 * ci)) * _math_rpow(_u1, Val(-8), Val(3))
                return (whole, part)
            end
        ), n
    )
    whole = _v2[1]
    part = _v2[2]
    kin = n_a * (tau_a + _r1_8 * lapl_b) + n_b * (tau_b + _r1_8 * lapl_a) - _r1_8 * sigma
    return _q2 * ((n_a * n_b) * (whole + _q3 * (part * kin)))
end

@inline function _math_total(_f::MathLaplacian{:cs_c}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _r1_16, _r1_2, _r1_8) = _math_constants(Val(:cs_c), _R)
    (; _q1, _q3, _q4, d) = _f.params
    lapl = _p.lapl
    n = _p.n
    sigma = _p.sigma
    tau = _p.tau
    _v2 = _math_through(
        @inline(
            function (_u1)
                local ci = fast_invcbrt(_u1)
                local whole = fast_div(fast_inv(_u1), 1 + d * ci)
                local part = (whole * _math_exp(_q1 * ci)) * _math_rpow(_u1, Val(-8), Val(3))
                return (_u1^2, whole, part)
            end
        ), n
    )
    _v3 = _v2[1]
    whole = _v2[2]
    part = _v2[3]
    kin = n * (_r1_2 * tau + _r1_16 * lapl) - _r1_8 * sigma
    return _q4 * (_v3 * (whole + _q3 * (part * kin)))
end

_math_shape(::MathLaplacian{:cs_c}) = _JointTotal()
kind(::MathLaplacian{:cs_c}) = :correlation

_math_uses_tau(::MathLaplacian{:cs_c}) = Val(true)
