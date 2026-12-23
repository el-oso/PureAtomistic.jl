# Written by gen/convert.jl from math/mgga/m11_l_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:m11_l_c}) = Val(:m11_l_c)
_math_external(::Val{:m11_l_c}) = ()
_math_defaults(::Val{:m11_l_c}, ::Type{Float64}) = (; a = (1.0, 0.0, 2.75088, -15.62287, 9.363381, 21.41024, -14.24975, -11.34712, 10.22365, 0.0, 0.0, 0.0), b = (1.0, -9.08206, 6.134682, -13.33216, -14.64115, 17.13143, 2.480738, -10.07036, -0.1117521, 0.0, 0.0, 0.0))
_math_defaults(::Val{:m11_l_c}, ::Type{Float32}) = (; a = (1.0f0, 0.0f0, 2.75088f0, -15.62287f0, 9.363381f0, 21.41024f0, -14.24975f0, -11.34712f0, 10.22365f0, 0.0f0, 0.0f0, 0.0f0), b = (1.0f0, -9.08206f0, 6.134682f0, -13.33216f0, -14.64115f0, 17.13143f0, 2.480738f0, -10.07036f0, -0.1117521f0, 0.0f0, 0.0f0, 0.0f0))
_math_defaults(::Val{:m11_l_c}, ::Type{BigFloat}) = (; a = (big"1.000000e+00", big"0.000000e+00", big"2.750880e+00", big"-1.562287e+01", big"9.363381e+00", big"2.141024e+01", big"-1.424975e+01", big"-1.134712e+01", big"1.022365e+01", big"0.000000e+00", big"0.000000e+00", big"0.000000e+00"), b = (big"1.000000e+00", big"-9.082060e+00", big"6.134682e+00", big"-1.333216e+01", big"-1.464115e+01", big"1.713143e+01", big"2.480738e+00", big"-1.007036e+01", big"-1.117521e-01", big"0.000000e+00", big"0.000000e+00", big"0.000000e+00"))
_math_constants(::Val{:m11_l_c}, ::Type{Float64}) = (; _c1 = 2.871234000188192)
_math_constants(::Val{:m11_l_c}, ::Type{Float32}) = (; _c1 = 2.871234f0)
_math_constants(::Val{:m11_l_c}, ::Type{BigFloat}) = (; _c1 = big"2.871234000188191815942496659453719672231622385005915707808457531500921233204302e+00")

@inline function _math_construct(::Val{:m11_l_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathMGGA{:m11_l_c, _T, _P}(_q, (; lda_c_pw_mod = lda_c_pw_mod(_P), pbe_c = pbe_c(_P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_total(_f::MathMGGA{:m11_l_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:m11_l_c), _R)
    (; a, b) = _f.params
    n = _p.n
    tau = _p.tau
    _v1 = _component_per_particle(_c.lda_c_pw_mod, _p)
    _v2 = _c1 * _math_rpow(n, Val(5), Val(3))
    w = fast_div(_v2 - tau, _v2 + tau)
    return n * (_v1 * _math_poly(w, a) + (_component_per_particle(_c.pbe_c, _p) - _v1) * _math_poly(w, b))
end

@inline function _math_total(_f::MathMGGA{:m11_l_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:m11_l_c), _R)
    (; a, b) = _f.params
    n = _p.n
    tau = _p.tau
    _v1 = _component_per_particle(_c.lda_c_pw_mod, _p)
    _v2 = _c1 * _math_rpow(n, Val(5), Val(3))
    w = fast_div(_v2 - tau, _v2 + tau)
    return n * (_v1 * _math_poly(w, a) + (_component_per_particle(_c.pbe_c, _p) - _v1) * _math_poly(w, b))
end

_math_shape(::MathMGGA{:m11_l_c}) = _JointTotal()
kind(::MathMGGA{:m11_l_c}) = :correlation
