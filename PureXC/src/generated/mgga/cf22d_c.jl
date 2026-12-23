# Written by gen/convert.jl from math/mgga/cf22d_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:cf22d_c}) = Val(:cf22d_c)
_math_external(::Val{:cf22d_c}) = ()
_math_defaults(::Val{:cf22d_c}, ::Type{Float64}) = (; aw = (0.873863376, 0.078066142, 6.576550257, -1.126030147, -3.244797887, -2.186090839, -3.489135041, 3.090689716, 3.866592474), bw = (0.828203832, -2.518707202, 10.436806314, 3.588267084, -5.789404145, 3.353560215, -2.432384384, -1.147183331, 2.991316045))
_math_defaults(::Val{:cf22d_c}, ::Type{Float32}) = (; aw = (0.8738634f0, 0.07806614f0, 6.5765505f0, -1.1260301f0, -3.244798f0, -2.186091f0, -3.489135f0, 3.0906897f0, 3.8665924f0), bw = (0.82820386f0, -2.5187073f0, 10.436807f0, 3.588267f0, -5.789404f0, 3.3535602f0, -2.4323845f0, -1.1471833f0, 2.991316f0))
_math_defaults(::Val{:cf22d_c}, ::Type{BigFloat}) = (; aw = (big"0.873863376", big"0.078066142", big"6.576550257", big"-1.126030147", big"-3.244797887", big"-2.186090839", big"-3.489135041", big"3.090689716", big"3.866592474"), bw = (big"0.828203832", big"-2.518707202", big"10.436806314", big"3.588267084", big"-5.789404145", big"3.353560215", big"-2.432384384", big"-1.147183331", big"2.991316045"))
_math_constants(::Val{:cf22d_c}, ::Type{Float64}) = (; _c1 = 2.871234000188192)
_math_constants(::Val{:cf22d_c}, ::Type{Float32}) = (; _c1 = 2.871234f0)
_math_constants(::Val{:cf22d_c}, ::Type{BigFloat}) = (; _c1 = big"2.871234000188191815942496659453719672231622385005915707808457531500921233204302e+00")

@inline function _math_construct(::Val{:cf22d_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathMGGA{:cf22d_c, _T, _P}(_q, (; lda_c_pw_mod = lda_c_pw_mod(_P), pbe_c = pbe_c(_P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_total(_f::MathMGGA{:cf22d_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:cf22d_c), _R)
    (; aw, bw) = _f.params
    n = _p.n
    tau = _p.tau
    _v1 = _c1 * _math_rpow(n, Val(5), Val(3))
    w = fast_div(_v1 - tau, _v1 + tau)
    _v2 = _component_per_particle(_c.lda_c_pw_mod, _p)
    return n * (_math_poly(w, aw) * _v2 + _math_poly(w, bw) * (_component_per_particle(_c.pbe_c, _p) - _v2))
end

@inline function _math_total(_f::MathMGGA{:cf22d_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:cf22d_c), _R)
    (; aw, bw) = _f.params
    n = _p.n
    tau = _p.tau
    _v1 = _c1 * _math_rpow(n, Val(5), Val(3))
    w = fast_div(_v1 - tau, _v1 + tau)
    _v2 = _component_per_particle(_c.lda_c_pw_mod, _p)
    return n * (_math_poly(w, aw) * _v2 + _math_poly(w, bw) * (_component_per_particle(_c.pbe_c, _p) - _v2))
end

_math_shape(::MathMGGA{:cf22d_c}) = _JointTotal()
kind(::MathMGGA{:cf22d_c}) = :correlation
