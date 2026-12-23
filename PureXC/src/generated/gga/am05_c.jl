# Written by gen/convert.jl from math/gga/am05_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:am05_c}) = Val(:am05_c)
_math_density(::Val{:am05_c}) = 1.0e-14
_math_external(::Val{:am05_c}) = ()
_math_defaults(::Val{:am05_c}, ::Type{Float64}) = (; ax = 2.804, gc = 0.8098)
_math_defaults(::Val{:am05_c}, ::Type{Float32}) = (; ax = 2.804f0, gc = 0.8098f0)
_math_defaults(::Val{:am05_c}, ::Type{BigFloat}) = (; ax = big"2.804", gc = big"0.8098")
_math_constants(::Val{:am05_c}, ::Type{Float64}) = (; _r1_2 = 0.5, _c1 = 0.016455307846020558)
_math_constants(::Val{:am05_c}, ::Type{Float32}) = (; _r1_2 = 0.5f0, _c1 = 0.016455308f0)
_math_constants(::Val{:am05_c}, ::Type{BigFloat}) = (; _r1_2 = big"5e-01", _c1 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02")

@inline function _math_construct(::Val{:am05_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1) = _math_constants(Val(:am05_c), _R)
    (; ax) = _q
    _q1 = _c1 * ax
    return MathGGA{:am05_c, _T, _P}((; _q..., _q1), (; lda_c_pw_mod = lda_c_pw_mod(_P)), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:am05_c}, _s::MathChannel)
    (; _q1, gc) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    X_s = fast_inv(1 + _q1 * (sigma_s * _math_rpow(n_s, Val(-8), Val(3))))
    H_s = X_s + gc * (1 - X_s)
    return (; energy = nothing, H = H_s)
end

@inline function _math_total(_f::MathGGA{:am05_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _r1_2) = _math_constants(Val(:am05_c), _R)
    H_a = _a.H
    H_b = _b.H
    _um = _p.z.um
    _up = _p.z.up
    n = _p.n
    _Hav_ = _up * H_a + _um * H_b
    return _r1_2 * (n * (_component_per_particle(_c.lda_c_pw_mod, _p) * _Hav_))
end

@inline function _math_total(_f::MathGGA{:am05_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _r1_2) = _math_constants(Val(:am05_c), _R)
    H_a = _a.H
    n = _p.n
    _Hav_ = H_a + H_a
    return _r1_2 * (n * (_component_per_particle(_c.lda_c_pw_mod, _p) * _Hav_))
end

_math_shape(::MathGGA{:am05_c}) = _ChannelsAndTotal()
kind(::MathGGA{:am05_c}) = :correlation
