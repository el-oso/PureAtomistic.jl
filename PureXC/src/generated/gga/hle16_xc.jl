# Written by gen/convert.jl from math/gga/hle16_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:hle16_xc}) = Val(:hle16_xc)
_math_density(::Val{:hle16_xc}) = 1.0e-14
_math_external(::Val{:hle16_xc}) = ()
_math_defaults(::Val{:hle16_xc}, ::Type{Float64}) = (; gos = 0.006, gss = 0.2, gx = 0.004, cop = (0.294538, 2.21187, -9.6109, 21.28605, -21.0026), css = (0.593885, -1.20146, 2.808705, -4.589615, 3.12399), cx = (1.3523, -0.64792375, 4.282025, -3.2862625, 2.8606875))
_math_defaults(::Val{:hle16_xc}, ::Type{Float32}) = (; gos = 0.006f0, gss = 0.2f0, gx = 0.004f0, cop = (0.294538f0, 2.21187f0, -9.6109f0, 21.28605f0, -21.0026f0), css = (0.593885f0, -1.20146f0, 2.808705f0, -4.589615f0, 3.12399f0), cx = (1.3523f0, -0.64792377f0, 4.282025f0, -3.2862625f0, 2.8606875f0))
_math_defaults(::Val{:hle16_xc}, ::Type{BigFloat}) = (; gos = big"0.006", gss = big"0.2", gx = big"0.004", cop = (big"0.294538", big"2.21187", big"-9.6109", big"21.28605", big"-21.0026"), css = (big"0.593885", big"-1.20146", big"2.808705", big"-4.589615", big"3.12399"), cx = (big"1.3523", big"-0.64792375", big"4.282025", big"-3.2862625", big"2.8606875"))
_math_constants(::Val{:hle16_xc}, ::Type{Float64}) = (; _c1 = -0.9305257363491001, _c2 = 1.5874010519681996, _r1_2 = 0.5)
_math_constants(::Val{:hle16_xc}, ::Type{Float32}) = (; _c1 = -0.9305257f0, _c2 = 1.587401f0, _r1_2 = 0.5f0)
_math_constants(::Val{:hle16_xc}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c2 = big"1.587401051968199474751705639272308260391493327899853009808285761825216505624223e+00", _r1_2 = big"5e-01")

@inline function _math_construct(::Val{:hle16_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _r1_2) = _math_constants(Val(:hle16_xc), _R)
    (; gos) = _q
    _q1 = _r1_2 * gos
    return MathGGA{:hle16_xc, _T, _P}((; _q..., _q1), (; lda_c_pw = lda_c_pw(_P)), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:hle16_xc}, _s::MathChannel)
    _c = _f.components
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:hle16_xc), _R)
    (; css, cx, gss, gx) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    _v2 = _math_through(@inline((_u1) -> (_math_rpow(_u1, Val(4), Val(3)), _math_rpow(_u1, Val(-8), Val(3)), _component_same(_c.lda_c_pw, _u1))), n_s)
    _v3 = _v2[1]
    _v4 = _v2[2]
    _v5 = _v2[3]
    _v7 = _math_through(
        @inline(
            function (_u6)
                local Fx_s = _math_poly(gx * fast_div(_u6, 1 + gx * _u6), cx)
                return (Fx_s, _math_poly(gss * fast_div(_u6, 1 + gss * _u6), css))
            end
        ), sigma_s * _v4
    )
    Fx_s = _v7[1]
    _v8 = _v7[2]
    ess_s = _component_channel_of(_s, _v5) * _v8
    return (; energy = _c1 * (_v3 * Fx_s), ess = ess_s, _same_lda_c_pw = _v5)
end

@inline function _math_total(_f::MathGGA{:hle16_xc}, _p::MathPoint, _a, _b)
    _c = _f.components
    (; _q1, cop) = _f.params
    _same_lda_c_pw_a = _a._same_lda_c_pw
    _same_lda_c_pw_b = _b._same_lda_c_pw
    ess_a = _a.ess
    ess_b = _b.ess
    n_a = _p.a.n
    n_b = _p.b.n
    sigma_a = _p.a.sigma
    sigma_b = _p.b.sigma
    eos = _component_opposite(_c.lda_c_pw, _p, _same_lda_c_pw_a, _same_lda_c_pw_b)
    _xav2_ = sigma_a * _math_rpow(n_a, Val(-8), Val(3)) + sigma_b * _math_rpow(n_b, Val(-8), Val(3))
    _v2 = _math_through(@inline((_u1) -> _math_poly(_q1 * fast_div(_u1, 1 + _q1 * _u1), cop)), _xav2_)
    return ess_a + ess_b + eos * _v2
end

@inline function _math_total(_f::MathGGA{:hle16_xc}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c2) = _math_constants(Val(:hle16_xc), _R)
    (; _q1, cop) = _f.params
    _same_lda_c_pw_a = _a._same_lda_c_pw
    ess_a = _a.ess
    n = _p.n
    sigma = _p.sigma
    eos = _component_opposite(_c.lda_c_pw, _p, _same_lda_c_pw_a, _same_lda_c_pw_a)
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _c2 * _u1
                local _xav2_ = _v2 + _v2
                return _math_poly(_q1 * fast_div(_xav2_, 1 + _q1 * _xav2_), cop)
            end
        ), sigma * _math_rpow(n, Val(-8), Val(3))
    )
    return ess_a + ess_a + eos * _v3
end

_math_shape(::MathGGA{:hle16_xc}) = _ChannelsAndTotal()
kind(::MathGGA{:hle16_xc}) = :exchange_correlation
