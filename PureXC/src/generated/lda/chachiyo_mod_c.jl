# Written by gen/convert.jl from math/lda/chachiyo_mod_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:chachiyo_mod_c}) = Val(:chachiyo_mod_c)
_math_density(::Val{:chachiyo_mod_c}) = 1.0e-14
_math_external(::Val{:chachiyo_mod_c}) = ()
_math_defaults(::Val{:chachiyo_mod_c}, ::Type{Float64}) = (; a0 = -0.01554535, a1 = -0.007772675, b0 = 20.4562557, b1 = 27.4203609, c0 = 20.4562557, c1 = 27.4203609)
_math_defaults(::Val{:chachiyo_mod_c}, ::Type{Float32}) = (; a0 = -0.01554535f0, a1 = -0.007772675f0, b0 = 20.456255f0, b1 = 27.42036f0, c0 = 20.456255f0, c1 = 27.42036f0)
_math_defaults(::Val{:chachiyo_mod_c}, ::Type{BigFloat}) = (; a0 = big"-0.01554535", a1 = big"-0.007772675", b0 = big"20.4562557", b1 = big"27.4203609", c0 = big"20.4562557", c1 = big"27.4203609")
_math_file(::Val{:karasiev_mod_c}) = Val(:chachiyo_mod_c)
_math_density(::Val{:karasiev_mod_c}) = 1.0e-14
_math_external(::Val{:karasiev_mod_c}) = ()
_math_defaults(::Val{:karasiev_mod_c}, ::Type{Float64}) = (; a0 = -0.01554535, a1 = -0.007772675, b0 = 21.7392245, b1 = 28.3559732, c0 = 20.4562557, c1 = 27.4203609)
_math_defaults(::Val{:karasiev_mod_c}, ::Type{Float32}) = (; a0 = -0.01554535f0, a1 = -0.007772675f0, b0 = 21.739225f0, b1 = 28.355972f0, c0 = 20.456255f0, c1 = 27.42036f0)
_math_defaults(::Val{:karasiev_mod_c}, ::Type{BigFloat}) = (; a0 = big"-0.01554535", a1 = big"-0.007772675", b0 = big"21.7392245", b1 = big"28.3559732", c0 = big"20.4562557", c1 = big"27.4203609")
_math_constants(::Val{:chachiyo_mod_c}, ::Type{Float64}) = (; _r1_8 = 0.125, _c1 = 0.6203504908994, _c2 = 0.38483473155912656)
_math_constants(::Val{:chachiyo_mod_c}, ::Type{Float32}) = (; _r1_8 = 0.125f0, _c1 = 0.6203505f0, _c2 = 0.38483474f0)
_math_constants(::Val{:chachiyo_mod_c}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01", _c1 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01", _c2 = big"3.848347315591265829009327763367651103887188962429795909707867343141382089439326e-01")

@inline function _math_construct(::Val{:chachiyo_mod_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1, _c2) = _math_constants(Val(:chachiyo_mod_c), _R)
    (; b0, b1, c0, c1) = _q
    _q1 = b0 / _c1
    _q2 = c0 / _c2
    _q3 = b1 / _c1
    _q4 = c1 / _c2
    return MathLDA{:chachiyo_mod_c, _T, _P}((; _q..., _q1, _q2, _q3, _q4), (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:chachiyo_mod_c}, _p::MathPoint, _a, _b)
    _R = _math_type(_p.n)
    (; _r1_8) = _math_constants(Val(:chachiyo_mod_c), _R)
    (; _q1, _q2, _q3, _q4, a0, a1) = _f.params
    _n = _p.n
    _z = _p.z
    _v4 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_cbrt(_u1)
                local _v3 = _math_rpow(_u1, Val(2), Val(3))
                local _e0_ = fast_log1p(_q1 * _v2 + _q2 * _v3)
                local _e1_ = fast_log1p(_q3 * _v2 + _q4 * _v3)
                local e1 = a1 * _e1_
                return (_e0_, e1 - a0 * _e0_)
            end
        ), _n
    )
    _e0_ = _v4[1]
    _v5 = _v4[2]
    e0 = a0 * _e0_
    _v7 = _math_through(
        @inline(
            function (_u6)
                local _u6_upf = _u6.upf
                local _u6_umf = _u6.umf
                local _g_ = _math_rpow(_u6_upf, Val(2), Val(3)) + _math_rpow(_u6_umf, Val(2), Val(3))
                return _g_^3
            end
        ), _z
    )
    return _n * (e0 + 2 * (_v5 * (1 - _r1_8 * _v7)))
end

@inline function _math_total(_f::MathLDA{:chachiyo_mod_c}, _p::_MathRestricted, _a, _b)
    (; _q1, _q2, a0) = _f.params
    _n = _p.n
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _e0_ = fast_log1p(_q1 * fast_cbrt(_u1) + _q2 * _math_rpow(_u1, Val(2), Val(3)))
                return _u1 * _e0_
            end
        ), _n
    )
    return a0 * _v2
end

_math_shape(::MathLDA{:chachiyo_mod_c}) = _JointTotal()
kind(::MathLDA{:chachiyo_mod_c}) = :correlation
