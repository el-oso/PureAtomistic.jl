# Written by gen/convert.jl from math/lda/chachiyo_lda_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:chachiyo_lda_c}) = Val(:chachiyo_lda_c)
_math_external(::Val{:chachiyo_lda_c}) = ()
_math_defaults(::Val{:chachiyo_lda_c}, ::Type{Float64}) = (; a0 = -0.01554535, a1 = -0.007772675, b0 = 20.4562557, b1 = 27.4203609, c0 = 20.4562557, c1 = 27.4203609)
_math_defaults(::Val{:chachiyo_lda_c}, ::Type{Float32}) = (; a0 = -0.01554535f0, a1 = -0.007772675f0, b0 = 20.456255f0, b1 = 27.42036f0, c0 = 20.456255f0, c1 = 27.42036f0)
_math_defaults(::Val{:chachiyo_lda_c}, ::Type{BigFloat}) = (; a0 = big"-0.01554535", a1 = big"-0.007772675", b0 = big"20.4562557", b1 = big"27.4203609", c0 = big"20.4562557", c1 = big"27.4203609")
_math_file(::Val{:karasiev_c}) = Val(:chachiyo_lda_c)
_math_external(::Val{:karasiev_c}) = ()
_math_defaults(::Val{:karasiev_c}, ::Type{Float64}) = (; a0 = -0.01554535, a1 = -0.007772675, b0 = 21.7392245, b1 = 28.3559732, c0 = 20.4562557, c1 = 27.4203609)
_math_defaults(::Val{:karasiev_c}, ::Type{Float32}) = (; a0 = -0.01554535f0, a1 = -0.007772675f0, b0 = 21.739225f0, b1 = 28.355972f0, c0 = 20.456255f0, c1 = 27.42036f0)
_math_defaults(::Val{:karasiev_c}, ::Type{BigFloat}) = (; a0 = big"-0.01554535", a1 = big"-0.007772675", b0 = big"21.7392245", b1 = big"28.3559732", c0 = big"20.4562557", c1 = big"27.4203609")
_math_constants(::Val{:chachiyo_lda_c}, ::Type{Float64}) = (; _c1 = 1.9236610509315364, _c2 = 0.6203504908994, _c3 = 0.38483473155912656)
_math_constants(::Val{:chachiyo_lda_c}, ::Type{Float32}) = (; _c1 = 1.923661f0, _c2 = 0.6203505f0, _c3 = 0.38483474f0)
_math_constants(::Val{:chachiyo_lda_c}, ::Type{BigFloat}) = (; _c1 = big"1.92366105093153631975945812327526830548087239630068049494513043699025809106909e+00", _c2 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01", _c3 = big"3.848347315591265829009327763367651103887188962429795909707867343141382089439326e-01")

@inline function _math_construct(::Val{:chachiyo_lda_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2, _c3) = _math_constants(Val(:chachiyo_lda_c), _R)
    (; b0, b1, c0, c1) = _q
    _q1 = b0 / _c2
    _q2 = c0 / _c3
    _q3 = b1 / _c2
    _q4 = c1 / _c3
    return MathLDA{:chachiyo_lda_c, _T, _P}((; _q..., _q1, _q2, _q3, _q4), (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:chachiyo_lda_c}, _p::MathPoint, _a, _b)
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:chachiyo_lda_c), _R)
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
                return _math_rpow(_u6_upf, Val(4), Val(3)) + _math_rpow(_u6_umf, Val(4), Val(3))
            end
        ), _z
    )
    _f_ = -2 + _v7
    return _n * (e0 + _c1 * (_v5 * _f_))
end

@inline function _math_total(_f::MathLDA{:chachiyo_lda_c}, _p::_MathRestricted, _a, _b)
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

_math_shape(::MathLDA{:chachiyo_lda_c}) = _JointTotal()
kind(::MathLDA{:chachiyo_lda_c}) = :correlation
