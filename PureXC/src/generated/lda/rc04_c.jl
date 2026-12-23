# Written by gen/convert.jl from math/lda/rc04_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:rc04_c}) = Val(:rc04_c)
_math_density(::Val{:rc04_c}) = 1.0e-14
_math_external(::Val{:rc04_c}) = ()
_math_defaults(::Val{:rc04_c}, ::Type{Float64}) = (; A = -0.655868, B = 4.88827, C = 3.177037, D = 0.897889)
_math_defaults(::Val{:rc04_c}, ::Type{Float32}) = (; A = -0.655868f0, B = 4.88827f0, C = 3.177037f0, D = 0.897889f0)
_math_defaults(::Val{:rc04_c}, ::Type{BigFloat}) = (; A = big"-0.655868", B = big"4.888270", C = big"3.177037", D = big"0.897889")
_math_constants(::Val{:rc04_c}, ::Type{Float64}) = (; _c1 = 0.2014989942520587, _c2 = 1.6119919540164696, _c3 = 0.6203504908994)
_math_constants(::Val{:rc04_c}, ::Type{Float32}) = (; _c1 = 0.201499f0, _c2 = 1.611992f0, _c3 = 0.6203505f0)
_math_constants(::Val{:rc04_c}, ::Type{BigFloat}) = (; _c1 = big"2.014989942520587050896208558299106173680767590404826944615365094223688706321424e-01", _c2 = big"1.611991954016469640716966846639284938944614072323861555692292075378950965057139e+00", _c3 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01")

@inline function _math_construct(::Val{:rc04_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c3) = _math_constants(Val(:rc04_c), _R)
    (; C) = _q
    _q1 = _c3 * C
    return MathLDA{:rc04_c, _T, _P}((; _q..., _q1), (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:rc04_c}, _p::MathPoint, _a, _b)
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:rc04_c), _R)
    (; A, B, D, _q1) = _f.params
    _n = _p.n
    _z = _p.z
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _u1_upf = _u1.upf
                local _u1_umf = _u1.umf
                local _ph_ = _math_rpow(_u1_upf, Val(2), Val(3)) + _math_rpow(_u1_umf, Val(2), Val(3))
                return _ph_^3
            end
        ), _z
    )
    _v4 = _math_through(@inline((_u3) -> (fast_atan(B + _q1 * fast_invcbrt(_u3)), fast_cbrt(_u3))), _n)
    _v5 = _v4[1]
    _v6 = _v4[2]
    _eps_ = (_v2 * (D + A * _v5)) * _v6
    return _c1 * (_n * _eps_)
end

@inline function _math_total(_f::MathLDA{:rc04_c}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _c2) = _math_constants(Val(:rc04_c), _R)
    (; A, B, D, _q1) = _f.params
    _n = _p.n
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _eps_ = (D + A * fast_atan(B + _q1 * fast_invcbrt(_u1))) * fast_cbrt(_u1)
                return _u1 * _eps_
            end
        ), _n
    )
    return _c2 * _v2
end

_math_shape(::MathLDA{:rc04_c}) = _JointTotal()
kind(::MathLDA{:rc04_c}) = :correlation
