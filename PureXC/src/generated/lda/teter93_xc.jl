# Written by gen/convert.jl from math/lda/teter93_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:teter93_xc}) = Val(:teter93_xc)
_math_external(::Val{:teter93_xc}) = ()
_math_defaults(::Val{:teter93_xc}, ::Type{Float64}) = (; a = (0.4581652932831429, 2.217058676663745, 0.7405551735357053, 0.01968227878617998), b = (1.0, 4.504130959426697, 1.110667363742916, 0.02359291751427506), da = (0.119086804055547, 0.6157402568883344, 0.1574201515892867, 0.003532336663397157), db = (0.0, 0.2673612973836267, 0.2052004607777787, 0.004200005045691381))
_math_defaults(::Val{:teter93_xc}, ::Type{Float32}) = (; a = (0.4581653f0, 2.2170587f0, 0.74055517f0, 0.019682279f0), b = (1.0f0, 4.504131f0, 1.1106673f0, 0.023592917f0), da = (0.1190868f0, 0.61574024f0, 0.15742016f0, 0.0035323366f0), db = (0.0f0, 0.26736128f0, 0.20520046f0, 0.004200005f0))
_math_defaults(::Val{:teter93_xc}, ::Type{BigFloat}) = (; a = (big"0.4581652932831429", big"2.217058676663745", big"0.7405551735357053", big"0.01968227878617998"), b = (big"1.0000000000000000", big"4.504130959426697", big"1.110667363742916", big"0.02359291751427506"), da = (big"0.119086804055547", big"0.6157402568883345", big"0.1574201515892867", big"0.003532336663397157"), db = (big"0.000000000000000", big"0.2673612973836267", big"0.2052004607777787", big"0.004200005045691381"))
_math_constants(::Val{:teter93_xc}, ::Type{Float64}) = (; _c1 = 0.6203504908994, _c2 = 1.9236610509315364, _c3 = -1.6119919540164696)
_math_constants(::Val{:teter93_xc}, ::Type{Float32}) = (; _c1 = 0.6203505f0, _c2 = 1.923661f0, _c3 = -1.611992f0)
_math_constants(::Val{:teter93_xc}, ::Type{BigFloat}) = (; _c1 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01", _c2 = big"1.92366105093153631975945812327526830548087239630068049494513043699025809106909e+00", _c3 = big"-1.611991954016469640716966846639284938944614072323861555692292075378950965057139e+00")

@inline function _math_construct(::Val{:teter93_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathLDA{:teter93_xc, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:teter93_xc}, _p::MathPoint, _a, _b)
    _R = _math_type(_p.n)
    (; _c1, _c2, _c3) = _math_constants(Val(:teter93_xc), _R)
    (; a, b, da, db) = _f.params
    _n = _p.n
    _z = _p.z
    _v1 = fast_invcbrt(_n)
    _v2 = _c1 * _v1
    _v4 = _math_through(
        @inline(
            function (_u3)
                local _u3_upf = _u3.upf
                local _u3_umf = _u3.umf
                return _math_rpow(_u3_upf, Val(4), Val(3)) + _math_rpow(_u3_umf, Val(4), Val(3))
            end
        ), _z
    )
    _fz_ = -2 + _v4
    _v5 = fast_div(_math_poly(_v2, a) + _c2 * (_fz_ * _math_poly(_v2, da)), _v1 * (_math_poly(_v2, b) + _c2 * (_fz_ * _math_poly(_v2, db))))
    return _c3 * (_n * _v5)
end

@inline function _math_total(_f::MathLDA{:teter93_xc}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _c1, _c3) = _math_constants(Val(:teter93_xc), _R)
    (; a, b) = _f.params
    _n = _p.n
    _v4 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_invcbrt(_u1)
                local _v3 = _c1 * _v2
                return _u1 * fast_div(_math_poly(_v3, a), _v2 * _math_poly(_v3, b))
            end
        ), _n
    )
    return _c3 * _v4
end

_math_shape(::MathLDA{:teter93_xc}) = _JointTotal()
kind(::MathLDA{:teter93_xc}) = :exchange_correlation
