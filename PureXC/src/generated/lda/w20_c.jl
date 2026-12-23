# Written by gen/convert.jl from math/lda/w20_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:w20_c}) = Val(:w20_c)
_math_external(::Val{:w20_c}) = ()
_math_defaults(::Val{:w20_c}, ::Type{Float64}) = (; b1f = 0.0, b1p = -0.01, f0 = -0.9, f1 = 1.5, f2 = 0.0, rs_c = 100.0)
_math_defaults(::Val{:w20_c}, ::Type{Float32}) = (; b1f = 0.0f0, b1p = -0.01f0, f0 = -0.9f0, f1 = 1.5f0, f2 = 0.0f0, rs_c = 100.0f0)
_math_defaults(::Val{:w20_c}, ::Type{BigFloat}) = (; b1f = big"0.0", b1p = big"-0.01", f0 = big"-0.9", f1 = big"1.5", f2 = big"0.0", rs_c = big"100.0")
_math_constants(::Val{:w20_c}, ::Type{Float64}) = (; _c1 = 20.456913703084915, _c2 = 5.505495510066794, _c3 = 1.6119919540164696, a0f = 0.015545345434827447, _c5 = 2.598518059813836, _c6 = 0.6203504908994, a1p = 0.009229212330343222, _c8 = 27.421419275312118, _c9 = 0.0077726727174137235, a1f = 0.004792246588907906, _c11 = 1.9236610509315364, _c12 = 0.45816529328314287, a0p = 0.031090690869654894, _c14 = 0.4886025119029199, csp = 1.10495056570586, _c16 = 0.5772520973386899, csf = 1.7539996903743393)
_math_constants(::Val{:w20_c}, ::Type{Float32}) = (; _c1 = 20.456913f0, _c2 = 5.5054955f0, _c3 = 1.611992f0, a0f = 0.015545346f0, _c5 = 2.5985181f0, _c6 = 0.6203505f0, a1p = 0.009229212f0, _c8 = 27.42142f0, _c9 = 0.007772673f0, a1f = 0.0047922465f0, _c11 = 1.923661f0, _c12 = 0.4581653f0, a0p = 0.031090692f0, _c14 = 0.48860252f0, csp = 1.1049505f0, _c16 = 0.5772521f0, csf = 1.7539997f0)
_math_constants(::Val{:w20_c}, ::Type{BigFloat}) = (; _c1 = big"2.045691370308491519146262800841083204903679578361547968246768401768072886886168e+01", _c2 = big"5.50549551006679427967008584123417527504633343092125576477424874578500300841464e+00", _c3 = big"1.611991954016469640716966846639284938944614072323861555692292075378950965057139e+00", a0f = big"1.554534543482744751747043185636531463574112111449200373408732683296173981263347e-02", _c5 = big"2.598518059813835972642313945199904496010408197226037296541541650525773678239971e+00", _c6 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01", a1p = big"9.229212330343221271243198739301136690521366796033864044616718559794202538147311e-03", _c8 = big"2.742141927531211846891385068831675237598606824478290905672616111365963753162759e+01", _c9 = big"7.772672717413723758735215928182657317870560557246001867043663416480869906316734e-03", a1f = big"4.792246588907906081663780482591785477274491027770203025990644579765139446989175e-03", _c11 = big"1.92366105093153631975945812327526830548087239630068049494513043699025809106909e+00", _c12 = big"4.581652932831428934755544850517023236752431831281564245850395859524444502585861e-01", a0p = big"3.109069086965489503494086371273062927148224222898400746817465366592347962526694e-02", _c14 = big"4.886025119029199215863846228383470045758856081942277021382431574458410003616367e-01", csp = big"1.104950565705860002098832079519635692942214758526167268167743318502516892951685e+00", _c16 = big"5.772520973386898743513991645051476655830783443644693864561801014712073134159032e-01", csf = big"1.753999690374339281533561913009935534807025533127575175165540614104897232811981e+00")

@inline function _math_construct(::Val{:w20_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c12, _c14, _c16, _c6, a0f, a0p, csf, csp) = _math_constants(Val(:w20_c), _R)
    (; f0, f1, f2, rs_c) = _q
    _q1 = -(_c6 / rs_c)^2
    _q2 = (-2) * (f0 + _c12) / a0p
    _q4 = 2 * f1 / a0p / _c14
    _q3 = (-2) * (f2 - csp) / a0p
    _q5 = (-2) * (f0 + _c16) / a0f
    _q7 = 2 * f1 / a0f / _c14
    _q6 = (-2) * (f2 - csf) / a0f
    return MathLDA{:w20_c, _T, _P}((; _q..., _q1, _q2, _q4, _q3, _q5, _q7, _q6), (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathLDA{:w20_c}, _p::MathPoint, _a, _b)
    _R = _math_type(_p.n)
    (; _c1, _c11, _c2, _c3, _c5, _c6, _c8, _c9, a0f, a1f, a1p) = _math_constants(Val(:w20_c), _R)
    (; _q1, _q2, _q3, _q4, _q5, _q6, _q7, b1f, b1p) = _f.params
    _n = _p.n
    _z = _p.z
    _v7 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _q1 * _math_rpow(_u1, Val(-2), Val(3))
                local D = _math_exp(_v2)
                local hdp = _c1 * D
                local _L_ = _math_expm1(_v2)
                local c1p = hdp - _q2 * _L_
                local _v3 = fast_cbrt(_u1)
                local _v4 = _L_ * fast_sqrt(_u1)
                local c2p = hdp - _q3 * _L_
                local _v5 = _math_rpow(_u1, Val(2), Val(3))
                local _switch_ = fast_div(fast_invcbrt(_u1) * D, D + _c2 * _math_rpow(_u1, Val(-5), Val(12)))
                local _v6 = fast_log1p(_c3 * _v3)
                local ep = -a0f * _math_log1p(_c3 * (c1p * _v3) + _q4 * _v4 + _c5 * (c2p * _v5)) + _c6 * (_switch_ * (b1p - a1p * _v6))
                local hdf = _c8 * D
                local c1f = hdf - _q5 * _L_
                local c2f = hdf - _q6 * _L_
                local ef = -_c9 * _math_log1p(_c3 * (c1f * _v3) + _q7 * _v4 + _c5 * (c2f * _v5)) + _c6 * (_switch_ * (b1f - a1f * _v6))
                return (ep, ef - ep)
            end
        ), _n
    )
    ep = _v7[1]
    _v8 = _v7[2]
    _v10 = _math_through(
        @inline(
            function (_u9)
                local _u9_upf = _u9.upf
                local _u9_umf = _u9.umf
                return _math_rpow(_u9_upf, Val(4), Val(3)) + _math_rpow(_u9_umf, Val(4), Val(3))
            end
        ), _z
    )
    _f_ = -2 + _v10
    return _n * (ep + _c11 * (_v8 * _f_))
end

@inline function _math_total(_f::MathLDA{:w20_c}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _c1, _c2, _c3, _c5, _c6, a0f, a1p) = _math_constants(Val(:w20_c), _R)
    (; _q1, _q2, _q3, _q4, b1p) = _f.params
    _n = _p.n
    _v5 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _q1 * _math_rpow(_u1, Val(-2), Val(3))
                local D = _math_exp(_v2)
                local hdp = _c1 * D
                local _L_ = _math_expm1(_v2)
                local c1p = hdp - _q2 * _L_
                local _v3 = fast_cbrt(_u1)
                local c2p = hdp - _q3 * _L_
                local _v4 = _math_log1p(_c3 * (c1p * _v3) + _q4 * (_L_ * fast_sqrt(_u1)) + _c5 * (c2p * _math_rpow(_u1, Val(2), Val(3))))
                local _switch_ = fast_div(fast_invcbrt(_u1) * D, D + _c2 * _math_rpow(_u1, Val(-5), Val(12)))
                local ep = -a0f * _v4 + _c6 * (_switch_ * (b1p - a1p * fast_log1p(_c3 * _v3)))
                return _u1 * ep
            end
        ), _n
    )
    return _v5
end

_math_shape(::MathLDA{:w20_c}) = _JointTotal()
kind(::MathLDA{:w20_c}) = :correlation
