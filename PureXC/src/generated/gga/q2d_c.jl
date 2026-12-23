# Written by gen/convert.jl from math/gga/q2d_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:q2d_c}) = Val(:q2d_c)
_math_density(::Val{:q2d_c}) = 1.0e-10
_math_external(::Val{:q2d_c}) = ()
_math_defaults(::Val{:q2d_c}, ::Type{Float64}) = (; c2 = 1.704, d2 = 1.0e6)
_math_defaults(::Val{:q2d_c}, ::Type{Float32}) = (; c2 = 1.704f0, d2 = 1.0f6)
_math_defaults(::Val{:q2d_c}, ::Type{BigFloat}) = (; c2 = big"1.704", d2 = big"1000000.0")
_math_constants(::Val{:q2d_c}, ::Type{Float64}) = (; _c1 = 0.2538728243908148, _c2 = 0.01636246173744684, _c3 = 0.0644514109641695, _c4 = 0.0634682060977037, _c5 = 0.0002556634646476069, _c6 = 0.004028213185260593, _c7 = 0.2221844358591791, _c8 = 0.6203504908994)
_math_constants(::Val{:q2d_c}, ::Type{Float32}) = (; _c1 = 0.2538728f0, _c2 = 0.016362462f0, _c3 = 0.06445141f0, _c4 = 0.0634682f0, _c5 = 0.00025566347f0, _c6 = 0.004028213f0, _c7 = 0.22218443f0, _c8 = 0.6203505f0)
_math_constants(::Val{:q2d_c}, ::Type{BigFloat}) = (; _c1 = big"2.538728243908148168098465003728648723712817297936336322172105063708803362600503e-01", _c2 = big"1.636246173744683978365960095458074418852692395507867615091116975160321044940746e-02", _c3 = big"6.445141096416949856185302515046639495737532562809794455632914902554440894154535e-02", _c4 = big"6.346820609770370420246162509321621809282043244840840805430262659272008406501258e-02", _c5 = big"2.556634646476068716196812649153241279457331867981043148579870273688001632719916e-04", _c6 = big"4.028213185260593660115814071904149684835957851756121534770571814096525558846584e-03", _c7 = big"2.221844358591791022244767624923743453460675462742076114636888362361184198815519e-01", _c8 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01")

@inline function _math_construct(::Val{:q2d_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c7, _c8) = _math_constants(Val(:q2d_c), _R)
    (; c2) = _q
    _q1 = _c7 * c2 / _c8
    return MathGGA{:q2d_c, _T, _P}((; _q..., _q1), (; pbe_c = pbe_c(_P), amgb_2d_c = _math_build(Val(:amgb_2d_c), _P, _P)), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathGGA{:q2d_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1, _c2, _c3) = _math_constants(Val(:q2d_c), _R)
    (; _q1, d2) = _f.params
    _z = _p.z
    n = _p.n
    sigma = _p.sigma
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _u1_upf = _u1.upf
                local _u1_umf = _u1.umf
                return (_math_rpow(_u1_upf, Val(2), Val(3)) + _math_rpow(_u1_umf, Val(2), Val(3)))^2
            end
        ), _z
    )
    _w_ = _math_through(
        @inline(
            function (_u3)
                local _w_ = fast_div(_u3^2 * (1 + _c1 * _u3), d2 + _c2 * _u3^3)
                return _w_
            end
        ), fast_div(sigma * _math_rpow(n, Val(-7), Val(3)), _v2)
    )
    _rs2_ = _math_rpow(sigma * _math_rpow(n, Val(-8), Val(3)), Val(1), Val(4)) * fast_invcbrt(n)
    rs2 = _q1 * _rs2_
    return n * ((1 - _c3 * _w_) * _component_per_particle(_c.pbe_c, _p) + _c3 * (_w_ * _component_value(_c.amgb_2d_c, rs2, _z)))
end

@inline function _math_total(_f::MathGGA{:q2d_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c4, _c5, _c6) = _math_constants(Val(:q2d_c), _R)
    (; _q1, d2) = _f.params
    _z = _p.z
    n = _p.n
    sigma = _p.sigma
    _w_ = _math_through(
        @inline(
            function (_u1)
                local _w_ = fast_div(_u1^2 * (1 + _c4 * _u1), d2 + _c5 * _u1^3)
                return _w_
            end
        ), sigma * _math_rpow(n, Val(-7), Val(3))
    )
    _rs2_ = _math_rpow(sigma * _math_rpow(n, Val(-8), Val(3)), Val(1), Val(4)) * fast_invcbrt(n)
    _v3 = _math_through(
        @inline(
            function (_u2)
                local rs2 = _q1 * _u2
                return _component_value(_c.amgb_2d_c, rs2, _z)
            end
        ), _rs2_
    )
    return n * ((1 - _c6 * _w_) * _component_per_particle(_c.pbe_c, _p) + _c6 * (_w_ * _v3))
end

_math_shape(::MathGGA{:q2d_c}) = _JointTotal()
kind(::MathGGA{:q2d_c}) = :correlation
