# Written by gen/convert.jl from math/gga/acgga_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:acgga_c}) = Val(:acgga_c)
_math_density(::Val{:acgga_c}) = 1.0e-14
_math_external(::Val{:acgga_c}) = ()
_math_defaults(::Val{:acgga_c}, ::Type{Float64}) = (; c_ac = 1.467, m_t = 4.5)
_math_defaults(::Val{:acgga_c}, ::Type{Float32}) = (; c_ac = 1.467f0, m_t = 4.5f0)
_math_defaults(::Val{:acgga_c}, ::Type{BigFloat}) = (; c_ac = big"1.467", m_t = big"4.5")
_math_constants(::Val{:acgga_c}, ::Type{Float64}) = (; _c1 = 0.5038579406844897, _c2 = 0.6203504908994, _c3 = 0.2538728243908148, _c4 = 0.2519289703422449, _c5 = 0.0634682060977037)
_math_constants(::Val{:acgga_c}, ::Type{Float32}) = (; _c1 = 0.503858f0, _c2 = 0.6203505f0, _c3 = 0.2538728f0, _c4 = 0.251929f0, _c5 = 0.0634682f0)
_math_constants(::Val{:acgga_c}, ::Type{BigFloat}) = (; _c1 = big"5.038579406844897753733128109306530361661451641824132007541140811887307290251706e-01", _c2 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01", _c3 = big"2.538728243908148168098465003728648723712817297936336322172105063708803362600503e-01", _c4 = big"2.519289703422448876866564054653265180830725820912066003770570405943653645125853e-01", _c5 = big"6.346820609770370420246162509321621809282043244840840805430262659272008406501258e-02")

@inline function _math_construct(::Val{:acgga_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1, _c4) = _math_constants(Val(:acgga_c), _R)
    (; c_ac) = _q
    _q1 = _c1 * c_ac
    _q2 = _c4 * c_ac
    return MathGGA{:acgga_c, _T, _P}((; _q..., _q1, _q2), (; pbe_c = _math_build(Val(:pbe_c), _P, _P)), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathGGA{:acgga_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1, _c2, _c3) = _math_constants(Val(:acgga_c), _R)
    (; _q1, m_t) = _f.params
    _n = _p.n
    _sigma = _p.sigma
    _z = _p.z
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _u1_upf = _u1.upf
                local _u1_umf = _u1.umf
                return (_math_rpow(_u1_upf, Val(2), Val(3)) + _math_rpow(_u1_umf, Val(2), Val(3)))^2
            end
        ), _z
    )
    _v5 = _math_through(
        @inline(
            function (_u3)
                local _v4 = fast_sqrt(_u3)
                return _u3 * fast_div(m_t + _c1 * _v4, m_t + _q1 * _v4)
            end
        ), fast_div(_sigma * _math_rpow(_n, Val(-7), Val(3)), _v2)
    )
    return _n * _component_value(_c.pbe_c, _c2 * fast_invcbrt(_n), _z, _c3 * _v5)
end

@inline function _math_total(_f::MathGGA{:acgga_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c2, _c4, _c5) = _math_constants(Val(:acgga_c), _R)
    (; _q2, m_t) = _f.params
    _n = _p.n
    _sigma = _p.sigma
    _z = _p.z
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_sqrt(_u1)
                return _u1 * fast_div(m_t + _c4 * _v2, m_t + _q2 * _v2)
            end
        ), _sigma * _math_rpow(_n, Val(-7), Val(3))
    )
    return _n * _component_value(_c.pbe_c, _c2 * fast_invcbrt(_n), _z, _c5 * _v3)
end

_math_shape(::MathGGA{:acgga_c}) = _ReducedTotal()
kind(::MathGGA{:acgga_c}) = :correlation
