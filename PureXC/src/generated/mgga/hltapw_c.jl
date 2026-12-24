# Written by gen/convert.jl from math/mgga/hltapw_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:hltapw_c}) = Val(:hltapw_c)
_math_external(::Val{:hltapw_c}) = ()
_math_defaults(::Val{:hltapw_c}, ::Type{Float64}) = (; nu = 0.5)
_math_defaults(::Val{:hltapw_c}, ::Type{Float32}) = (; nu = 0.5f0)
_math_defaults(::Val{:hltapw_c}, ::Type{BigFloat}) = (; nu = big"0.5")
_math_constants(::Val{:hltapw_c}, ::Type{Float64}) = (; _c1 = 0.21940410461360743, _c2 = 0.6203504908994, _c3 = 0.49237251092134826)
_math_constants(::Val{:hltapw_c}, ::Type{Float32}) = (; _c1 = 0.2194041f0, _c2 = 0.6203505f0, _c3 = 0.4923725f0)
_math_constants(::Val{:hltapw_c}, ::Type{BigFloat}) = (; _c1 = big"2.194041046136074334279731332855673864219669117561981130786455881979569809668721e-01", _c2 = big"6.203504908994000166680068120477781673507862001860016200989568899131469060600321e-01", _c3 = big"4.923725109213482705894866884538908451882134137926740247079838404555666377409313e-01")

@inline function _math_construct(::Val{:hltapw_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; nu) = _q
    _q1 = 3 * nu / 5
    return MathMGGA{:hltapw_c, _T, _P}((; _q..., _q1), (; lda_c_pw = lda_c_pw(_P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:hltapw_c}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:hltapw_c), _R)
    (; _q1) = _f.params
    n_s = _s.n
    tau_s = _s.tau
    m_s = n_s * _math_pow(_c1 * (tau_s * _math_rpow(n_s, Val(-5), Val(3))), _q1)
    return (; energy = nothing, m = m_s)
end

@inline function _math_total(_f::MathMGGA{:hltapw_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c2) = _math_constants(Val(:hltapw_c), _R)
    _eps = _p.z.threshold
    m_a = _a.m
    m_b = _b.m
    n = _p.n
    _v1 = m_a + m_b
    _rm_ = fast_invcbrt(_v1)
    rm = _c2 * _rm_
    zm = fast_div(m_a - m_b, _v1)
    return n * _component_value(_c.lda_c_pw, rm, _math_zeta(zm, _eps))
end

@inline function _math_total(_f::MathMGGA{:hltapw_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c3) = _math_constants(Val(:hltapw_c), _R)
    _z = _p.z
    m_a = _a.m
    n = _p.n
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _rm_ = fast_invcbrt(_u1)
                local rm = _c3 * _rm_
                return _component_value(_c.lda_c_pw, rm, _z)
            end
        ), m_a
    )
    return n * _v2
end

_math_shape(::MathMGGA{:hltapw_c}) = _ChannelsAndTotal()
kind(::MathMGGA{:hltapw_c}) = :correlation
