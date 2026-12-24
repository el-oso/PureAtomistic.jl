# Written by gen/convert.jl from math/gga/optc_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:optc_c}) = Val(:optc_c)
_math_density(::Val{:optc_c}) = 1.0e-12
_math_external(::Val{:optc_c}) = ()
_math_defaults(::Val{:optc_c}, ::Type{Float64}) = (; c_opp = 1.1015, c_par = 0.6625)
_math_defaults(::Val{:optc_c}, ::Type{Float32}) = (; c_opp = 1.1015f0, c_par = 0.6625f0)
_math_defaults(::Val{:optc_c}, ::Type{BigFloat}) = (; c_opp = big"1.1015", c_par = big"0.6625")

@inline function _math_construct(::Val{:optc_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; c_par) = _q
    _q1 = 2 * c_par
    return MathGGA{:optc_c, _T, _P}((; _q..., _q1), (; pw91_c = _math_build(Val(:pw91_c), _P, _P)), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:optc_c}, _s::MathChannel)
    _c = _f.components
    return (; energy = nothing, pw91_c = _component_channel(_c.pw91_c, _s))
end

@inline function _math_total(_f::MathGGA{:optc_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    (; c_opp, c_par) = _f.params
    n = _p.n
    pw91_c_a = _a.pw91_c
    pw91_c_b = _b.pw91_c
    Epar = pw91_c_a + pw91_c_b
    return c_opp * (n * _component_per_particle(_c.pw91_c, _p) - Epar) + c_par * Epar
end

@inline function _math_total(_f::MathGGA{:optc_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    (; _q1, c_opp) = _f.params
    n = _p.n
    pw91_c_a = _a.pw91_c
    return c_opp * (n * _component_per_particle(_c.pw91_c, _p) - 2 * pw91_c_a) + _q1 * pw91_c_a
end

_math_shape(::MathGGA{:optc_c}) = _ChannelsAndTotal()
kind(::MathGGA{:optc_c}) = :correlation
