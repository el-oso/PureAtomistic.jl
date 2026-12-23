# Written by gen/convert.jl from math/mgga/regtpss_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:regtpss_x}) = Val(:regtpss_x)
_math_external(::Val{:regtpss_x}) = ()
_math_defaults(::Val{:regtpss_x}, ::Type{Float64}) = (; c = 3.0, d = 1.475)
_math_defaults(::Val{:regtpss_x}, ::Type{Float32}) = (; c = 3.0f0, d = 1.475f0)
_math_defaults(::Val{:regtpss_x}, ::Type{BigFloat}) = (; c = big"3.0", d = big"1.475")
_math_constants(::Val{:regtpss_x}, ::Type{Float64}) = (; _r1_8 = 0.125, _c1 = 0.016455307846020558, _c2 = 0.21940410461360743, _c3 = -0.9305257363491001, _c4 = -0.016455307846020558)
_math_constants(::Val{:regtpss_x}, ::Type{Float32}) = (; _r1_8 = 0.125f0, _c1 = 0.016455308f0, _c2 = 0.2194041f0, _c3 = -0.9305257f0, _c4 = -0.016455308f0)
_math_constants(::Val{:regtpss_x}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01", _c1 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c2 = big"2.194041046136074334279731332855673864219669117561981130786455881979569809668721e-01", _c3 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c4 = big"-1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02")

@inline function _math_construct(::Val{:regtpss_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2, _c4) = _math_constants(Val(:regtpss_x), _R)
    (; c, d) = _q
    _q1 = (_c2 * d)^2
    _q2 = _c4 * c
    return MathMGGA{:regtpss_x, _T, _P}((; _q..., _q1, _q2), (; revtpss_x = _math_build(Val(:revtpss_x), _P, _P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:regtpss_x}, _s::MathChannel)
    _c = _f.components
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3, _r1_8) = _math_constants(Val(:regtpss_x), _R)
    (; _q1, _q2) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _tau_s = _s.tau
    _v1 = _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    _v2 = (_tau_s - _r1_8 * fast_div(_sigma_s, _n_s)) * _math_rpow(_n_s, Val(-5), Val(3))
    _v3 = _component_value(_c.revtpss_x, _c1 * _v1, _c2 * _v2)
    f = _math_through(
        @inline(
            function (_u4)
                local f = fast_div((1 - _c2 * _u4)^3, _math_rpow(1 + _q1 * _u4^2, Val(3), Val(2)))
                return f
            end
        ), _v2
    )
    _v6 = _math_through(
        @inline(
            function (_u5)
                local _R = _math_type(_u5)
                return (_math_exp(_q2 * _u5), _component_value(_c.revtpss_x, _c1 * _u5, convert(_R, 0)))
            end
        ), _v1
    )
    _v7 = _v6[1]
    _v8 = _v6[2]
    F = _v3 + (f * _v7) * (_v8 - _v3)
    return (; energy = _c3 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathMGGA{:regtpss_x}) = _ChannelSum()
kind(::MathMGGA{:regtpss_x}) = :exchange
