# Written by gen/convert.jl from math/mgga/gx_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:gx_x}) = Val(:gx_x)
_math_external(::Val{:gx_x}) = ()
_math_defaults(::Val{:gx_x}, ::Type{Float64}) = (; ainf = 0.852, c0 = 0.827411, c1 = -0.64356)
_math_defaults(::Val{:gx_x}, ::Type{Float32}) = (; ainf = 0.852f0, c0 = 0.827411f0, c1 = -0.64356f0)
_math_defaults(::Val{:gx_x}, ::Type{BigFloat}) = (; ainf = big"0.852", c0 = big"0.827411", c1 = big"-0.643560")
_math_constants(::Val{:gx_x}, ::Type{Float64}) = (; _r1_8 = 0.125, _c1 = 0.21940410461360743, r0 = 1.2326422655122395, _c3 = 0.2326422655122395, _c4 = -0.9305257363491001)
_math_constants(::Val{:gx_x}, ::Type{Float32}) = (; _r1_8 = 0.125f0, _c1 = 0.2194041f0, r0 = 1.2326423f0, _c3 = 0.23264226f0, _c4 = -0.9305257f0)
_math_constants(::Val{:gx_x}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01", _c1 = big"2.194041046136074334279731332855673864219669117561981130786455881979569809668721e-01", r0 = big"1.232642265512239475277070710730598747459440201702673842783757677155618554902087e+00", _c3 = big"2.326422655122394752770707107305987474594402017026738427837576771556185549020848e-01", _c4 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:gx_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; ainf, c0, c1) = _q
    _q1 = c0 + c1 - 1
    _q2 = 1 - ainf
    return MathMGGA{:gx_x, _T, _P}((; _q..., _q1, _q2), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:gx_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c3, _c4, _r1_8, r0) = _math_constants(Val(:gx_x), _R)
    (; _q1, _q2, c0, c1) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _tau_s = _s.tau
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _c1 * _u1
                local lo = _math_min(_v2, 1)
                local Flo = r0 - _c3 * fast_div(lo * (c0 + c1 * lo), 1 + _q1 * lo)
                local hi = _math_max(_v2, 1)
                local Fhi = 1 + _q2 * fast_div(1 - hi, 1 + hi)
                return _math_select(_math_lt(_v2, 1), Flo, Fhi)
            end
        ), (_tau_s - _r1_8 * fast_div(_sigma_s, _n_s)) * _math_rpow(_n_s, Val(-5), Val(3))
    )
    return (; energy = _c4 * (_math_rpow(_n_s, Val(4), Val(3)) * _v3))
end

@inline function _math_value(_f::MathMGGA{:gx_x}, _s2, alpha)
    _R = _math_type(_s2)
    (; _c3, r0) = _math_constants(Val(:gx_x), _R)
    (; _q1, _q2, c0, c1) = _f.params
    _v2 = _math_through(
        @inline(
            function (_u1)
                local lo = _math_min(_u1, 1)
                local Flo = r0 - _c3 * fast_div(lo * (c0 + c1 * lo), 1 + _q1 * lo)
                local hi = _math_max(_u1, 1)
                local Fhi = 1 + _q2 * fast_div(1 - hi, 1 + hi)
                return _math_select(_math_lt(_u1, 1), Flo, Fhi)
            end
        ), alpha
    )
    return _v2
end

_math_shape(::MathMGGA{:gx_x}) = _ChannelSum()
kind(::MathMGGA{:gx_x}) = :exchange
