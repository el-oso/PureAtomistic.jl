# Written by gen/convert.jl from math/mgga/task_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:task_x}) = Val(:task_x)
_math_external(::Val{:task_x}) = ()
_math_defaults(::Val{:task_x}, ::Type{Float64}) = (; a0 = 0.938719, a1 = -0.076371, a2 = -0.0150899, b0 = -0.628591, b1 = -2.10315, b2 = -0.5, b3 = 0.103153, b4 = 0.128591, c = 4.9479, d = 10.0, h0 = 1.174)
_math_defaults(::Val{:task_x}, ::Type{Float32}) = (; a0 = 0.938719f0, a1 = -0.076371f0, a2 = -0.0150899f0, b0 = -0.628591f0, b1 = -2.10315f0, b2 = -0.5f0, b3 = 0.103153f0, b4 = 0.128591f0, c = 4.9479f0, d = 10.0f0, h0 = 1.174f0)
_math_defaults(::Val{:task_x}, ::Type{BigFloat}) = (; a0 = big"0.938719", a1 = big"-0.076371", a2 = big"-0.0150899", b0 = big"-0.628591", b1 = big"-2.10315", b2 = big"-0.5", b3 = big"0.103153", b4 = big"0.128591", c = big"4.9479", d = big"10.0", h0 = big"1.174")
_math_file(::Val{:mtask_x}) = Val(:task_x)
_math_external(::Val{:mtask_x}) = ()
_math_defaults(::Val{:mtask_x}, ::Type{Float64}) = (; a0 = 0.924374, a1 = -0.09276847, a2 = -0.017143, b0 = -0.639572, b1 = -2.087488, b2 = -0.625, b3 = -0.162512, b4 = 0.014572, c = 4.9479, d = 10.0, h0 = 1.29)
_math_defaults(::Val{:mtask_x}, ::Type{Float32}) = (; a0 = 0.924374f0, a1 = -0.09276847f0, a2 = -0.017143f0, b0 = -0.639572f0, b1 = -2.087488f0, b2 = -0.625f0, b3 = -0.162512f0, b4 = 0.014572f0, c = 4.9479f0, d = 10.0f0, h0 = 1.29f0)
_math_defaults(::Val{:mtask_x}, ::Type{BigFloat}) = (; a0 = big"0.924374", a1 = big"-0.09276847", a2 = big"-0.017143", b0 = big"-0.639572", b1 = big"-2.087488", b2 = big"-0.625", b3 = big"-0.162512", b4 = big"0.014572", c = big"4.9479", d = big"10.0", h0 = big"1.29")
_math_constants(::Val{:task_x}, ::Type{Float64}) = (; _c1 = 0.016455307846020558, _r1_8 = 0.125, _c2 = 0.21940410461360743, _c3 = -0.9305257363491001, _c4 = 0.3581595229126851)
_math_constants(::Val{:task_x}, ::Type{Float32}) = (; _c1 = 0.016455308f0, _r1_8 = 0.125f0, _c2 = 0.2194041f0, _c3 = -0.9305257f0, _c4 = 0.3581595f0)
_math_constants(::Val{:task_x}, ::Type{BigFloat}) = (; _c1 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _r1_8 = big"1.25e-01", _c2 = big"2.194041046136074334279731332855673864219669117561981130786455881979569809668721e-01", _c3 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c4 = big"3.581595229126850876623026878571208671041666606124687653118424757859165449820785e-01")

@inline function _math_construct(::Val{:task_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c4) = _math_constants(Val(:task_x), _R)
    (; c) = _q
    _q1 = (-c) / _c4
    return MathMGGA{:task_x, _T, _P}((; _q..., _q1), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:task_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3, _r1_8) = _math_constants(Val(:task_x), _R)
    (; _q1, a0, a1, a2, b0, b1, b2, b3, b4, d, h0) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _tau_s = _s.tau
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _g_ = _math_expm1(_q1 * _math_rpow(_u1, Val(-1), Val(4)))
                local _v2 = _c1 * _u1
                local v = fast_div(-1 + _v2, 1 + _v2)
                local h1 = a0 + a1 * v + a2 * (-1 + 2 * v^2)
                local g = -_g_
                return (_g_, h1, _math_pow(g, d))
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    _g_ = _v3[1]
    h1 = _v3[2]
    _v4 = _v3[3]
    f = _math_through(
        @inline(
            function (_u5)
                local _v6 = _c2 * _u5
                local w = fast_div(-1 + _v6, 1 + _v6)
                local _v7 = w^2
                local f = b0 + b1 * w + b2 * (-1 + 2 * _v7) + b3 * (4 * w^3 - 3 * w) + b4 * (1 + (8 * _math_ipow(w, Val(4)) - 8 * _v7))
                return f
            end
        ), (_tau_s - _r1_8 * fast_div(_sigma_s, _n_s)) * _math_rpow(_n_s, Val(-5), Val(3))
    )
    _v8 = _c3 * (_math_rpow(_n_s, Val(4), Val(3)) * (-h0 * _g_ + ((1 - f) * (-h0 + h1)) * _v4))
    return (; energy = _v8)
end

_math_shape(::MathMGGA{:task_x}) = _ChannelSum()
kind(::MathMGGA{:task_x}) = :exchange
