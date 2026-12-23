# Written by gen/convert.jl from math/mgga/eel_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:eel_x}) = Val(:eel_x)
_math_external(::Val{:eel_x}) = ()
_math_defaults(::Val{:eel_x}, ::Type{Float64}) = (; a0 = 3.0, c = 4.759279, h0 = 1.174, x0 = 0.14118847627290323)
_math_defaults(::Val{:eel_x}, ::Type{Float32}) = (; a0 = 3.0f0, c = 4.759279f0, h0 = 1.174f0, x0 = 0.14118847f0)
_math_defaults(::Val{:eel_x}, ::Type{BigFloat}) = (; a0 = big"3.0", c = big"4.759279", h0 = big"1.174", x0 = big"1.411884762729032229884708820327478927615929363959782946718994222663723795625225e-01")
_math_constants(::Val{:eel_x}, ::Type{Float64}) = (; _c1 = 0.016455307846020558, dmin = 1.0e-12, _r1_8 = 0.125, _c3 = -0.9305257363491001, _c4 = 0.21940410461360743)
_math_constants(::Val{:eel_x}, ::Type{Float32}) = (; _c1 = 0.016455308f0, dmin = 1.0f-12, _r1_8 = 0.125f0, _c3 = -0.9305257f0, _c4 = 0.2194041f0)
_math_constants(::Val{:eel_x}, ::Type{BigFloat}) = (; _c1 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", dmin = big"1e-12", _r1_8 = big"1.25e-01", _c3 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c4 = big"2.194041046136074334279731332855673864219669117561981130786455881979569809668721e-01")

@inline function _math_construct(::Val{:eel_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c4) = _math_constants(Val(:eel_x), _R)
    (; a0, c, h0, x0) = _q
    _q1 = -c
    _k_p = (h0 - 1) / (h0 * exp(_q1 / _math_low_power((3 * a0) * tanh(1 / a0) / 5 - x0, 1, 4)))
    _q3 = _c4 / a0
    _q2 = 3 * a0 / 5
    return MathMGGA{:eel_x, _T, _P}((; _q..., _q1, _k_p, _q3, _q2), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:eel_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c3, _r1_8, dmin) = _math_constants(Val(:eel_x), _R)
    (; _k_p, _q1, _q2, _q3, h0, x0) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _tau_s = _s.tau
    _p_ = _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    gp = _math_through(
        @inline(
            function (_u1)
                local p = _c1 * _u1
                local gp = _math_select(_math_lt(x0, p), _math_exp(_q1 * _math_rpow(_math_max(-x0 + p, dmin), Val(-1), Val(4))), 0)
                return gp
            end
        ), _p_
    )
    _Gp_ = 1 - gp
    Gp = h0 * _Gp_
    p = _c1 * _p_
    y = p + _q2 * _math_tanh(_q3 * ((_tau_s - _r1_8 * fast_div(_sigma_s, _n_s)) * _math_rpow(_n_s, Val(-5), Val(3))))
    gy = _math_through(
        @inline(
            function (_u2)
                local gy = _math_select(_math_lt(x0, _u2), _math_exp(_q1 * _math_rpow(_math_max(-x0 + _u2, dmin), Val(-1), Val(4))), 0)
                return gy
            end
        ), y
    )
    _Gy_ = 1 - gy
    Gy = h0 * _Gy_
    return (; energy = _c3 * (_math_rpow(_n_s, Val(4), Val(3)) * (Gp + _k_p * (Gy - Gp))))
end

_math_shape(::MathMGGA{:eel_x}) = _ChannelSum()
kind(::MathMGGA{:eel_x}) = :exchange
