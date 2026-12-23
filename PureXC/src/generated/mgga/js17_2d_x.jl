# Written by gen/convert.jl from math/mgga/js17_2d_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:js17_2d_x}) = Val(:js17_2d_x)
_math_external(::Val{:js17_2d_x}) = ()
_math_defaults(::Val{:js17_2d_x}, ::Type{Float64}) = (; beta = 30.0, lam = 0.74)
_math_defaults(::Val{:js17_2d_x}, ::Type{Float32}) = (; beta = 30.0f0, lam = 0.74f0)
_math_defaults(::Val{:js17_2d_x}, ::Type{BigFloat}) = (; beta = big"30.0", lam = big"0.74")
_math_constants(::Val{:js17_2d_x}, ::Type{Float64}) = (; _c1 = 0.07957747154594767, _c2 = 12.566370614359172, _c3 = -1.5045055561273502, _r2_5 = 0.4, _c4 = 1.7904931097838226, _c5 = 0.019894367886486918, _c6 = 2.5464790894703255, _r1_2 = 0.5)
_math_constants(::Val{:js17_2d_x}, ::Type{Float32}) = (; _c1 = 0.07957747f0, _c2 = 12.566371f0, _c3 = -1.5045055f0, _r2_5 = 0.4f0, _c4 = 1.7904931f0, _c5 = 0.019894367f0, _c6 = 2.546479f0, _r1_2 = 0.5f0)
_math_constants(::Val{:js17_2d_x}, ::Type{BigFloat}) = (; _c1 = big"7.957747154594766788444188168625718101722982287022822437383367202944839881711357e-02", _c2 = big"1.256637061435917295385057353311801153678867759750042328389977836923126562514479e+01", _c3 = big"-1.504505556127350098528211870828726895584135011543996951584228591228379915843982e+00", _r2_5 = big"4.000000000000000000000000000000000000000000000000000000000000000000000000000009e-01", _c4 = big"1.790493109783822527399942337940786572887671014580135048411257620662588973385041e+00", _c5 = big"1.989436788648691697111047042156429525430745571755705609345841800736209970427839e-02", _c6 = big"2.546479089470325372302140213960229792551354331847303179962677504942348762147634e+00", _r1_2 = big"5e-01")

@inline function _math_construct(::Val{:js17_2d_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c4, _c5, _c6, _r1_2) = _math_constants(Val(:js17_2d_x), _R)
    (; beta, lam) = _q
    _q1 = _c4 * (2 * lam - 1)^2
    _q2 = beta * (_c5 * (2 * lam - 1)^2)^2
    _q3 = _c6 * (2 * lam - 1)^2 / 21
    _q4 = 3 * (lam^2 - lam + _r1_2)
    return MathMGGA{:js17_2d_x, _T, _P}((; _q..., _q1, _q2, _q3, _q4), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:js17_2d_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3, _r2_5) = _math_constants(Val(:js17_2d_x), _R)
    (; _q1, _q2, _q3, _q4) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _tau_s = _s.tau
    _p_ = _sigma_s * _math_rpow(_n_s, Val(-3), Val(1))
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = 1 + _q1 * _u1 + _q2 * _u1^2
                return (_math_rpow(_v2, Val(-1), Val(15)), _math_rpow(_v2, Val(1), Val(5)))
            end
        ), _p_
    )
    _v4 = _v3[1]
    _v5 = _v3[2]
    _v6 = _tau_s * _math_rpow(_n_s, Val(-2), Val(1))
    R = 1 + _q3 * _p_ + _c1 * (_q4 * (-_c2 + _v6) - _v6)
    return (; energy = _c3 * (_math_rpow(_n_s, Val(3), Val(2)) * (_v4 + _r2_5 * fast_div(R, _v5))))
end

_math_shape(::MathMGGA{:js17_2d_x}) = _ChannelSum()
kind(::MathMGGA{:js17_2d_x}) = :exchange
