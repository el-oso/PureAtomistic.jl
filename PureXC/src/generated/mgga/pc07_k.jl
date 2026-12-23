# Written by gen/convert.jl from math/mgga/pc07_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pc07_k}) = Val(:pc07_k)
_math_external(::Val{:pc07_k}) = ()
_math_defaults(::Val{:pc07_k}, ::Type{Float64}) = (; a = 0.5389, b = 3.0)
_math_defaults(::Val{:pc07_k}, ::Type{Float32}) = (; a = 0.5389f0, b = 3.0f0)
_math_defaults(::Val{:pc07_k}, ::Type{BigFloat}) = (; a = big"0.5389", b = big"3.0")
_math_file(::Val{:pc07_opt_k}) = Val(:pc07_k)
_math_external(::Val{:pc07_opt_k}) = ()
_math_defaults(::Val{:pc07_opt_k}, ::Type{Float64}) = (; a = 1.78472, b = 0.258304)
_math_defaults(::Val{:pc07_opt_k}, ::Type{Float32}) = (; a = 1.78472f0, b = 0.258304f0)
_math_defaults(::Val{:pc07_opt_k}, ::Type{BigFloat}) = (; a = big"1.784720", b = big"0.258304")
_math_constants(::Val{:pc07_k}, ::Type{Float64}) = (; _c1 = 0.02742551307670093, _c2 = 2.6743422845165998e-5, _c3 = 3.0086350700811747e-5, _c4 = 8.914474281722e-6, _c5 = 0.0030472792307445476, _c6 = 0.036567350768934574, _c7 = 4.557799872345597)
_math_constants(::Val{:pc07_k}, ::Type{Float32}) = (; _c1 = 0.027425513f0, _c2 = 2.6743422f-5, _c3 = 3.008635f-5, _c4 = 8.914474f-6, _c5 = 0.0030472793f0, _c6 = 0.03656735f0, _c7 = 4.5578f0)
_math_constants(::Val{:pc07_k}, ::Type{BigFloat}) = (; _c1 = big"2.742551307670092917849664166069592330274586396952476413483069852474462262085901e-02", _c2 = big"2.674342284516599703029015002624969872159753058838988730063818684258699690133274e-05", _c3 = big"3.008635070081174665907641877953091106179722191193862321321796019791037151399943e-05", _c4 = big"8.914474281721999010096716675416566240532510196129962433546062280862332300444245e-06", _c5 = big"3.047279230744547686499626851188435922527318218836084903870077613860513624539875e-03", _c6 = big"3.65673507689345722379955222142612310703278186260330188464409313663261634944785e-02", _c7 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00")

@inline function _math_construct(::Val{:pc07_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; a) = _q
    _q1 = a / 40
    _q2 = 39 * a / 40
    _q3 = -a
    return MathLaplacian{:pc07_k, _T, _P}((; _q..., _q1, _q2, _q3), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathLaplacian{:pc07_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3, _c4, _c5, _c6, _c7) = _math_constants(Val(:pc07_k), _R)
    (; _q1, _q2, _q3, a, b) = _f.params
    lapl_s = _s.lapl
    n_s = _s.n
    sigma_s = _s.sigma
    _fw_s_ = sigma_s * _math_rpow(n_s, Val(-8), Val(3))
    fw_s = _c1 * _fw_s_
    _v1 = lapl_s * _math_rpow(n_s, Val(-5), Val(3))
    fourth_s = _c2 * _v1^2 - _c3 * (_fw_s_ * _v1) + _c4 * _fw_s_^2
    ge4_s = 1 + _c5 * _fw_s_ + _c6 * _v1 + fourth_s
    _v3 = _math_through(@inline((_u2) -> fast_sqrt(1 + _u2^2)), fast_div(fourth_s, 1 + fw_s))
    ge4m_s = fast_div(ge4_s, _v3)
    d_s = ge4m_s - fw_s
    _v6 = _math_through(
        @inline(
            function (_u4)
                local dc_s = _math_min(_math_max(_u4, _q1), _q2)
                local _v5 = fast_div(_q3, a - dc_s)
                local inner_s = _math_pow(fast_div(1 + _math_exp(_v5), 1 + _math_exp(fast_div(a, dc_s) + _v5)), b)
                local fab_s = _math_select(_math_le(_u4, _q1), 0, _math_select(_math_le(_q2, _u4), 1, inner_s))
                return _u4 * fab_s
            end
        ), d_s
    )
    return (; energy = _c7 * (_math_rpow(n_s, Val(5), Val(3)) * (fw_s + _v6)))
end

_math_shape(::MathLaplacian{:pc07_k}) = _ChannelSum()
kind(::MathLaplacian{:pc07_k}) = :kinetic

# The formula takes the Laplacian and no τ: the τ of the caller is ignored completely, σ is not bounded by 8nτ.
_math_uses_tau(::MathLaplacian{:pc07_k}) = Val(false)
