# Written by gen/convert.jl from math/mgga/rda_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:rda_k}) = Val(:rda_k)
_math_external(::Val{:rda_k}) = ()
_math_defaults(::Val{:rda_k}, ::Type{Float64}) = (; A0 = 0.50616, A1 = 3.04121, A2 = -0.34567, A3 = -1.89738, a = 46.47662, b = 18.80658, beta1 = 1.29691, beta2 = 0.56184, beta3 = 0.21944, c = -0.90346)
_math_defaults(::Val{:rda_k}, ::Type{Float32}) = (; A0 = 0.50616f0, A1 = 3.04121f0, A2 = -0.34567f0, A3 = -1.89738f0, a = 46.47662f0, b = 18.80658f0, beta1 = 1.29691f0, beta2 = 0.56184f0, beta3 = 0.21944f0, c = -0.90346f0)
_math_defaults(::Val{:rda_k}, ::Type{BigFloat}) = (; A0 = big"0.50616", A1 = big"3.04121", A2 = big"-0.34567", A3 = big"-1.89738", a = big"46.47662", b = big"18.80658", beta1 = big"1.29691", beta2 = big"0.56184", beta3 = big"0.21944", c = big"-0.90346")
_math_constants(::Val{:rda_k}, ::Type{Float64}) = (; _c1 = 0.00027077715630730573, _c2 = 0.016455307846020558, _c3 = 4.557799872345597, _c4 = 0.02742551307670093, _c5 = 0.00027077715630730573)
_math_constants(::Val{:rda_k}, ::Type{Float32}) = (; _c1 = 0.00027077715f0, _c2 = 0.016455308f0, _c3 = 4.5578f0, _c4 = 0.027425513f0, _c5 = 0.00027077715f0)
_math_constants(::Val{:rda_k}, ::Type{BigFloat}) = (; _c1 = big"2.707771563073057199316877690157781995561749972074476089189616417811933436259943e-04", _c2 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c3 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c4 = big"2.742551307670092917849664166069592330274586396952476413483069852474462262085901e-02", _c5 = big"2.707771563073057199316877690157781995561749972074476089189616417811933436259943e-04")

@inline function _math_construct(::Val{:rda_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2, _c5) = _math_constants(Val(:rda_k), _R)
    (; a, b, c) = _q
    _q1 = _c5 * a
    _q2 = _c5 * b
    _q3 = _c2 * c
    return MathLaplacian{:rda_k, _T, _P}((; _q..., _q1, _q2, _q3), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathLaplacian{:rda_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3, _c4) = _math_constants(Val(:rda_k), _R)
    (; A0, A1, A2, A3, _q1, _q2, _q3, beta1, beta2, beta3) = _f.params
    lapl_s = _s.lapl
    n_s = _s.n
    sigma_s = _s.sigma
    _v1 = sigma_s * _math_rpow(n_s, Val(-8), Val(3))
    _v2 = _c1 * _v1^2
    _v3 = lapl_s * _math_rpow(n_s, Val(-5), Val(3))
    _v4 = _v3^2
    _T1_s_ = _math_through(
        @inline(
            function (_u5)
                local k4a_s = fast_sqrt(_u5)
                local _T1_s_ = fast_div(_u5, (1 + beta1 * k4a_s)^2)
                return _T1_s_
            end
        ), _v2 + _q1 * _v4
    )
    T1_s = A1 * _T1_s_
    _T2_s_ = _math_through(
        @inline(
            function (_u6)
                local k4b_s = fast_sqrt(_u6)
                local _T2_s_ = fast_div(_u6, (1 + beta2 * k4b_s)^2)^2
                return _T2_s_
            end
        ), _v2 + _q2 * _v4
    )
    T2_s = A2 * _T2_s_
    k2c_s = _c2 * _v1 + _q3 * _v3
    _T3_s_ = fast_div(k2c_s, 1 + beta3 * k2c_s)
    T3_s = A3 * _T3_s_
    return (; energy = _c3 * (_math_rpow(n_s, Val(5), Val(3)) * (A0 + _c4 * _v1 + T1_s + T2_s + T3_s)))
end

_math_shape(::MathLaplacian{:rda_k}) = _ChannelSum()
kind(::MathLaplacian{:rda_k}) = :kinetic

# The formula takes the Laplacian and no τ: the τ of the caller is ignored completely, σ is not bounded by 8nτ.
_math_uses_tau(::MathLaplacian{:rda_k}) = Val(false)
