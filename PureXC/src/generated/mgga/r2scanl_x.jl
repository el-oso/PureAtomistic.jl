# Written by gen/convert.jl from math/mgga/r2scanl_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:r2scanl_x}) = Val(:r2scanl_x)
_math_density(::Val{:r2scanl_x}) = 1.0e-11
_math_external(::Val{:r2scanl_x}) = ()
_math_defaults(::Val{:r2scanl_x}, ::Type{Float64}) = (;)
_math_defaults(::Val{:r2scanl_x}, ::Type{Float32}) = (;)
_math_defaults(::Val{:r2scanl_x}, ::Type{BigFloat}) = (;)
_math_constants(::Val{:r2scanl_x}, ::Type{Float64}) = (; _c1 = 2.6743422845165998e-5, _c2 = 3.0086350700811747e-5, _c3 = 8.914474281722e-6, _c4 = 0.02742551307670093, _c5 = 0.0030472792307445476, _c6 = 0.036567350768934574, _c7 = 0.044618, _c8 = 1.740102, _c9 = -1.78472, pa = 1.78472, pb = 0.258304, _c12 = 0.016455307846020558, _c13 = 0.9305257363491001, _c14 = -0.7385587663820224)
_math_constants(::Val{:r2scanl_x}, ::Type{Float32}) = (; _c1 = 2.6743422f-5, _c2 = 3.008635f-5, _c3 = 8.914474f-6, _c4 = 0.027425513f0, _c5 = 0.0030472793f0, _c6 = 0.03656735f0, _c7 = 0.044618f0, _c8 = 1.740102f0, _c9 = -1.78472f0, pa = 1.78472f0, pb = 0.258304f0, _c12 = 0.016455308f0, _c13 = 0.9305257f0, _c14 = -0.73855877f0)
_math_constants(::Val{:r2scanl_x}, ::Type{BigFloat}) = (; _c1 = big"2.674342284516599703029015002624969872159753058838988730063818684258699690133274e-05", _c2 = big"3.008635070081174665907641877953091106179722191193862321321796019791037151399943e-05", _c3 = big"8.914474281721999010096716675416566240532510196129962433546062280862332300444245e-06", _c4 = big"2.742551307670092917849664166069592330274586396952476413483069852474462262085901e-02", _c5 = big"3.047279230744547686499626851188435922527318218836084903870077613860513624539875e-03", _c6 = big"3.65673507689345722379955222142612310703278186260330188464409313663261634944785e-02", _c7 = big"4.46180000000000000000000000000000000000000000000000000000000000000000000000002e-02", _c8 = big"1.740102000000000000000000000000000000000000000000000000000000000000000000000001e+00", _c9 = big"-1.784719999999999999999999999999999999999999999999999999999999999999999999999995e+00", pa = big"1.784720", pb = big"0.258304", _c12 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c13 = big"9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c14 = big"-7.385587663820224058842300326808362677823201206890110370619757606833499566113948e-01")

@inline function _math_construct(::Val{:r2scanl_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathLaplacian{:r2scanl_x, _T, _P}(_q, (; r2scan_x = _math_build(Val(:r2scan_x), _P, _P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathLaplacian{:r2scanl_x}, _s::MathChannel)
    _c = _f.components
    _R = _math_type(_s.n)
    (; _c1, _c12, _c2, _c3, _c4, _c5, _c6, _c7, _c8, _c9, pa, pb) = _math_constants(Val(:r2scanl_x), _R)
    lapl_s = _s.lapl
    n_s = _s.n
    sigma_s = _s.sigma
    _fw_s_ = sigma_s * _math_rpow(n_s, Val(-8), Val(3))
    _v1 = lapl_s * _math_rpow(n_s, Val(-5), Val(3))
    fourth_s = _c1 * _v1^2 - _c2 * (_fw_s_ * _v1) + _c3 * _fw_s_^2
    fw_s = _c4 * _fw_s_
    _v3 = _math_through(@inline((_u2) -> fast_sqrt(1 + _u2^2)), fast_div(fourth_s, 1 + fw_s))
    ge4m_s = fast_div(1 + _c5 * _fw_s_ + _c6 * _v1 + fourth_s, _v3)
    d_s = ge4m_s - fw_s
    al_s = _math_through(
        @inline(
            function (_u4)
                local dc_s = _math_min(_math_max(_u4, _c7), _c8)
                local _v5 = fast_div(_c9, pa - dc_s)
                local inner_s = _math_pow(fast_div(1 + _math_exp(_v5), 1 + _math_exp(fast_div(pa, dc_s) + _v5)), pb)
                local al_s = _u4 * _math_select(_math_le(_u4, _c7), 0, _math_select(_math_le(_c8, _u4), 1, inner_s))
                return al_s
            end
        ), d_s
    )
    F_s = _component_value(_c.r2scan_x, _c12 * _fw_s_, al_s)
    return (; energy = nothing, F = F_s)
end

@inline function _math_total(_f::MathLaplacian{:r2scanl_x}, _p::MathPoint, _a, _b)
    _R = _math_type(_p.n)
    (; _c13) = _math_constants(Val(:r2scanl_x), _R)
    F_a = _a.F
    F_b = _b.F
    n = _p.n
    n_a = _p.a.n
    n_b = _p.b.n
    return n * fast_div(-_c13 * (_math_rpow(n_a, Val(4), Val(3)) * F_a) - _c13 * (_math_rpow(n_b, Val(4), Val(3)) * F_b), n)
end

@inline function _math_total(_f::MathLaplacian{:r2scanl_x}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _c14) = _math_constants(Val(:r2scanl_x), _R)
    F_a = _a.F
    n = _p.n
    return _c14 * (n * fast_div(_math_rpow(n, Val(4), Val(3)) * F_a, n))
end

_math_shape(::MathLaplacian{:r2scanl_x}) = _ChannelsAndTotal()
kind(::MathLaplacian{:r2scanl_x}) = :exchange

# The formula takes the Laplacian and no τ: the τ of the caller is ignored completely, σ is not bounded by 8nτ.
_math_uses_tau(::MathLaplacian{:r2scanl_x}) = Val(false)
