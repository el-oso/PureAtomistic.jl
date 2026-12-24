# Written by gen/convert.jl from math/mgga/ft98_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:ft98_x}) = Val(:ft98_x)
_math_density(::Val{:ft98_x}) = 1.0e-12
_math_external(::Val{:ft98_x}) = ()
_math_defaults(::Val{:ft98_x}, ::Type{Float64}) = (; a = 0.00528014, a1 = 2.816049, a2 = 0.879058, b = 3.904539e-5, b1 = 0.398773, b2 = 66.364138)
_math_defaults(::Val{:ft98_x}, ::Type{Float32}) = (; a = 0.00528014f0, a1 = 2.816049f0, a2 = 0.879058f0, b = 3.904539f-5, b1 = 0.398773f0, b2 = 66.364136f0)
_math_defaults(::Val{:ft98_x}, ::Type{BigFloat}) = (; a = big"0.00528014", a1 = big"2.816049", a2 = big"0.879058", b = big"0.00003904539", b1 = big"0.398773", b2 = big"66.364138")
_math_constants(::Val{:ft98_x}, ::Type{Float64}) = (; cm = 0.2599210498948732, _c2 = -0.9305257363491001, _c3 = 31.171613256289252)
_math_constants(::Val{:ft98_x}, ::Type{Float32}) = (; cm = 0.25992104f0, _c2 = -0.9305257f0, _c3 = 31.171614f0)
_math_constants(::Val{:ft98_x}, ::Type{BigFloat}) = (; cm = big"2.599210498948731647672106072782283505702514647015079800819751121552996765139605e-01", _c2 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c3 = big"3.117161325628925321497555488327797394148623059568134686863372547944519492445867e+01")

@inline function _math_construct(::Val{:ft98_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c3) = _math_constants(Val(:ft98_x), _R)
    (; b, b2) = _q
    _k_s_p = 1 / (sqrt(b2^2 + 1) + b2)
    _q1 = 1 / _k_s_p
    _q3 = _c3 * b
    return MathLaplacian{:ft98_x, _T, _P}((; _q..., _k_s_p, _q1, _q3), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathLaplacian{:ft98_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c2, cm) = _math_constants(Val(:ft98_x), _R)
    (; _k_s_p, _q1, _q3, a, a1, a2, b, b1, b2) = _f.params
    lapl_s = _s.lapl
    n_s = _s.n
    sigma_s = _s.sigma
    xi_s = sigma_s * _math_rpow(n_s, Val(-8), Val(3))
    _v2 = _math_through(
        @inline(
            function (_u1)
                local f1_s = fast_div(fast_sqrt(1 + a1 * _u1), _math_rpow(1 + b1 * _u1, Val(3), Val(4)))
                return (f1_s * _u1, _u1^2)
            end
        ), xi_s
    )
    _v3 = _v2[1]
    _v4 = _v2[2]
    _v5 = lapl_s * _math_rpow(n_s, Val(-5), Val(3))
    _v6 = xi_s - _v5
    q1_s = fast_div(_v6, 1 + xi_s)^2
    _v8 = _math_through(
        @inline(
            function (_u7)
                local arg_s = -b2 + _u7
                local w_s = fast_sqrt(1 + arg_s^2) + _math_abs(arg_s)
                local r_s = _math_select(_math_lt(arg_s, 0), _q1, _k_s_p) * fast_inv(w_s)
                return (_math_select(_math_lt(arg_s, 0), r_s^2, 1), r_s, _math_select(_math_lt(arg_s, 0), cm + r_s, 1 + cm * r_s)^3)
            end
        ), _v4 - _v5^2
    )
    _v9 = _v8[1]
    r_s = _v8[2]
    _v10 = _v8[3]
    f2_s = fast_div(((1 + a2 * q1_s) * _v9) * (1 + r_s), _v10)
    F_s = fast_sqrt(fast_div(1 + a * _v3 + b * (f2_s * _v6^2), 1 + _q3 * xi_s))
    return (; energy = _c2 * (_math_rpow(n_s, Val(4), Val(3)) * F_s))
end

_math_shape(::MathLaplacian{:ft98_x}) = _ChannelSum()
kind(::MathLaplacian{:ft98_x}) = :exchange

# The formula takes the Laplacian and no τ: the τ of the caller is ignored completely, σ is not bounded by 8nτ.
_math_uses_tau(::MathLaplacian{:ft98_x}) = Val(false)
