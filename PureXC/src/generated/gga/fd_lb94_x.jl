# Written by gen/convert.jl from math/gga/fd_lb94_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:fd_lb94_x}) = Val(:fd_lb94_x)
_math_external(::Val{:fd_lb94_x}) = ()
_math_defaults(::Val{:fd_lb94_x}, ::Type{Float64}) = (; beta = 0.05)
_math_defaults(::Val{:fd_lb94_x}, ::Type{Float32}) = (; beta = 0.05f0)
_math_defaults(::Val{:fd_lb94_x}, ::Type{BigFloat}) = (; beta = big"0.05")
_math_file(::Val{:fd_revlb94_x}) = Val(:fd_lb94_x)
_math_external(::Val{:fd_revlb94_x}) = ()
_math_defaults(::Val{:fd_revlb94_x}, ::Type{Float64}) = (; beta = 0.004)
_math_defaults(::Val{:fd_revlb94_x}, ::Type{Float32}) = (; beta = 0.004f0)
_math_defaults(::Val{:fd_revlb94_x}, ::Type{BigFloat}) = (; beta = big"0.004")
_math_constants(::Val{:fd_lb94_x}, ::Type{Float64}) = (; _c1 = -0.9305257363491001, _c2 = 3.7221029453964003)
_math_constants(::Val{:fd_lb94_x}, ::Type{Float32}) = (; _c1 = -0.9305257f0, _c2 = 3.7221029f0)
_math_constants(::Val{:fd_lb94_x}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c2 = big"3.722102945396400100008040872286669004104717201116009720593741339478881436360193e+00")

@inline function _math_construct(::Val{:fd_lb94_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2) = _math_constants(Val(:fd_lb94_x), _R)
    (; beta) = _q
    _q1 = 3 * beta
    _q2 = _q1 / _c2
    return MathGGA{:fd_lb94_x, _T, _P}((; _q..., _q1, _q2), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:fd_lb94_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:fd_lb94_x), _R)
    (; _q1, _q2) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _R = _math_type(_u1)
                local line = _math_integral(
                    @inline(
                        function (v)
                            local _v2 = _u1 * v^2
                            return -fast_div(fast_log(v), 1 + _q1 * (_v2 * _b88_h(_v2)))
                        end
                    ), convert(_R, 0), convert(_R, 1)
                )
                return _u1 * line
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    F = 1 + _q2 * _v3
    return (; energy = _c1 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathGGA{:fd_lb94_x}) = _ChannelSum()
kind(::MathGGA{:fd_lb94_x}) = :exchange
