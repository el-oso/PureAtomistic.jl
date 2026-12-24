# Written by gen/convert.jl from math/gga/ncap_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:ncap_x}) = Val(:ncap_x)
_math_external(::Val{:ncap_x}) = ()
_math_defaults(::Val{:ncap_x}, ::Type{Float64}) = (; al = 0.3451117169263783, be = 0.01808569669, mu = 0.2195149727645171, ze = 0.30412141859531383)
_math_defaults(::Val{:ncap_x}, ::Type{Float32}) = (; al = 0.34511173f0, be = 0.018085696f0, mu = 0.21951497f0, ze = 0.3041214f0)
_math_defaults(::Val{:ncap_x}, ::Type{BigFloat}) = (; al = big"0.3451117169263783", be = big"0.01808569669", mu = big"0.2195149727645171", ze = big"0.30412141859531383")
_math_constants(::Val{:ncap_x}, ::Type{Float64}) = (; _c1 = 0.1282782438530422, _r1_10000 = 0.0001, _c2 = 0.016455307846020558, _c3 = 0.008227653923010279, _c4 = -0.9305257363491001)
_math_constants(::Val{:ncap_x}, ::Type{Float32}) = (; _c1 = 0.12827824f0, _r1_10000 = 0.0001f0, _c2 = 0.016455308f0, _c3 = 0.008227654f0, _c4 = -0.9305257f0)
_math_constants(::Val{:ncap_x}, ::Type{BigFloat}) = (; _c1 = big"1.282782438530421943003109254455883701295729654143265303235955781047127363146449e-01", _r1_10000 = big"1.000000000000000000000000000000000000000000000000000000000000000000000000000005e-04", _c2 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c3 = big"8.227653923010278753548992498208776990823759190857429240449209557423386786257756e-03", _c4 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:ncap_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1) = _math_constants(Val(:ncap_x), _R)
    (; ze) = _q
    _q1 = _c1 * (1 - ze)
    _q2 = _c1 * ze
    return MathGGA{:ncap_x, _T, _P}((; _q..., _q1, _q2), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:ncap_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3, _c4, _r1_10000) = _math_constants(Val(:ncap_x), _R)
    (; _q1, _q2, al, be, mu) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v5 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_sqrt(_u1)
                local _v3 = _c1 * _v2
                local _v4 = _math_max(_v3, _r1_10000)
                local g = _math_select(_math_lt(_v3, _r1_10000), _c2 * (_u1 * (1 - _c3 * _u1)), _math_tanh(_v4) * fast_asinh(_v4))
                local tail = _q1 * (_v2 * fast_log1p(_v3)) + _q2 * _v2
                return fast_div(g * (1 + al * tail), 1 + be * g)
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    return (; energy = _c4 * (_math_rpow(_n_s, Val(4), Val(3)) * (1 + mu * _v5)))
end

_math_shape(::MathGGA{:ncap_x}) = _ChannelSum()
kind(::MathGGA{:ncap_x}) = :exchange
