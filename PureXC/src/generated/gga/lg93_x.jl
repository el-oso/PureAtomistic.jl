# Written by gen/convert.jl from math/gga/lg93_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lg93_x}) = Val(:lg93_x)
_math_external(::Val{:lg93_x}) = ()
_math_defaults(::Val{:lg93_x}, ::Type{Float64}) = (; a10 = 1570.1, a12 = 55.944, a4 = 29.79, a6 = 22.417, a8 = 12.119, ad = 1.0e-8, b = 0.024974, mu = 0.1234)
_math_defaults(::Val{:lg93_x}, ::Type{Float32}) = (; a10 = 1570.1f0, a12 = 55.944f0, a4 = 29.79f0, a6 = 22.417f0, a8 = 12.119f0, ad = 1.0f-8, b = 0.024974f0, mu = 0.1234f0)
_math_defaults(::Val{:lg93_x}, ::Type{BigFloat}) = (; a10 = big"1570.1", a12 = big"55.944", a4 = big"29.790", a6 = big"22.417", a8 = big"12.119", ad = big"1e-8", b = big"0.024974", mu = big"0.1234")
_math_constants(::Val{:lg93_x}, ::Type{Float64}) = (; _c1 = 0.016455307846020558, _c2 = -0.9305257363491001)
_math_constants(::Val{:lg93_x}, ::Type{Float32}) = (; _c1 = 0.016455308f0, _c2 = -0.9305257f0)
_math_constants(::Val{:lg93_x}, ::Type{BigFloat}) = (; _c1 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c2 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:lg93_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1) = _math_constants(Val(:lg93_x), _R)
    (; ad, b, mu) = _q
    _a2_p = (ad + mu) / b
    _q2 = _c1 * ad
    return MathGGA{:lg93_x, _T, _P}((; _q..., _a2_p, _q2), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:lg93_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2) = _math_constants(Val(:lg93_x), _R)
    (; _a2_p, _q2, a10, a12, a4, a6, a8, b) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    F = _math_through(
        @inline(
            function (_u1)
                local F = fast_div(_math_pow(_math_poly(_c1 * _u1, (1, _a2_p, a4, a6, a8, a10, a12)), b), 1 + _q2 * _u1)
                return F
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    return (; energy = _c2 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathGGA{:lg93_x}) = _ChannelSum()
kind(::MathGGA{:lg93_x}) = :exchange
