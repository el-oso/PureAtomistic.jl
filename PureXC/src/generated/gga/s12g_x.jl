# Written by gen/convert.jl from math/gga/s12g_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:s12g_x}) = Val(:s12g_x)
_math_external(::Val{:s12g_x}) = ()
_math_defaults(::Val{:s12g_x}, ::Type{Float64}) = (; A = 1.03842032, C = 0.00403198, D = 0.00104596, E = 0.00594635, Fmax = 1.757, a0 = 0.0)
_math_defaults(::Val{:s12g_x}, ::Type{Float32}) = (; A = 1.0384203f0, C = 0.00403198f0, D = 0.00104596f0, E = 0.00594635f0, Fmax = 1.757f0, a0 = 0.0f0)
_math_defaults(::Val{:s12g_x}, ::Type{BigFloat}) = (; A = big"1.03842032", C = big"0.00403198", D = big"0.00104596", E = big"0.00594635", Fmax = big"1.757", a0 = big"0.0")
_math_file(::Val{:s12h_x}) = Val(:s12g_x)
_math_external(::Val{:s12h_x}) = ()
_math_defaults(::Val{:s12h_x}, ::Type{Float64}) = (; A = 1.02543951, C = 0.00761554, D = 0.00211063, E = 0.00604672, Fmax = 1.757, a0 = 0.25)
_math_defaults(::Val{:s12h_x}, ::Type{Float32}) = (; A = 1.0254395f0, C = 0.00761554f0, D = 0.00211063f0, E = 0.00604672f0, Fmax = 1.757f0, a0 = 0.25f0)
_math_defaults(::Val{:s12h_x}, ::Type{BigFloat}) = (; A = big"1.02543951", C = big"0.00761554", D = big"0.00211063", E = big"0.00604672", Fmax = big"1.757", a0 = big"0.25")
_math_constants(::Val{:s12g_x}, ::Type{Float64}) = (; _c1 = -0.9305257363491001)
_math_constants(::Val{:s12g_x}, ::Type{Float32}) = (; _c1 = -0.9305257f0)
_math_constants(::Val{:s12g_x}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:s12g_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1) = _math_constants(Val(:s12g_x), _R)
    (; A, Fmax, a0) = _q
    _B_p = Fmax - A
    _q2 = _c1 * (1 - a0)
    return MathGGA{:s12g_x, _T, _P}((; _q..., _B_p, _q2), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:s12g_x}, _s::MathChannel)
    (; A, C, D, E, _B_p, _q2) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = (1 - fast_inv(1 + C * _u1 + D * _u1^2)) * (1 - fast_inv(1 + E * _u1))
                return _v2
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    F = A + _B_p * _v3
    return (; energy = _q2 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathGGA{:s12g_x}) = _ChannelSum()
kind(::MathGGA{:s12g_x}) = :exchange

@inline function _math_exchange_terms(_f::MathGGA{:s12g_x, _T, _P}) where {_T, _P}
    (; a0) = _f.params
    return (AttenuatedExchange{:erf, _T}(a0, 0, 0),)
end
