# Written by gen/convert.jl from math/mgga/mvs_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:mvs_x}) = Val(:mvs_x)
_math_external(::Val{:mvs_x}) = ()
_math_defaults(::Val{:mvs_x}, ::Type{Float64}) = (; a0 = 0.0, b = 0.0233, c1 = 0.7438, e1 = -1.6665, k0 = 0.174)
_math_defaults(::Val{:mvs_x}, ::Type{Float32}) = (; a0 = 0.0f0, b = 0.0233f0, c1 = 0.7438f0, e1 = -1.6665f0, k0 = 0.174f0)
_math_defaults(::Val{:mvs_x}, ::Type{BigFloat}) = (; a0 = big"0.0", b = big"0.0233", c1 = big"0.7438", e1 = big"-1.6665", k0 = big"0.174")
_math_file(::Val{:mvsh_x}) = Val(:mvs_x)
_math_external(::Val{:mvsh_x}) = ()
_math_defaults(::Val{:mvsh_x}, ::Type{Float64}) = (; a0 = 0.25, b = 0.0233, c1 = 0.7438, e1 = -1.6665, k0 = 0.174)
_math_defaults(::Val{:mvsh_x}, ::Type{Float32}) = (; a0 = 0.25f0, b = 0.0233f0, c1 = 0.7438f0, e1 = -1.6665f0, k0 = 0.174f0)
_math_defaults(::Val{:mvsh_x}, ::Type{BigFloat}) = (; a0 = big"0.25", b = big"0.0233", c1 = big"0.7438", e1 = big"-1.6665", k0 = big"0.174")
_math_constants(::Val{:mvs_x}, ::Type{Float64}) = (; _r1_8 = 0.125, _c1 = 0.21940410461360743, _c2 = 0.048138161121298796, _c3 = 0.002317282556140123, _c4 = 0.00027077715630730573, _c5 = -0.9305257363491001)
_math_constants(::Val{:mvs_x}, ::Type{Float32}) = (; _r1_8 = 0.125f0, _c1 = 0.2194041f0, _c2 = 0.04813816f0, _c3 = 0.0023172826f0, _c4 = 0.00027077715f0, _c5 = -0.9305257f0)
_math_constants(::Val{:mvs_x}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01", _c1 = big"2.194041046136074334279731332855673864219669117561981130786455881979569809668721e-01", _c2 = big"4.813816112129879465452227004724945769887555505910179714114873631665659442239905e-02", _c3 = big"2.317282556140122827084062411879904437889088436658598242745729362847918542170912e-03", _c4 = big"2.707771563073057199316877690157781995561749972074476089189616417811933436259943e-04", _c5 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:mvs_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2, _c3, _c4, _c5) = _math_constants(Val(:mvs_x), _R)
    (; a0, b, c1, e1) = _q
    _q1 = _c2 * e1
    _q2 = _c3 * c1
    _q3 = _c4 * b
    _q4 = _c5 * (1 - a0)
    return MathMGGA{:mvs_x, _T, _P}((; _q..., _q1, _q2, _q3, _q4), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:mvs_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _r1_8) = _math_constants(Val(:mvs_x), _R)
    (; _q1, _q2, _q3, _q4, k0) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _tau_s = _s.tau
    f = _math_through(
        @inline(
            function (_u1)
                local f = fast_div(1 - _c1 * _u1, _math_rpow0((1 + _q1 * _u1^2)^2 + _q2 * _math_ipow(_u1, Val(4)), Val(1), Val(4)))
                return f
            end
        ), (_tau_s - _r1_8 * fast_div(_sigma_s, _n_s)) * _math_rpow(_n_s, Val(-5), Val(3))
    )
    _v3 = _math_through(@inline((_u2) -> _math_rpow(1 + _q3 * _u2^2, Val(1), Val(8))), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3)))
    F = fast_div(1 + k0 * f, _v3)
    return (; energy = _q4 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathMGGA{:mvs_x}) = _ChannelSum()
kind(::MathMGGA{:mvs_x}) = :exchange

@inline function _math_exchange_terms(_f::MathMGGA{:mvs_x, _T, _P}) where {_T, _P}
    (; a0) = _f.params
    return (AttenuatedExchange{:erf, _T}(a0, 0, 0),)
end
