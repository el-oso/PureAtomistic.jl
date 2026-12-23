# Written by gen/convert.jl from math/mgga/mvsb_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:mvsb_x}) = Val(:mvsb_x)
_math_external(::Val{:mvsb_x}) = ()
_math_defaults(::Val{:mvsb_x}, ::Type{Float64}) = (; b = 0.0233, c1 = 7.8393, e1 = -1.6665, k0 = 0.174)
_math_defaults(::Val{:mvsb_x}, ::Type{Float32}) = (; b = 0.0233f0, c1 = 7.8393f0, e1 = -1.6665f0, k0 = 0.174f0)
_math_defaults(::Val{:mvsb_x}, ::Type{BigFloat}) = (; b = big"0.0233", c1 = big"7.8393", e1 = big"-1.6665", k0 = big"0.174")
_math_file(::Val{:mvsbs_x}) = Val(:mvsb_x)
_math_external(::Val{:mvsbs_x}) = ()
_math_defaults(::Val{:mvsbs_x}, ::Type{Float64}) = (; b = 0.0233, c1 = 6.3783, e1 = -2.38, k0 = 0.174)
_math_defaults(::Val{:mvsbs_x}, ::Type{Float32}) = (; b = 0.0233f0, c1 = 6.3783f0, e1 = -2.38f0, k0 = 0.174f0)
_math_defaults(::Val{:mvsbs_x}, ::Type{BigFloat}) = (; b = big"0.0233", c1 = big"6.3783", e1 = big"-2.3800", k0 = big"0.174")
_math_constants(::Val{:mvsb_x}, ::Type{Float64}) = (; _r1_8 = 0.125, _c1 = 0.21940410461360743, _c2 = 0.02742551307670093, _c3 = -0.9305257363491001, _c4 = 0.048138161121298796, _c5 = 0.002317282556140123, _c6 = 0.00027077715630730573)
_math_constants(::Val{:mvsb_x}, ::Type{Float32}) = (; _r1_8 = 0.125f0, _c1 = 0.2194041f0, _c2 = 0.027425513f0, _c3 = -0.9305257f0, _c4 = 0.04813816f0, _c5 = 0.0023172826f0, _c6 = 0.00027077715f0)
_math_constants(::Val{:mvsb_x}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01", _c1 = big"2.194041046136074334279731332855673864219669117561981130786455881979569809668721e-01", _c2 = big"2.742551307670092917849664166069592330274586396952476413483069852474462262085901e-02", _c3 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c4 = big"4.813816112129879465452227004724945769887555505910179714114873631665659442239905e-02", _c5 = big"2.317282556140122827084062411879904437889088436658598242745729362847918542170912e-03", _c6 = big"2.707771563073057199316877690157781995561749972074476089189616417811933436259943e-04")

@inline function _math_construct(::Val{:mvsb_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c4, _c5, _c6) = _math_constants(Val(:mvsb_x), _R)
    (; b, c1, e1) = _q
    _q1 = _c4 * e1
    _q2 = _c5 * c1
    _q3 = _c6 * b
    return MathMGGA{:mvsb_x, _T, _P}((; _q..., _q1, _q2, _q3), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:mvsb_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3, _r1_8) = _math_constants(Val(:mvsb_x), _R)
    (; _q1, _q2, _q3, k0) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _tau_s = _s.tau
    _v1 = (_tau_s - _r1_8 * (_sigma_s / _n_s)) * _math_rpow(_n_s, Val(-5), Val(3))
    _v2 = _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    _beta_ = _v1 / (-1 + (_c1 * _v1 + _c2 * _v2))
    f = _math_through(
        @inline(
            function (_u3)
                local f = (1 - _c1 * _u3) / _math_rpow0((1 + _q1 * _u3^2)^2 + _q2 * _u3^4, Val(1), Val(4))
                return f
            end
        ), _beta_
    )
    _v5 = _math_through(@inline((_u4) -> _math_rpow(1 + _q3 * _u4^2, Val(1), Val(8))), _v2)
    F = (1 + k0 * f) / _v5
    return (; energy = _c3 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathMGGA{:mvsb_x}) = _ChannelSum()
kind(::MathMGGA{:mvsb_x}) = :exchange
