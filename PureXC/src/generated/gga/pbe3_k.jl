# Written by gen/convert.jl from math/gga/pbe3_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pbe3_k}) = Val(:pbe3_k)
_math_external(::Val{:pbe3_k}) = ()
_math_defaults(::Val{:pbe3_k}, ::Type{Float64}) = (; a = 4.1355, c1 = -3.7425, c2 = 50.258, c3 = 0.0)
_math_defaults(::Val{:pbe3_k}, ::Type{Float32}) = (; a = 4.1355f0, c1 = -3.7425f0, c2 = 50.258f0, c3 = 0.0f0)
_math_defaults(::Val{:pbe3_k}, ::Type{BigFloat}) = (; a = big"4.1355", c1 = big"-3.7425", c2 = big"50.258", c3 = big"0.0")
_math_file(::Val{:pbe2_k}) = Val(:pbe3_k)
_math_external(::Val{:pbe2_k}) = ()
_math_defaults(::Val{:pbe2_k}, ::Type{Float64}) = (; a = 0.2942, c1 = 2.0309, c2 = 0.0, c3 = 0.0)
_math_defaults(::Val{:pbe2_k}, ::Type{Float32}) = (; a = 0.2942f0, c1 = 2.0309f0, c2 = 0.0f0, c3 = 0.0f0)
_math_defaults(::Val{:pbe2_k}, ::Type{BigFloat}) = (; a = big"0.2942", c1 = big"2.0309", c2 = big"0.0", c3 = big"0.0")
_math_file(::Val{:pbe4_k}) = Val(:pbe3_k)
_math_external(::Val{:pbe4_k}) = ()
_math_defaults(::Val{:pbe4_k}, ::Type{Float64}) = (; a = 1.7107, c1 = -7.2333, c2 = 61.645, c3 = -93.683)
_math_defaults(::Val{:pbe4_k}, ::Type{Float32}) = (; a = 1.7107f0, c1 = -7.2333f0, c2 = 61.645f0, c3 = -93.683f0)
_math_defaults(::Val{:pbe4_k}, ::Type{BigFloat}) = (; a = big"1.7107", c1 = big"-7.2333", c2 = big"61.645", c3 = big"-93.683")
_math_constants(::Val{:pbe3_k}, ::Type{Float64}) = (; _c1 = 4.557799872345597, _c2 = 0.016455307846020558, _c3 = 0.00027077715630730573, _c4 = 4.455721464706743e-6)
_math_constants(::Val{:pbe3_k}, ::Type{Float32}) = (; _c1 = 4.5578f0, _c2 = 0.016455308f0, _c3 = 0.00027077715f0, _c4 = 4.4557214f-6)
_math_constants(::Val{:pbe3_k}, ::Type{BigFloat}) = (; _c1 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c2 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c3 = big"2.707771563073057199316877690157781995561749972074476089189616417811933436259943e-04", _c4 = big"4.455721464706742703625339959686933221279427887863829304760432062488568869597198e-06")

@inline function _math_construct(::Val{:pbe3_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2, _c3, _c4) = _math_constants(Val(:pbe3_k), _R)
    (; a, c1, c2, c3) = _q
    _q1 = _c2 * a
    _q2 = _c2 * c1
    _q3 = _c3 * c2
    _q4 = _c4 * c3
    return MathGGA{:pbe3_k, _T, _P}((; _q..., _q1, _q2, _q3, _q4), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:pbe3_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:pbe3_k), _R)
    (; _q1, _q2, _q3, _q4) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _w_ = fast_div(_u1, 1 + _q1 * _u1)
                return 1 + _q2 * _w_ + _q3 * _w_^2 + _q4 * _w_^3
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    return (; energy = _c1 * (_math_rpow(_n_s, Val(5), Val(3)) * _v2))
end

_math_shape(::MathGGA{:pbe3_k}) = _ChannelSum()
kind(::MathGGA{:pbe3_k}) = :kinetic
