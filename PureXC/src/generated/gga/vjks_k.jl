# Written by gen/convert.jl from math/gga/vjks_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:vjks_k}) = Val(:vjks_k)
_math_density(::Val{:vjks_k}) = 1.0e-14
_math_external(::Val{:vjks_k}) = ()
_math_defaults(::Val{:vjks_k}, ::Type{Float64}) = (; c1 = 0.8944, c2 = 0.6511, c3 = 0.0431)
_math_defaults(::Val{:vjks_k}, ::Type{Float32}) = (; c1 = 0.8944f0, c2 = 0.6511f0, c3 = 0.0431f0)
_math_defaults(::Val{:vjks_k}, ::Type{BigFloat}) = (; c1 = big"0.8944", c2 = big"0.6511", c3 = big"0.0431")
_math_constants(::Val{:vjks_k}, ::Type{Float64}) = (; _c1 = 4.557799872345597, _c2 = 0.016455307846020558, _c3 = 4.455721464706743e-6, _c4 = 0.00027077715630730573)
_math_constants(::Val{:vjks_k}, ::Type{Float32}) = (; _c1 = 4.5578f0, _c2 = 0.016455308f0, _c3 = 4.4557214f-6, _c4 = 0.00027077715f0)
_math_constants(::Val{:vjks_k}, ::Type{BigFloat}) = (; _c1 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c2 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c3 = big"4.455721464706742703625339959686933221279427887863829304760432062488568869597198e-06", _c4 = big"2.707771563073057199316877690157781995561749972074476089189616417811933436259943e-04")

@inline function _math_construct(::Val{:vjks_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2, _c3, _c4) = _math_constants(Val(:vjks_k), _R)
    (; c1, c2, c3) = _q
    _q1 = _c2 * c1
    _q2 = _c3 * c3
    _q3 = _c2 * c2
    _q4 = _c4 * c3
    return MathGGA{:vjks_k, _T, _P}((; _q..., _q1, _q2, _q3, _q4), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:vjks_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:vjks_k), _R)
    (; _q1, _q2, _q3, _q4) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_div(1 + _q1 * _u1 - _q2 * _u1^3, 1 + _q3 * _u1 + _q4 * _u1^2)
                return _v2
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    return (; energy = _c1 * (_math_rpow(_n_s, Val(5), Val(3)) * _v3))
end

_math_shape(::MathGGA{:vjks_k}) = _ChannelSum()
kind(::MathGGA{:vjks_k}) = :kinetic
