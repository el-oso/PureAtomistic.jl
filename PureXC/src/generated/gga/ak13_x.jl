# Written by gen/convert.jl from math/gga/ak13_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:ak13_x}) = Val(:ak13_x)
_math_external(::Val{:ak13_x}) = ()
_math_defaults(::Val{:ak13_x}, ::Type{Float64}) = (;)
_math_defaults(::Val{:ak13_x}, ::Type{Float32}) = (;)
_math_defaults(::Val{:ak13_x}, ::Type{BigFloat}) = (;)
_math_constants(::Val{:ak13_x}, ::Type{Float64}) = (; _c1 = 0.1282782438530422, _r1_10000 = 0.0001, _c2 = 0.016455307846020558, mu = 0.12345679012345678, _c3 = 0.7513382878708584, _c4 = -1.3139588748464925, _c5 = 1.934046952889554, B1 = 1.7495901559886304, _c7 = 1.6261333658651738, _c8 = -0.9305257363491001)
_math_constants(::Val{:ak13_x}, ::Type{Float32}) = (; _c1 = 0.12827824f0, _r1_10000 = 0.0001f0, _c2 = 0.016455308f0, mu = 0.12345679f0, _c3 = 0.7513383f0, _c4 = -1.3139589f0, _c5 = 1.934047f0, B1 = 1.7495902f0, _c7 = 1.6261333f0, _c8 = -0.9305257f0)
_math_constants(::Val{:ak13_x}, ::Type{BigFloat}) = (; _c1 = big"1.282782438530421943003109254455883701295729654143265303235955781047127363146449e-01", _r1_10000 = big"1.000000000000000000000000000000000000000000000000000000000000000000000000000005e-04", _c2 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", mu = big"1.234567901234567901234567901234567901234567901234567901234567901234567901234566e-01", _c3 = big"7.513382878708584438369518157881143493661587534136084658402321381956646219232358e-01", _c4 = big"-1.31395887484649246812331475470858564400532631741774250479544862538783609826713e+00", _c5 = big"1.934046952889553996474279645356255768169863077951199882982207091174502260182804e+00", B1 = big"1.749590155988630467920817211823142278979231087074130511927377856638242824093391e+00", _c7 = big"1.626133365865173677797360421699685488855774296950673721803921066514786033969923e+00", _c8 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:ak13_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathGGA{:ak13_x, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:ak13_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; B1, _c1, _c2, _c3, _c4, _c5, _c7, _c8, _r1_10000, mu) = _math_constants(Val(:ak13_x), _R)
    _n_s = _s.n
    _sigma_s = _s.sigma
    F = _math_through(
        @inline(
            function (_u1)
                local _v2 = _c1 * fast_sqrt(_u1)
                local _v3 = _math_max_from(Val(2), _v2, _r1_10000)
                local _v4 = fast_log1p(_v3)
                local F = _math_select(_math_lt_from(Val(2), _v2, _r1_10000), 1 + _c2 * (_u1 * _math_poly(_v2, (mu, _c3, _c4, _c5))), 1 + B1 * (_v3 * _v4) - _c7 * (_v3 * fast_log1p(_v4)))
                return F
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    return (; energy = _c8 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathGGA{:ak13_x}) = _ChannelSum()
kind(::MathGGA{:ak13_x}) = :exchange
