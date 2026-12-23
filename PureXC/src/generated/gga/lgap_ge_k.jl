# Written by gen/convert.jl from math/gga/lgap_ge_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lgap_ge_k}) = Val(:lgap_ge_k)
_math_external(::Val{:lgap_ge_k}) = ()
_math_defaults(::Val{:lgap_ge_k}, ::Type{Float64}) = (; mu1 = 0.0131, mu2 = 0.18528, mu3 = 0.0262)
_math_defaults(::Val{:lgap_ge_k}, ::Type{Float32}) = (; mu1 = 0.0131f0, mu2 = 0.18528f0, mu3 = 0.0262f0)
_math_defaults(::Val{:lgap_ge_k}, ::Type{BigFloat}) = (; mu1 = big"0.0131", mu2 = big"0.18528", mu3 = big"0.0262")
_math_constants(::Val{:lgap_ge_k}, ::Type{Float64}) = (; _c1 = 4.557799872345597, _c2 = 0.1282782438530422, _c3 = 0.016455307846020558, _c4 = 0.0021108579925487037)
_math_constants(::Val{:lgap_ge_k}, ::Type{Float32}) = (; _c1 = 4.5578f0, _c2 = 0.12827824f0, _c3 = 0.016455308f0, _c4 = 0.002110858f0)
_math_constants(::Val{:lgap_ge_k}, ::Type{BigFloat}) = (; _c1 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c2 = big"1.282782438530421943003109254455883701295729654143265303235955781047127363146449e-01", _c3 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c4 = big"2.110857992548703571747488816869325810507474472338469767616854831128606686713226e-03")

@inline function _math_construct(::Val{:lgap_ge_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2, _c3, _c4) = _math_constants(Val(:lgap_ge_k), _R)
    (; mu1, mu2, mu3) = _q
    _q1 = _c2 * mu1
    _q2 = _c3 * mu2
    _q3 = _c4 * mu3
    return MathGGA{:lgap_ge_k, _T, _P}((; _q..., _q1, _q2, _q3), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:lgap_ge_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:lgap_ge_k), _R)
    (; _q1, _q2, _q3) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    F = _math_through(
        @inline(
            function (_u1)
                local F = 1 + _q1 * fast_sqrt(_u1) + _q2 * _u1 + _q3 * _math_rpow(_u1, Val(3), Val(2))
                return F
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    return (; energy = _c1 * (_math_rpow(_n_s, Val(5), Val(3)) * F))
end

_math_shape(::MathGGA{:lgap_ge_k}) = _ChannelSum()
kind(::MathGGA{:lgap_ge_k}) = :kinetic
