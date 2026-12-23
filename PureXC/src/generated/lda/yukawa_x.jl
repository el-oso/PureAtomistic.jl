# Written by gen/convert.jl from math/lda/yukawa_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:yukawa_x}) = Val(:yukawa_x)
_math_density(::Val{:yukawa_x}) = 1.0e-13
_math_external(::Val{:yukawa_x}) = (:omega,)
_math_defaults(::Val{:yukawa_x}, ::Type{Float64}) = (; omega = 0.3)
_math_defaults(::Val{:yukawa_x}, ::Type{Float32}) = (; omega = 0.3f0)
_math_defaults(::Val{:yukawa_x}, ::Type{BigFloat}) = (; omega = big"0.3")
_math_constants(::Val{:yukawa_x}, ::Type{Float64}) = (; _c1 = 7.795554179441508)
_math_constants(::Val{:yukawa_x}, ::Type{Float32}) = (; _c1 = 7.795554f0)
_math_constants(::Val{:yukawa_x}, ::Type{BigFloat}) = (; _c1 = big"7.795554179441507917926941835599713488031224591678111889624624951577321034719946e+00")

@inline function _math_construct(::Val{:yukawa_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1) = _math_constants(Val(:yukawa_x), _R)
    (; omega) = _q
    _q1 = omega / _c1
    return MathLDA{:yukawa_x, _T, _P}((; _q..., _q1), (; slater_x = _math_build(Val(:slater_x), _P, _P)), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathLDA{:yukawa_x}, _s::MathChannel)
    _c = _f.components
    (; _q1) = _f.params
    _n_s = _s.n
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _a_ = fast_invcbrt(_u1)
                local a = _q1 * _a_
                local att = attenuation_yukawa(a)
                return _u1 * (_component_value(_c.slater_x, 2 * _u1) * att)
            end
        ), _n_s
    )
    return (; energy = _v2)
end

_math_shape(::MathLDA{:yukawa_x}) = _ChannelSum()
kind(::MathLDA{:yukawa_x}) = :exchange
