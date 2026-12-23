# Written by gen/convert.jl from math/lda/lda_x_erf.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lda_x_erf}) = Val(:lda_x_erf)
_math_external(::Val{:lda_x_erf}) = (:omega,)
_math_defaults(::Val{:lda_x_erf}, ::Type{Float64}) = (; omega = 0.3)
_math_defaults(::Val{:lda_x_erf}, ::Type{Float32}) = (; omega = 0.3f0)
_math_defaults(::Val{:lda_x_erf}, ::Type{BigFloat}) = (; omega = big"0.3")
_math_constants(::Val{:lda_x_erf}, ::Type{Float64}) = (; _c1 = 7.795554179441508)
_math_constants(::Val{:lda_x_erf}, ::Type{Float32}) = (; _c1 = 7.795554f0)
_math_constants(::Val{:lda_x_erf}, ::Type{BigFloat}) = (; _c1 = big"7.795554179441507917926941835599713488031224591678111889624624951577321034719946e+00")

@inline function _math_construct(::Val{:lda_x_erf}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1) = _math_constants(Val(:lda_x_erf), _R)
    (; omega) = _q
    _q1 = omega / _c1
    return MathLDA{:lda_x_erf, _T, _P}((; _q..., _q1), (; slater_x = _math_build(Val(:slater_x), _P, _P)), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathLDA{:lda_x_erf}, _s::MathChannel)
    _c = _f.components
    (; _q1) = _f.params
    _n_s = _s.n
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _a_ = fast_invcbrt(_u1)
                local a = _q1 * _a_
                local att = attenuation_erf(a)
                return _u1 * (_component_value(_c.slater_x, 2 * _u1) * att)
            end
        ), _n_s
    )
    return (; energy = _v2)
end

_math_shape(::MathLDA{:lda_x_erf}) = _ChannelSum()
kind(::MathLDA{:lda_x_erf}) = :exchange
