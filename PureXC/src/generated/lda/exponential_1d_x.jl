# Written by gen/convert.jl from math/lda/exponential_1d_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:exponential_1d_x}) = Val(:exponential_1d_x)
_math_external(::Val{:exponential_1d_x}) = (:b,)
_math_defaults(::Val{:exponential_1d_x}, ::Type{Float64}) = (; b = 1.0)
_math_defaults(::Val{:exponential_1d_x}, ::Type{Float32}) = (; b = 1.0f0)
_math_defaults(::Val{:exponential_1d_x}, ::Type{BigFloat}) = (; b = big"1.0")
_math_constants(::Val{:exponential_1d_x}, ::Type{Float64}) = (; _c1 = 6.283185307179586)
_math_constants(::Val{:exponential_1d_x}, ::Type{Float32}) = (; _c1 = 6.2831855f0)
_math_constants(::Val{:exponential_1d_x}, ::Type{BigFloat}) = (; _c1 = big"6.283185307179586476925286766559005768394338798750211641949889184615632812572396e+00")

@inline function _math_construct(::Val{:exponential_1d_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1) = _math_constants(Val(:exponential_1d_x), _R)
    (; b) = _q
    _q1 = _c1 * b
    _q3 = (-1) / _q1
    _q2 = 1 / _q1
    return MathLDA{:exponential_1d_x, _T, _P}((; _q..., _q1, _q3, _q2), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathLDA{:exponential_1d_x}, _s::MathChannel)
    (; _q1, _q2, _q3) = _f.params
    _n_s = _s.n
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _R = _math_type(_u1)
                local u = _q1 * _u1
                local _v2 = _math_integral(@inline((v) -> (1 - _q2 * fast_div(v, _u1)) * _math_expint_e1x(v^2)), convert(_R, 0), u)
                return _u1 * _v2
            end
        ), _n_s
    )
    return (; energy = _q3 * _v3)
end

_math_shape(::MathLDA{:exponential_1d_x}) = _ChannelSum()
kind(::MathLDA{:exponential_1d_x}) = :exchange
