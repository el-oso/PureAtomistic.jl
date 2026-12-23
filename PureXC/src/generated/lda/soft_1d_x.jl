# Written by gen/convert.jl from math/lda/soft_1d_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:soft_1d_x}) = Val(:soft_1d_x)
_math_density(::Val{:soft_1d_x}) = 1.0e-14
_math_external(::Val{:soft_1d_x}) = (:b,)
_math_defaults(::Val{:soft_1d_x}, ::Type{Float64}) = (; b = 1.0)
_math_defaults(::Val{:soft_1d_x}, ::Type{Float32}) = (; b = 1.0f0)
_math_defaults(::Val{:soft_1d_x}, ::Type{BigFloat}) = (; b = big"1.0")
_math_constants(::Val{:soft_1d_x}, ::Type{Float64}) = (; _c1 = 1.5707963267948966, _c2 = 6.283185307179586, _c3 = 3.141592653589793, _r1_2 = 0.5)
_math_constants(::Val{:soft_1d_x}, ::Type{Float32}) = (; _c1 = 1.5707964f0, _c2 = 6.2831855f0, _c3 = 3.1415927f0, _r1_2 = 0.5f0)
_math_constants(::Val{:soft_1d_x}, ::Type{BigFloat}) = (; _c1 = big"1.570796326794896619231321691639751442098584699687552910487472296153908203143099e+00", _c2 = big"6.283185307179586476925286766559005768394338798750211641949889184615632812572396e+00", _c3 = big"3.141592653589793238462643383279502884197169399375105820974944592307816406286198e+00", _r1_2 = big"5e-01")

@inline function _math_construct(::Val{:soft_1d_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2, _c3, _r1_2) = _math_constants(Val(:soft_1d_x), _R)
    (; b) = _q
    _q1 = _c2 * b
    _q2 = 1 / (_c3 * b)
    _q3 = _r1_2 * ((-1) / (_c3 * b))
    return MathLDA{:soft_1d_x, _T, _P}((; _q..., _q1, _q2, _q3), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathLDA{:soft_1d_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:soft_1d_x), _R)
    (; _q1, _q2, _q3) = _f.params
    _n_s = _s.n
    _v3 = _math_through(
        @inline(
            function (_u1)
                local u = _q1 * _u1
                return _math_branch(
                    _math_lt(u, 2), @inline(
                        function ()
                            local _R = _math_type(_u1)
                            local near = _math_min(u, 2)
                            local I_near = _math_integral(@inline((v) -> (1 - fast_div(v, near)) * besselk0(v)), convert(_R, 0), near)
                            return 2 * (_u1 * I_near)
                        end
                    ), @inline(
                        function ()
                            local _R = _math_type(_u1)
                            local far = _math_max(u, 2)
                            local _v2 = _math_integral(@inline((v) -> besselk0(v)), far, typemax(_R))
                            local E_far = 2 * (_u1 * (_c1 - _v2)) - _q2 * (1 - far * besselk1(far))
                            return E_far
                        end
                    ), zero(_u1)
                )
            end
        ), _n_s
    )
    return (; energy = _q3 * _v3)
end

_math_shape(::MathLDA{:soft_1d_x}) = _ChannelSum()
kind(::MathLDA{:soft_1d_x}) = :exchange
