# Written by gen/convert.jl from math/gga/vmt84_pbe_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:vmt84_pbe_x}) = Val(:vmt84_pbe_x)
_math_external(::Val{:vmt84_pbe_x}) = ()
_math_defaults(::Val{:vmt84_pbe_x}, ::Type{Float64}) = (; alpha = 7.4e-5, mu = 0.2195149727645171)
_math_defaults(::Val{:vmt84_pbe_x}, ::Type{Float32}) = (; alpha = 7.4f-5, mu = 0.21951497f0)
_math_defaults(::Val{:vmt84_pbe_x}, ::Type{BigFloat}) = (; alpha = big"0.000074", mu = big"0.2195149727645171")
_math_file(::Val{:vmt84_ge_x}) = Val(:vmt84_pbe_x)
_math_external(::Val{:vmt84_ge_x}) = ()
_math_defaults(::Val{:vmt84_ge_x}, ::Type{Float64}) = (; alpha = 2.3e-5, mu = 0.12345679012345678)
_math_defaults(::Val{:vmt84_ge_x}, ::Type{Float32}) = (; alpha = 2.3f-5, mu = 0.12345679f0)
_math_defaults(::Val{:vmt84_ge_x}, ::Type{BigFloat}) = (; alpha = big"0.000023", mu = big"1.234567901234567901234567901234567901234567901234567901234567901234567901234566e-01")
_math_constants(::Val{:vmt84_pbe_x}, ::Type{Float64}) = (; _c1 = 0.1282782438530422, _r1_100 = 0.01, _c2 = -0.9305257363491001, _c3 = -0.016455307846020558, _c4 = 0.016455307846020558, _c5 = 4.455721464706743e-6, _c6 = 1.206507587510715e-9, _c7 = -0.00027077715630730573)
_math_constants(::Val{:vmt84_pbe_x}, ::Type{Float32}) = (; _c1 = 0.12827824f0, _r1_100 = 0.01f0, _c2 = -0.9305257f0, _c3 = -0.016455308f0, _c4 = 0.016455308f0, _c5 = 4.4557214f-6, _c6 = 1.2065076f-9, _c7 = -0.00027077715f0)
_math_constants(::Val{:vmt84_pbe_x}, ::Type{BigFloat}) = (; _c1 = big"1.282782438530421943003109254455883701295729654143265303235955781047127363146449e-01", _r1_100 = big"9.999999999999999999999999999999999999999999999999999999999999999999999999999995e-03", _c2 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c3 = big"-1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c4 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c5 = big"4.455721464706742703625339959686933221279427887863829304760432062488568869597198e-06", _c6 = big"1.206507587510714855838200325311112042185582728370419681044441047377836523380152e-09", _c7 = big"-2.707771563073057199316877690157781995561749972074476089189616417811933436259943e-04")

@inline function _math_construct(::Val{:vmt84_pbe_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c3, _c4, _c5, _c6, _c7) = _math_constants(Val(:vmt84_pbe_x), _R)
    (; alpha, mu) = _q
    _q6 = -alpha
    _q2 = _c3 * alpha
    _q1 = _c4 * mu
    _q3 = _c4 * alpha
    _q4 = _c5 * alpha^2 / 2
    _q5 = _c6 * alpha^3 / 6
    _q7 = _c7 * alpha
    return MathGGA{:vmt84_pbe_x, _T, _P}((; _q..., _q6, _q2, _q1, _q3, _q4, _q5, _q7), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:vmt84_pbe_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _r1_100) = _math_constants(Val(:vmt84_pbe_x), _R)
    (; _q1, _q2, _q3, _q4, _q5, _q6, _q7) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    F = _math_through(
        @inline(
            function (_u1)
                local Fvmt = 1 + _q1 * fast_div(_u1 * _math_exp(_q2 * _u1), 1 + _q1 * _u1)
                local _v2 = _c1 * fast_sqrt(_u1)
                local _v3 = _math_max(_v2, _r1_100)
                local g = _math_select(_math_lt(_v2, _r1_100), _q3 * _u1 - _q4 * _u1^3 + _q5 * _math_ipow(_u1, Val(5)), -fast_div(_math_expm1(_q6 * _math_ipow(_v3, Val(4))), _v3^2))
                local _h_ = _math_expm1(_q7 * _u1^2)
                local F = Fvmt + g + _h_
                return F
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    return (; energy = _c2 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathGGA{:vmt84_pbe_x}) = _ChannelSum()
kind(::MathGGA{:vmt84_pbe_x}) = :exchange
