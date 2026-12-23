# Written by gen/convert.jl from math/gga/pw91_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pw91_x}) = Val(:pw91_x)
_math_external(::Val{:pw91_x}) = ()
_math_defaults(::Val{:pw91_x}, ::Type{Float64}) = (; a = 0.19645, b = 7.7956, c = 0.2743, d = -0.1508, f = 0.004, g = 100.0)
_math_defaults(::Val{:pw91_x}, ::Type{Float32}) = (; a = 0.19645f0, b = 7.7956f0, c = 0.2743f0, d = -0.1508f0, f = 0.004f0, g = 100.0f0)
_math_defaults(::Val{:pw91_x}, ::Type{BigFloat}) = (; a = big"0.19645", b = big"7.7956", c = big"0.2743", d = big"-0.1508", f = big"0.004", g = big"100.0")
_math_file(::Val{:pw91_mod_x}) = Val(:pw91_x)
_math_external(::Val{:pw91_mod_x}) = ()
_math_defaults(::Val{:pw91_mod_x}, ::Type{Float64}) = (; a = 0.196447965321926, b = 7.795554179441508, c = 0.27429310429690007, d = -0.1508363141734433, f = 0.003968803415078377, g = 100.0)
_math_defaults(::Val{:pw91_mod_x}, ::Type{Float32}) = (; a = 0.19644797f0, b = 7.795554f0, c = 0.2742931f0, d = -0.15083632f0, f = 0.003968803f0, g = 100.0f0)
_math_defaults(::Val{:pw91_mod_x}, ::Type{BigFloat}) = (; a = big"1.964479653219259995317589342571127798983868597102884196185405487797484900749431e-01", b = big"7.795554179441507917926941835599713488031224591678111889624624951577321034719946e+00", c = big"2.742931042969000807090093808908392930636813857444066625480951111281151127293773e-01", d = big"-1.508363141734432905855525907673825029402245956209498724246383210046583226059217e-01", f = big"3.968803415078376982460968328588978585884836936433293784850500877287218549435602e-03", g = big"100.0")
_math_constants(::Val{:pw91_x}, ::Type{Float64}) = (; _c1 = 0.016455307846020558, _c2 = -0.9305257363491001, _c3 = -0.016455307846020558, _c4 = 0.00027077715630730573, _c5 = 0.1282782438530422)
_math_constants(::Val{:pw91_x}, ::Type{Float32}) = (; _c1 = 0.016455308f0, _c2 = -0.9305257f0, _c3 = -0.016455308f0, _c4 = 0.00027077715f0, _c5 = 0.12827824f0)
_math_constants(::Val{:pw91_x}, ::Type{BigFloat}) = (; _c1 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c2 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c3 = big"-1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c4 = big"2.707771563073057199316877690157781995561749972074476089189616417811933436259943e-04", _c5 = big"1.282782438530421943003109254455883701295729654143265303235955781047127363146449e-01")

@inline function _math_construct(::Val{:pw91_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c3, _c4, _c5) = _math_constants(Val(:pw91_x), _R)
    (; a, b, f, g) = _q
    _q5 = -g
    _q1 = _c3 * g
    _q2 = _c4 * f
    _q4 = (_c5 * b)^2
    _q3 = (_c5 * a) * (_c5 * b)
    _q7 = b^2
    _q6 = a * b
    return MathGGA{:pw91_x, _T, _P}((; _q..., _q5, _q1, _q2, _q4, _q3, _q7, _q6), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:pw91_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2) = _math_constants(Val(:pw91_x), _R)
    (; _q1, _q2, _q3, _q4, c, d) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _u1^2
                local num = _c1 * ((c + d * _math_exp(_q1 * _u1)) * _u1) - _q2 * _v2
                local den = 1 + _q3 * (_u1 * _b88_h(_q4 * _u1)) + _q2 * _v2
                return fast_div(num, den)
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    F = 1 + _v3
    return (; energy = _c2 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

@inline function _math_value(_f::MathGGA{:pw91_x}, _s2)
    (; _q5, _q6, _q7, c, d, f) = _f.params
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _u1^2
                local num = (c + d * _math_exp(_q5 * _u1)) * _u1 - f * _v2
                local den = 1 + _q6 * (_u1 * _b88_h(_q7 * _u1)) + f * _v2
                return fast_div(num, den)
            end
        ), _s2
    )
    F = 1 + _v3
    return F
end

_math_shape(::MathGGA{:pw91_x}) = _ChannelSum()
kind(::MathGGA{:pw91_x}) = :exchange
