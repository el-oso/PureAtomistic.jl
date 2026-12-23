# Written by gen/convert.jl from math/gga/wc_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:wc_x}) = Val(:wc_x)
_math_external(::Val{:wc_x}) = ()
_math_defaults(::Val{:wc_x}, ::Type{Float64}) = (; kappa = 0.804, mu = 0.2195149727645171)
_math_defaults(::Val{:wc_x}, ::Type{Float32}) = (; kappa = 0.804f0, mu = 0.21951497f0)
_math_defaults(::Val{:wc_x}, ::Type{BigFloat}) = (; kappa = big"0.8040", mu = big"0.2195149727645171")
_math_constants(::Val{:wc_x}, ::Type{Float64}) = (; _c1 = 0.002031519487163032, _c2 = -0.016455307846020558, _c3 = -0.9305257363491001, mug = 0.12345679012345678, _c4 = 0.016455307846020558, _r1606_18225 = 0.08812071330589849, _c5 = 0.00027077715630730573)
_math_constants(::Val{:wc_x}, ::Type{Float32}) = (; _c1 = 0.0020315195f0, _c2 = -0.016455308f0, _c3 = -0.9305257f0, mug = 0.12345679f0, _c4 = 0.016455308f0, _r1606_18225 = 0.088120714f0, _c5 = 0.00027077715f0)
_math_constants(::Val{:wc_x}, ::Type{BigFloat}) = (; _c1 = big"2.03151948716303179099975123412562394835154547922405660258005174257367574969325e-03", _c2 = big"-1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c3 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", mug = big"1.234567901234567901234567901234567901234567901234567901234567901234567901234566e-01", _c4 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _r1606_18225 = big"8.812071330589849108367626886145404663923182441700960219478737997256515775034255e-02", _c5 = big"2.707771563073057199316877690157781995561749972074476089189616417811933436259943e-04")

@inline function _math_construct(::Val{:wc_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c4, _c5, _r1606_18225, mug) = _math_constants(Val(:wc_x), _R)
    (; kappa, mu) = _q
    _q3 = 1 + kappa
    _q4 = kappa^2
    _q5 = mu - mug
    _q1 = _c4 * _q5
    _c_p = -_r1606_18225 + _q5
    _q2 = _c5 * _c_p
    return MathGGA{:wc_x, _T, _P}((; _q..., _q3, _q4, _q5, _q1, _c_p, _q2), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:wc_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3) = _math_constants(Val(:wc_x), _R)
    (; _q1, _q2, _q3, _q4, kappa) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v2 = _math_through(
        @inline(
            function (_u1)
                local x = _c1 * _u1 + _q1 * (_u1 * _math_exp(_c2 * _u1)) + _math_log(1 + _q2 * _u1^2)
                return fast_inv(kappa + x)
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    F = _q3 - _q4 * _v2
    return (; energy = _c3 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

@inline function _math_value(_f::MathGGA{:wc_x}, _s2)
    _R = _math_type(_s2)
    (; mug) = _math_constants(Val(:wc_x), _R)
    (; _c_p, _q3, _q4, _q5, kappa) = _f.params
    _v2 = _math_through(
        @inline(
            function (_u1)
                local x = mug * _u1 + _q5 * (_u1 * _math_exp(-_u1)) + _math_log(1 + _c_p * _u1^2)
                return fast_inv(kappa + x)
            end
        ), _s2
    )
    F = _q3 - _q4 * _v2
    return F
end

_math_shape(::MathGGA{:wc_x}) = _ChannelSum()
kind(::MathGGA{:wc_x}) = :exchange
