# Written by gen/convert.jl from math/gga/revtca_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:revtca_c}) = Val(:revtca_c)
_math_density(::Val{:revtca_c}) = 1.0e-14
_math_external(::Val{:revtca_c}) = ()
_math_defaults(::Val{:revtca_c}, ::Type{Float64}) = (;)
_math_defaults(::Val{:revtca_c}, ::Type{Float32}) = (;)
_math_defaults(::Val{:revtca_c}, ::Type{BigFloat}) = (;)
_math_constants(::Val{:revtca_c}, ::Type{Float64}) = (; _c1 = 2.4674011002723395, _rm1_6 = -0.16666666666666666, _r1_120 = 0.008333333333333333, _rm1_5040 = -0.0001984126984126984, _r1_362880 = 2.7557319223985893e-6, _rm1_39916800 = -2.505210838544172e-8, _c2 = 1.6059043836821613e-10, _c3 = -7.647163731819816e-13, _c4 = 2.8114572543455206e-15, _c5 = -8.22063524662433e-18, _c6 = 1.9572941063391263e-20)
_math_constants(::Val{:revtca_c}, ::Type{Float32}) = (; _c1 = 2.467401f0, _rm1_6 = -0.16666667f0, _r1_120 = 0.008333334f0, _rm1_5040 = -0.0001984127f0, _r1_362880 = 2.7557319f-6, _rm1_39916800 = -2.5052108f-8, _c2 = 1.6059044f-10, _c3 = -7.6471636f-13, _c4 = 2.8114574f-15, _c5 = -8.220635f-18, _c6 = 1.9572942f-20)
_math_constants(::Val{:revtca_c}, ::Type{BigFloat}) = (; _c1 = big"2.467401100272339654708622749969037783828424851810197656603337344055011205604786e+00", _rm1_6 = big"-1.666666666666666666666666666666666666666666666666666666666666666666666666666674e-01", _r1_120 = big"8.333333333333333333333333333333333333333333333333333333333333333333333333333396e-03", _rm1_5040 = big"-1.984126984126984126984126984126984126984126984126984126984126984126984126984127e-04", _r1_362880 = big"2.755731922398589065255731922398589065255731922398589065255731922398589065255725e-06", _rm1_39916800 = big"-2.505210838544171877505210838544171877505210838544171877505210838544171877505204e-08", _c2 = big"1.605904383682161459939237717015494793272571050348828126605904383682161459939241e-10", _c3 = big"-7.647163731819816475901131985788070444155100239756324412409068493724578380663013e-13", _c4 = big"2.811457254345520763198945583010320016233492735204531033973922240339918522302596e-15", _c5 = big"-8.220635246624329716955981236872280749220738991826114134426673217368182813750301e-18", _c6 = big"1.957294106339126123084757437350543035528747379006217651053969813659091146131011e-20")

@inline function _math_construct(::Val{:revtca_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathGGA{:revtca_c, _T, _P}(_q, (; tca_c = _math_build(Val(:tca_c), _P, _P)), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathGGA{:revtca_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1, _c2, _c3, _c4, _c5, _c6, _r1_120, _r1_362880, _rm1_39916800, _rm1_5040, _rm1_6) = _math_constants(Val(:revtca_c), _R)
    n = _p.n
    sigma = _p.sigma
    zeta = _p.z.zeta
    _v2_ = (sigma * _math_rpow(n, Val(-8), Val(3))) * _math_rpow(n, Val(2), Val(3))
    _v2 = _math_through(
        @inline(
            function (_u1)
                local v2 = _c1 * _u1
                local root2 = fast_sqrt(_math_max(v2, 1))
                local sinc = _math_select(_math_lt(v2, 1), _math_poly(_math_min(v2, 1), (1, _rm1_6, _r1_120, _rm1_5040, _r1_362880, _rm1_39916800, _c2, _c3, _c4, _c5, _c6)), fast_div(_math_sin(root2), root2))
                return sinc^2
            end
        ), _v2_
    )
    return n * (_component_per_particle(_c.tca_c, _p) * (1 - _math_ipow(zeta, Val(4)) * (1 - _v2)))
end

@inline function _math_total(_f::MathGGA{:revtca_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    n = _p.n
    return n * _component_per_particle(_c.tca_c, _p)
end

_math_shape(::MathGGA{:revtca_c}) = _ReducedTotal()
kind(::MathGGA{:revtca_c}) = :correlation
