# Written by gen/convert.jl from math/gga/dk_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:dk_k}) = Val(:dk_k)
_math_density(::Val{:dk_k}) = 1.0e-14
_math_external(::Val{:dk_k}) = ()
_math_defaults(::Val{:dk_k}, ::Type{Float64}) = (; den = (1.0, -0.05, 9.99802, 2.96805), num = (1.0, 0.95, 14.281111, -19.57962, 26.64765))
_math_defaults(::Val{:dk_k}, ::Type{Float32}) = (; den = (1.0f0, -0.05f0, 9.99802f0, 2.96805f0), num = (1.0f0, 0.95f0, 14.281111f0, -19.57962f0, 26.64765f0))
_math_defaults(::Val{:dk_k}, ::Type{BigFloat}) = (; den = (big"1.0", big"-0.05", big"9.99802", big"2.96805"), num = (big"1.0", big"0.95", big"14.281111", big"-19.57962", big"26.64765"))
_math_constants(::Val{:dk_k}, ::Type{Float64}) = (; _c1 = 0.0030472792307445476, _c2 = 4.557799872345597)
_math_constants(::Val{:dk_k}, ::Type{Float32}) = (; _c1 = 0.0030472793f0, _c2 = 4.5578f0)
_math_constants(::Val{:dk_k}, ::Type{BigFloat}) = (; _c1 = big"3.047279230744547686499626851188435922527318218836084903870077613860513624539875e-03", _c2 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00")

@inline function _math_construct(::Val{:dk_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathGGA{:dk_k, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:dk_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2) = _math_constants(Val(:dk_k), _R)
    (; den, num) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v_ = _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    F = _math_through(
        @inline(
            function (_u1)
                local v = _c1 * _u1
                local F = fast_div(_math_poly(v, num), _math_poly(v, den))
                return F
            end
        ), _v_
    )
    return (; energy = _c2 * (_math_rpow(_n_s, Val(5), Val(3)) * F))
end

_math_shape(::MathGGA{:dk_k}) = _ChannelSum()
kind(::MathGGA{:dk_k}) = :kinetic
