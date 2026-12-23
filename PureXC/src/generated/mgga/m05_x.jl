# Written by gen/convert.jl from math/mgga/m05_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:m05_x}) = Val(:m05_x)
_math_external(::Val{:m05_x}) = ()
_math_defaults(::Val{:m05_x}, ::Type{Float64}) = (; a0 = 0.28, a = (1.0, 0.08151, -0.43956, -3.22422, 2.01819, 8.79431, -0.00295, 9.82029, -4.82351, -48.17574, 3.64802, 34.02248))
_math_defaults(::Val{:m05_x}, ::Type{Float32}) = (; a0 = 0.28f0, a = (1.0f0, 0.08151f0, -0.43956f0, -3.22422f0, 2.01819f0, 8.79431f0, -0.00295f0, 9.82029f0, -4.82351f0, -48.17574f0, 3.64802f0, 34.02248f0))
_math_defaults(::Val{:m05_x}, ::Type{BigFloat}) = (; a0 = big"0.28", a = (big"1.0", big"0.08151", big"-0.43956", big"-3.22422", big"2.01819", big"8.79431", big"-0.00295", big"9.82029", big"-4.82351", big"-48.17574", big"3.64802", big"34.02248"))
_math_file(::Val{:m05_2x_x}) = Val(:m05_x)
_math_external(::Val{:m05_2x_x}) = ()
_math_defaults(::Val{:m05_2x_x}, ::Type{Float64}) = (; a0 = 0.56, a = (1.0, -0.56833, -1.30057, 5.5007, 9.06402, -32.21075, -23.73298, 70.22996, 29.88614, -60.25778, -13.22205, 15.23694))
_math_defaults(::Val{:m05_2x_x}, ::Type{Float32}) = (; a0 = 0.56f0, a = (1.0f0, -0.56833f0, -1.30057f0, 5.5007f0, 9.06402f0, -32.21075f0, -23.73298f0, 70.22996f0, 29.88614f0, -60.25778f0, -13.22205f0, 15.23694f0))
_math_defaults(::Val{:m05_2x_x}, ::Type{BigFloat}) = (; a0 = big"0.56", a = (big"1.0", big"-0.56833", big"-1.30057", big"5.50070", big"9.06402", big"-32.21075", big"-23.73298", big"70.22996", big"29.88614", big"-60.25778", big"-13.22205", big"15.23694"))
_math_constants(::Val{:m05_x}, ::Type{Float64}) = (; _c1 = 0.016455307846020558, cf = 4.557799872345597, _c3 = -0.9305257363491001)
_math_constants(::Val{:m05_x}, ::Type{Float32}) = (; _c1 = 0.016455308f0, cf = 4.5578f0, _c3 = -0.9305257f0)
_math_constants(::Val{:m05_x}, ::Type{BigFloat}) = (; _c1 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", cf = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c3 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:m05_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c3) = _math_constants(Val(:m05_x), _R)
    (; a0) = _q
    _q1 = _c3 * (1 - a0)
    return MathMGGA{:m05_x, _T, _P}((; _q..., _q1), (; pbe_x = _math_build(Val(:pbe_x), _P, _P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:m05_x}, _s::MathChannel)
    _c = _f.components
    _R = _math_type(_s.n)
    (; _c1, cf) = _math_constants(Val(:m05_x), _R)
    (; _q1, a) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _tau_s = _s.tau
    _v2 = _math_through(@inline((_u1) -> _component_value(_c.pbe_x, _c1 * _u1)), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3)))
    _v4 = _math_through(
        @inline(
            function (_u3)
                local w = fast_div(cf - _u3, cf + _u3)
                return _math_poly(w, a)
            end
        ), _tau_s * _math_rpow(_n_s, Val(-5), Val(3))
    )
    return (; energy = _q1 * (_math_rpow(_n_s, Val(4), Val(3)) * (_v2 * _v4)))
end

_math_shape(::MathMGGA{:m05_x}) = _ChannelSum()
kind(::MathMGGA{:m05_x}) = :exchange

@inline function _math_exchange_terms(_f::MathMGGA{:m05_x, _T, _P}) where {_T, _P}
    (; a0) = _f.params
    return (AttenuatedExchange{:erf, _T}(a0, 0, 0),)
end
