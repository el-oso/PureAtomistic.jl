# Written by gen/convert.jl from math/mgga/m06_sx_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:m06_sx_x}) = Val(:m06_sx_x)
_math_external(::Val{:m06_sx_x}) = (:b0, :omega)
_math_defaults(::Val{:m06_sx_x}, ::Type{Float64}) = (; al = 0.00186726, b0 = 0.335, omega = 0.1, I = (0, 1, 0, 2, 1, 0), J = (0, 0, 1, 0, 1, 2), K = (1, 2, 2, 3, 3, 3), a = (0.996501680264007, 0.0301264933631367, -0.103366758333673, -0.155653062500239, 0.00795768051149902, 0.0871986277454856, -0.816152625764469, 0.67277300661242, 0.521127186174968, 0.399466945122217, 0.519400018999204, -0.965261552636835), d = (-0.347792307472902, 0.0, -0.00270366787478266, 0.0, 0.0, 0.0))
_math_defaults(::Val{:m06_sx_x}, ::Type{Float32}) = (; al = 0.00186726f0, b0 = 0.335f0, omega = 0.1f0, I = (0, 1, 0, 2, 1, 0), J = (0, 0, 1, 0, 1, 2), K = (1, 2, 2, 3, 3, 3), a = (0.9965017f0, 0.030126493f0, -0.103366755f0, -0.15565306f0, 0.00795768f0, 0.08719863f0, -0.81615263f0, 0.672773f0, 0.52112716f0, 0.39946693f0, 0.5194f0, -0.9652616f0), d = (-0.3477923f0, 0.0f0, -0.0027036679f0, 0.0f0, 0.0f0, 0.0f0))
_math_defaults(::Val{:m06_sx_x}, ::Type{BigFloat}) = (; al = big"0.00186726", b0 = big"0.335", omega = big"0.10", I = (0, 1, 0, 2, 1, 0), J = (0, 0, 1, 0, 1, 2), K = (1, 2, 2, 3, 3, 3), a = (big"9.96501680264007E-01", big"3.01264933631367E-02", big"-1.03366758333673E-01", big"-1.55653062500239E-01", big"7.95768051149902E-03", big"8.71986277454856E-02", big"-8.16152625764469E-01", big"6.72773006612420E-01", big"5.21127186174968E-01", big"3.99466945122217E-01", big"5.19400018999204E-01", big"-9.65261552636835E-01"), d = (big"-3.47792307472902E-01", big"0.0", big"-2.70366787478266E-03", big"0.0", big"0.0", big"0.0"))
_math_constants(::Val{:m06_sx_x}, ::Type{Float64}) = (; _c1 = 0.016455307846020558, cf = 4.557799872345597, _c3 = -0.9305257363491001)
_math_constants(::Val{:m06_sx_x}, ::Type{Float32}) = (; _c1 = 0.016455308f0, cf = 4.5578f0, _c3 = -0.9305257f0)
_math_constants(::Val{:m06_sx_x}, ::Type{BigFloat}) = (; _c1 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", cf = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c3 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:m06_sx_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathMGGA{:m06_sx_x, _T, _P}(_q, (; pbe_x = _math_build(Val(:pbe_x), _P, _P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:m06_sx_x}, _s::MathChannel)
    _c = _f.components
    _R = _math_type(_s.n)
    (; _c1, _c3, cf) = _math_constants(Val(:m06_sx_x), _R)
    (; a, al, d) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _tau_s = _s.tau
    _v1 = _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    _v3 = _math_through(@inline((_u2) -> _component_value(_c.pbe_x, _c1 * _u2)), _v1)
    _v4 = _tau_s * _math_rpow(_n_s, Val(-5), Val(3))
    _v6 = _math_through(
        @inline(
            function (_u5)
                local w = fast_div(cf - _u5, cf + _u5)
                return _math_poly(w, a)
            end
        ), _v4
    )
    _dy_ = -cf + _v4
    dy = 2 * _dy_
    gam = 1 + al * (_v1 + dy)
    ig = fast_inv(gam)
    h = _math_sum(@inline((d, I, J, K) -> ((d * _math_ipow(_v1, I)) * _math_ipow(dy, J)) * _math_ipow(ig, K)), d, (Val(0), Val(1), Val(0), Val(2), Val(1), Val(0)), (Val(0), Val(0), Val(1), Val(0), Val(1), Val(2)), (Val(1), Val(2), Val(2), Val(3), Val(3), Val(3)))
    return (; energy = _c3 * (_math_rpow(_n_s, Val(4), Val(3)) * (_v3 * _v6 + h)))
end

_math_shape(::MathMGGA{:m06_sx_x}) = _ChannelSum()
kind(::MathMGGA{:m06_sx_x}) = :exchange

@inline function _math_exchange_terms(_f::MathMGGA{:m06_sx_x, _T, _P}) where {_T, _P}
    (; b0, omega) = _f.params
    return (AttenuatedExchange{:erf, _T}(0, b0, omega),)
end
