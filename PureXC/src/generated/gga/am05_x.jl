# Written by gen/convert.jl from math/gga/am05_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:am05_x}) = Val(:am05_x)
_math_external(::Val{:am05_x}) = ()
_math_defaults(::Val{:am05_x}, ::Type{Float64}) = (; alpha = 2.804, c = 0.7168)
_math_defaults(::Val{:am05_x}, ::Type{Float32}) = (; alpha = 2.804f0, c = 0.7168f0)
_math_defaults(::Val{:am05_x}, ::Type{BigFloat}) = (; alpha = big"2.804", c = big"0.7168")
_math_constants(::Val{:am05_x}, ::Type{Float64}) = (; _rm2_3 = -0.6666666666666666, _c1 = 0.009378294959969854, d0 = 28.23705740248932, _c3 = 0.0033958893353578015, _c4 = -0.9305257363491001, _c5 = 0.016455307846020558, _c6 = 0.022425959061297174, _c7 = 3.141592653589793)
_math_constants(::Val{:am05_x}, ::Type{Float32}) = (; _rm2_3 = -0.6666667f0, _c1 = 0.009378295f0, d0 = 28.237057f0, _c3 = 0.0033958894f0, _c4 = -0.9305257f0, _c5 = 0.016455308f0, _c6 = 0.022425959f0, _c7 = 3.1415927f0)
_math_constants(::Val{:am05_x}, ::Type{BigFloat}) = (; _rm2_3 = big"-6.666666666666666666666666666666666666666666666666666666666666666666666666666695e-01", _c1 = big"9.37829495996985489119999157298688106942264739536688151636914032532769511165679e-03", d0 = big"2.823705740248932030511071641312341561893616987045025480474557520529246002542711e+01", _c3 = big"3.395889335357801543203688261877312827701835404373029808577022686091443979767008e-03", _c4 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c5 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c6 = big"2.242595906129717591955402141748572326927300201346359682960901886451299074863646e-02", _c7 = big"3.141592653589793238462643383279502884197169399375105820974944592307816406286198e+00")

@inline function _math_construct(::Val{:am05_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c5, _c6, _c7) = _math_constants(Val(:am05_x), _R)
    (; alpha, c) = _q
    _q1 = _c5 * alpha
    _q2 = _c5 * c
    _q3 = _c6 * c / _c7
    return MathGGA{:am05_x, _T, _P}((; _q..., _q1, _q2, _q3), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:am05_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c3, _c4, _rm2_3, d0) = _math_constants(Val(:am05_x), _R)
    (; _q1, _q2, _q3) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    F = _math_through(
        @inline(
            function (_u1)
                local X = fast_inv(1 + _q1 * _u1)
                local _v2 = _math_exp(_rm2_3 * lambertw(_c1 * _math_rpow(_u1, Val(3), Val(4))))
                local Flaa = fast_div(1 + _q2 * _u1, 1 + _q3 * ((_u1 * _v2) * _math_rpow(d0 + _c3 * (_u1 * _v2^2), Val(1), Val(4))))
                local F = X + (1 - X) * Flaa
                return F
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    return (; energy = _c4 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathGGA{:am05_x}) = _ChannelSum()
kind(::MathGGA{:am05_x}) = :exchange
