# Written by gen/convert.jl from math/gga/beefvdw_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:beefvdw_x}) = Val(:beefvdw_x)
_math_external(::Val{:beefvdw_x}) = ()
_math_defaults(::Val{:beefvdw_x}, ::Type{Float64}) = (; cx = (1.516501714, 0.4413532099, -0.09182135241, -0.02352754331, 0.03418828455, 0.002411870076, -0.01416381352, 0.0006975895581, 0.009859205137, -0.006737855051, -0.001573330824, 0.005036146253, -0.002569472453, -0.0009874953976, 0.002033722895, -0.0008018718848, -0.0006688078723, 0.001030936331, -0.000367383866, -0.0004213635394, 0.0005761607992, -8.346503735e-5, -0.0004458447585, 0.0004601290092, -5.231775398e-6, -0.0004239570471, 0.0003750190679, 2.114938125e-5, -0.0001904911565, 7.384362421e-5))
_math_defaults(::Val{:beefvdw_x}, ::Type{Float32}) = (; cx = (1.5165017f0, 0.4413532f0, -0.09182135f0, -0.023527544f0, 0.034188285f0, 0.00241187f0, -0.014163814f0, 0.00069758954f0, 0.009859205f0, -0.0067378553f0, -0.0015733308f0, 0.0050361464f0, -0.0025694724f0, -0.0009874954f0, 0.0020337228f0, -0.0008018719f0, -0.0006688079f0, 0.0010309364f0, -0.00036738388f0, -0.00042136354f0, 0.0005761608f0, -8.3465035f-5, -0.00044584475f0, 0.000460129f0, -5.2317755f-6, -0.00042395704f0, 0.00037501907f0, 2.114938f-5, -0.00019049116f0, 7.384362f-5))
_math_defaults(::Val{:beefvdw_x}, ::Type{BigFloat}) = (; cx = (big"1.516501714e0", big"4.413532099e-1", big"-9.182135241e-2", big"-2.352754331e-2", big"3.418828455e-2", big"2.411870076e-3", big"-1.416381352e-2", big"6.975895581e-4", big"9.859205137e-3", big"-6.737855051e-3", big"-1.573330824e-3", big"5.036146253e-3", big"-2.569472453e-3", big"-9.874953976e-4", big"2.033722895e-3", big"-8.018718848e-4", big"-6.688078723e-4", big"1.030936331e-3", big"-3.673838660e-4", big"-4.213635394e-4", big"5.761607992e-4", big"-8.346503735e-5", big"-4.458447585e-4", big"4.601290092e-4", big"-5.231775398e-6", big"-4.239570471e-4", big"3.750190679e-4", big"2.114938125e-5", big"-1.904911565e-4", big"7.384362421e-5"))
_math_constants(::Val{:beefvdw_x}, ::Type{Float64}) = (; _c1 = 0.032910615692041116, _c2 = 0.016455307846020558, _c3 = -0.9305257363491001)
_math_constants(::Val{:beefvdw_x}, ::Type{Float32}) = (; _c1 = 0.032910615f0, _c2 = 0.016455308f0, _c3 = -0.9305257f0)
_math_constants(::Val{:beefvdw_x}, ::Type{BigFloat}) = (; _c1 = big"3.291061569204111501419596999283510796329503676342971696179683822969354714503103e-02", _c2 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c3 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:beefvdw_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathGGA{:beefvdw_x, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:beefvdw_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3) = _math_constants(Val(:beefvdw_x), _R)
    (; cx) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    F = _math_through(
        @inline(
            function (_u1)
                local ts = -1 + _c1 * fast_div(_u1, 4 + _c2 * _u1)
                local F = _math_legendre(ts, cx)
                return F
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    return (; energy = _c3 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathGGA{:beefvdw_x}) = _ChannelSum()
kind(::MathGGA{:beefvdw_x}) = :exchange
