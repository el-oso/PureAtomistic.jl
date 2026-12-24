# Written by gen/convert.jl from math/mgga/prhg07_2d_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:prhg07_2d_x}) = Val(:prhg07_2d_x)
_math_density(::Val{:prhg07_2d_x}) = 1.0e-12
_math_external(::Val{:prhg07_2d_x}) = ()
_math_defaults(::Val{:prhg07_2d_x}, ::Type{Float64}) = (;)
_math_defaults(::Val{:prhg07_2d_x}, ::Type{Float32}) = (;)
_math_defaults(::Val{:prhg07_2d_x}, ::Type{BigFloat}) = (;)
_math_constants(::Val{:prhg07_2d_x}, ::Type{Float64}) = (; _r1_2 = 0.5, _c1 = 0.07957747154594767, dmin = 1.0e-10, _c3 = -1.5707963267948966)
_math_constants(::Val{:prhg07_2d_x}, ::Type{Float32}) = (; _r1_2 = 0.5f0, _c1 = 0.07957747f0, dmin = 1.0f-10, _c3 = -1.5707964f0)
_math_constants(::Val{:prhg07_2d_x}, ::Type{BigFloat}) = (; _r1_2 = big"5e-01", _c1 = big"7.957747154594766788444188168625718101722982287022822437383367202944839881711357e-02", dmin = big"1e-10", _c3 = big"-1.570796326794896619231321691639751442098584699687552910487472296153908203143099e+00")

@inline function _math_construct(::Val{:prhg07_2d_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathLaplacian{:prhg07_2d_x, _T, _P}(_q, (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathLaplacian{:prhg07_2d_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c3, _r1_2, dmin) = _math_constants(Val(:prhg07_2d_x), _R)
    lapl_s = _s.lapl
    n_s = _s.n
    sigma_s = _s.sigma
    tau_s = _s.tau
    _v1 = _math_rpow(n_s, Val(-2), Val(1))
    _curv_s_ = lapl_s * _v1 - 4 * (tau_s * _v1) + _r1_2 * (sigma_s * _math_rpow(n_s, Val(-3), Val(1)))
    _v3 = _math_through(
        @inline(
            function (_u2)
                local h_s = _math_lambertw1p(_math_max(1 + _c1 * _u2, dmin))
                return _math_besseli0(_r1_2 * h_s)
            end
        ), _curv_s_
    )
    return (; energy = _c3 * (_math_rpow(n_s, Val(3), Val(2)) * _v3))
end

_math_shape(::MathLaplacian{:prhg07_2d_x}) = _ChannelSum()
kind(::MathLaplacian{:prhg07_2d_x}) = :exchange

_math_uses_tau(::MathLaplacian{:prhg07_2d_x}) = Val(true)
