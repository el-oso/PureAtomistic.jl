# Written by gen/convert.jl from math/gga/ernzerhof_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:ernzerhof_k}) = Val(:ernzerhof_k)
_math_density(::Val{:ernzerhof_k}) = 1.0e-14
_math_external(::Val{:ernzerhof_k}) = ()
_math_defaults(::Val{:ernzerhof_k}, ::Type{Float64}) = (;)
_math_defaults(::Val{:ernzerhof_k}, ::Type{Float32}) = (;)
_math_defaults(::Val{:ernzerhof_k}, ::Type{BigFloat}) = (;)
_math_constants(::Val{:ernzerhof_k}, ::Type{Float64}) = (; _c1 = 0.4607486196885756, _c2 = 0.0013538857815365286, _c3 = 0.04936592353806167, _c4 = 4.557799872345597)
_math_constants(::Val{:ernzerhof_k}, ::Type{Float32}) = (; _c1 = 0.4607486f0, _c2 = 0.0013538857f0, _c3 = 0.049365923f0, _c4 = 4.5578f0)
_math_constants(::Val{:ernzerhof_k}, ::Type{BigFloat}) = (; _c1 = big"4.60748619688575610198743579899691511486130514688016037465155735215709660030429e-01", _c2 = big"1.353885781536528599658438845078890997780874986037238044594808208905966718129972e-03", _c3 = big"4.936592353806167252129395498925266194494255514514457544269525734454032071754627e-02", _c4 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00")

@inline function _math_construct(::Val{:ernzerhof_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathGGA{:ernzerhof_k, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:ernzerhof_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3, _c4) = _math_constants(Val(:ernzerhof_k), _R)
    _n_s = _s.n
    _sigma_s = _s.sigma
    F = _math_through(
        @inline(
            function (_u1)
                local F = fast_div(135 + _c1 * _u1 + _c2 * _u1^2, 135 + _c3 * _u1)
                return F
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    return (; energy = _c4 * (_math_rpow(_n_s, Val(5), Val(3)) * F))
end

_math_shape(::MathGGA{:ernzerhof_k}) = _ChannelSum()
kind(::MathGGA{:ernzerhof_k}) = :kinetic
