# Written by gen/convert.jl from math/lda/tih_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:tih_xc}) = Val(:tih_xc)
_math_external(::Val{:tih_xc}) = ()
_math_defaults(::Val{:tih_xc}, ::Type{Float64}) = (; v0 = 0.625039, b = (-1.0953, 0.414661, -0.354691, -0.0748531, -1.41063, 0.48315, -0.420166, -1.47409), m = (-0.0334789, -0.152399, 0.0390837, -0.136598, 0.00496577, 4.02905, 0.0104352, -0.442455), w = (1.30351, 1.37026, -1.29598, -1.04305, -0.909651, -0.991782, -0.915745, 1.95026))
_math_defaults(::Val{:tih_xc}, ::Type{Float32}) = (; v0 = 0.625039f0, b = (-1.0953f0, 0.414661f0, -0.354691f0, -0.0748531f0, -1.41063f0, 0.48315f0, -0.420166f0, -1.47409f0), m = (-0.0334789f0, -0.152399f0, 0.0390837f0, -0.136598f0, 0.00496577f0, 4.02905f0, 0.0104352f0, -0.442455f0), w = (1.30351f0, 1.37026f0, -1.29598f0, -1.04305f0, -0.909651f0, -0.991782f0, -0.915745f0, 1.95026f0))
_math_defaults(::Val{:tih_xc}, ::Type{BigFloat}) = (; v0 = big"0.625039", b = (big"-1.0953", big"0.414661", big"-0.354691", big"-0.0748531", big"-1.41063", big"0.48315", big"-0.420166", big"-1.47409"), m = (big"-0.0334789", big"-0.152399", big"0.0390837", big"-0.136598", big"0.00496577", big"4.02905", big"0.0104352", big"-0.442455"), w = (big"1.30351", big"1.37026", big"-1.29598", big"-1.04305", big"-0.909651", big"-0.991782", big"-0.915745", big"1.95026"))

@inline function _math_construct(::Val{:tih_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathPotential{:tih_xc, _T, _P}(_q, (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_potential_of(_f::MathPotential{:tih_xc}, _p::MathPoint, _s::MathChannel)
    (; b, m, v0, w) = _f.params
    n = _p.n
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _math_sum(@inline((w, b, m) -> w * _math_tanh(b + m * _u1)), w, b, m)
                return _v2
            end
        ), n
    )
    return v0 + _v3
end
@inline function _math_potential_of(_f::MathPotential{:tih_xc}, _p::_MathRestricted, _s::MathChannel)
    (; b, m, v0, w) = _f.params
    n = _p.n
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _math_sum(@inline((w, b, m) -> w * _math_tanh(b + m * _u1)), w, b, m)
                return _v2
            end
        ), n
    )
    return v0 + _v3
end
_math_potential_inputs(::MathPotential{:tih_xc}) = (false, false, false)
