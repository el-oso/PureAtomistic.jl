# Written by gen/convert.jl from math/mgga/b00_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:b00_x}) = Val(:b00_x)
_math_external(::Val{:b00_x}) = ()
_math_defaults(::Val{:b00_x}, ::Type{Float64}) = (; a_t = 0.928)
_math_defaults(::Val{:b00_x}, ::Type{Float32}) = (; a_t = 0.928f0)
_math_defaults(::Val{:b00_x}, ::Type{BigFloat}) = (; a_t = big"0.928")
_math_constants(::Val{:b00_x}, ::Type{Float64}) = (; ctf = 4.557799872345597)
_math_constants(::Val{:b00_x}, ::Type{Float32}) = (; ctf = 4.5578f0)
_math_constants(::Val{:b00_x}, ::Type{BigFloat}) = (; ctf = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00")

@inline function _math_construct(::Val{:b00_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathLaplacian{:b00_x, _T, _P}(_q, (; br89_1_x = _math_build(Val(:br89_1_x), _P, _P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathLaplacian{:b00_x}, _s::MathChannel)
    _c = _f.components
    _R = _math_type(_s.n)
    (; ctf) = _math_constants(Val(:b00_x), _R)
    (; a_t) = _f.params
    n_s = _s.n
    tau_s = _s.tau
    _v2 = _math_through(
        @inline(
            function (_u1)
                local w_s = fast_div(ctf - _u1, ctf + _u1)
                return w_s * (1 - w_s^2)^2
            end
        ), tau_s * _math_rpow(n_s, Val(-5), Val(3))
    )
    return (; energy = _component_channel(_c.br89_1_x, _s) * (1 + a_t * _v2))
end

_math_shape(::MathLaplacian{:b00_x}) = _ChannelSum()
kind(::MathLaplacian{:b00_x}) = :exchange

_math_uses_tau(::MathLaplacian{:b00_x}) = Val(true)
