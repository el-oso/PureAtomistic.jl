# Written by gen/convert.jl from math/mgga/tau_hcth_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:tau_hcth_x}) = Val(:tau_hcth_x)
_math_external(::Val{:tau_hcth_x}) = ()
_math_defaults(::Val{:tau_hcth_x}, ::Type{Float64}) = (; a0 = 0.0, gamma_x = 0.004, cl = (1.10734, -1.0534, 6.3491, -2.5531), cnl = (0.0011, -0.3041, 6.9543, -0.7235))
_math_defaults(::Val{:tau_hcth_x}, ::Type{Float32}) = (; a0 = 0.0f0, gamma_x = 0.004f0, cl = (1.10734f0, -1.0534f0, 6.3491f0, -2.5531f0), cnl = (0.0011f0, -0.3041f0, 6.9543f0, -0.7235f0))
_math_defaults(::Val{:tau_hcth_x}, ::Type{BigFloat}) = (; a0 = big"0.0", gamma_x = big"0.004", cl = (big"1.10734", big"-1.0534", big"6.3491", big"-2.5531"), cnl = (big"0.00110", big"-0.3041", big"6.9543", big"-0.7235"))
_math_file(::Val{:bmk_x}) = Val(:tau_hcth_x)
_math_external(::Val{:bmk_x}) = ()
_math_defaults(::Val{:bmk_x}, ::Type{Float64}) = (; a0 = 0.42, gamma_x = 0.004, cl = (0.474302, 2.77701, -11.423, 11.7167), cnl = (-0.192212, 4.73936, -26.6188, 22.4891))
_math_defaults(::Val{:bmk_x}, ::Type{Float32}) = (; a0 = 0.42f0, gamma_x = 0.004f0, cl = (0.474302f0, 2.77701f0, -11.423f0, 11.7167f0), cnl = (-0.192212f0, 4.73936f0, -26.6188f0, 22.4891f0))
_math_defaults(::Val{:bmk_x}, ::Type{BigFloat}) = (; a0 = big"0.42", gamma_x = big"0.004", cl = (big"0.474302", big"2.77701", big"-11.4230", big"11.7167"), cnl = (big"-0.192212", big"4.73936", big"-26.6188", big"22.4891"))
_math_file(::Val{:hyb_tau_hcth_x}) = Val(:tau_hcth_x)
_math_external(::Val{:hyb_tau_hcth_x}) = ()
_math_defaults(::Val{:hyb_tau_hcth_x}, ::Type{Float64}) = (; a0 = 0.15, gamma_x = 0.004, cl = (0.86735, 0.3008, 1.2208, 0.1574), cnl = (-0.0023, -0.2849, 5.4146, -10.909))
_math_defaults(::Val{:hyb_tau_hcth_x}, ::Type{Float32}) = (; a0 = 0.15f0, gamma_x = 0.004f0, cl = (0.86735f0, 0.3008f0, 1.2208f0, 0.1574f0), cnl = (-0.0023f0, -0.2849f0, 5.4146f0, -10.909f0))
_math_defaults(::Val{:hyb_tau_hcth_x}, ::Type{BigFloat}) = (; a0 = big"0.15", gamma_x = big"0.004", cl = (big"0.86735", big"0.3008", big"1.2208", big"0.1574"), cnl = (big"-0.00230", big"-0.2849", big"5.4146", big"-10.909"))
_math_constants(::Val{:tau_hcth_x}, ::Type{Float64}) = (; ctf = 4.557799872345597, _c2 = -0.9305257363491001)
_math_constants(::Val{:tau_hcth_x}, ::Type{Float32}) = (; ctf = 4.5578f0, _c2 = -0.9305257f0)
_math_constants(::Val{:tau_hcth_x}, ::Type{BigFloat}) = (; ctf = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c2 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:tau_hcth_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathMGGA{:tau_hcth_x, _T, _P}(_q, (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:tau_hcth_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c2, ctf) = _math_constants(Val(:tau_hcth_x), _R)
    (; cl, cnl, gamma_x) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _tau_s = _s.tau
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _u_ = fast_div(_u1, 1 + gamma_x * _u1)
                local u = gamma_x * _u_
                return (_math_poly(u, cl), _math_poly(u, cnl))
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    _v3 = _v2[1]
    _v4 = _v2[2]
    _v6 = _math_through(
        @inline(
            function (_u5)
                local w = fast_div(ctf - _u5, ctf + _u5)
                return (w, (1 - w^2)^2)
            end
        ), _tau_s * _math_rpow(_n_s, Val(-5), Val(3))
    )
    w = _v6[1]
    _v7 = _v6[2]
    F = _v3 + (_v4 * w) * _v7
    return (; energy = _c2 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathMGGA{:tau_hcth_x}) = _ChannelSum()
kind(::MathMGGA{:tau_hcth_x}) = :exchange

@inline function _math_exchange_terms(_f::MathMGGA{:tau_hcth_x, _T, _P}) where {_T, _P}
    (; a0) = _f.params
    return (AttenuatedExchange{:erf, _T}(a0, 0, 0),)
end
