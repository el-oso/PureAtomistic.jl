# Written by gen/convert.jl from math/gga/pbe_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pbe_x}) = Val(:pbe_x)
_math_external(::Val{:pbe_x}) = ()
_math_defaults(::Val{:pbe_x}, ::Type{Float64}) = (; kappa = 0.804, mu = 0.2195149727645171)
_math_defaults(::Val{:pbe_x}, ::Type{Float32}) = (; kappa = 0.804f0, mu = 0.21951497f0)
_math_defaults(::Val{:pbe_x}, ::Type{BigFloat}) = (; kappa = big"0.804", mu = big"0.2195149727645171")
_math_file(::Val{:apbe_x}) = Val(:pbe_x)
_math_external(::Val{:apbe_x}) = ()
_math_defaults(::Val{:apbe_x}, ::Type{Float64}) = (; kappa = 0.804, mu = 0.26)
_math_defaults(::Val{:apbe_x}, ::Type{Float32}) = (; kappa = 0.804f0, mu = 0.26f0)
_math_defaults(::Val{:apbe_x}, ::Type{BigFloat}) = (; kappa = big"0.804", mu = big"0.260")
_math_file(::Val{:pbe_gaussian_x}) = Val(:pbe_x)
_math_external(::Val{:pbe_gaussian_x}) = ()
_math_defaults(::Val{:pbe_gaussian_x}, ::Type{Float64}) = (; kappa = 0.804000423825475, mu = 0.219510240580611)
_math_defaults(::Val{:pbe_gaussian_x}, ::Type{Float32}) = (; kappa = 0.80400044f0, mu = 0.21951024f0)
_math_defaults(::Val{:pbe_gaussian_x}, ::Type{BigFloat}) = (; kappa = big"0.804000423825475", mu = big"0.219510240580611")
_math_file(::Val{:pbe_jsjr_x}) = Val(:pbe_x)
_math_external(::Val{:pbe_jsjr_x}) = ()
_math_defaults(::Val{:pbe_jsjr_x}, ::Type{Float64}) = (; kappa = 0.804, mu = 0.15133393415003682)
_math_defaults(::Val{:pbe_jsjr_x}, ::Type{Float32}) = (; kappa = 0.804f0, mu = 0.15133393f0)
_math_defaults(::Val{:pbe_jsjr_x}, ::Type{BigFloat}) = (; kappa = big"0.804", mu = big"1.513339341500368321554621953314343174081433909110254562716713571020406872770942e-01")
_math_file(::Val{:pbe_mod_x}) = Val(:pbe_x)
_math_external(::Val{:pbe_mod_x}) = ()
_math_defaults(::Val{:pbe_mod_x}, ::Type{Float64}) = (; kappa = 0.804, mu = 0.21951645122089583)
_math_defaults(::Val{:pbe_mod_x}, ::Type{Float32}) = (; kappa = 0.804f0, mu = 0.21951646f0)
_math_defaults(::Val{:pbe_mod_x}, ::Type{BigFloat}) = (; kappa = big"0.804", mu = big"2.19516451220895817947243803988912061501268864316047251515810245709427496925307e-01")
_math_file(::Val{:pbe_mol_x}) = Val(:pbe_x)
_math_external(::Val{:pbe_mol_x}) = ()
_math_defaults(::Val{:pbe_mol_x}, ::Type{Float64}) = (; kappa = 0.804, mu = 0.27583)
_math_defaults(::Val{:pbe_mol_x}, ::Type{Float32}) = (; kappa = 0.804f0, mu = 0.27583f0)
_math_defaults(::Val{:pbe_mol_x}, ::Type{BigFloat}) = (; kappa = big"0.804", mu = big"0.27583")
_math_file(::Val{:pbe_r_x}) = Val(:pbe_x)
_math_external(::Val{:pbe_r_x}) = ()
_math_defaults(::Val{:pbe_r_x}, ::Type{Float64}) = (; kappa = 1.245, mu = 0.2195149727645171)
_math_defaults(::Val{:pbe_r_x}, ::Type{Float32}) = (; kappa = 1.245f0, mu = 0.21951497f0)
_math_defaults(::Val{:pbe_r_x}, ::Type{BigFloat}) = (; kappa = big"1.245", mu = big"0.2195149727645171")
_math_file(::Val{:pbe_sol_x}) = Val(:pbe_x)
_math_external(::Val{:pbe_sol_x}) = ()
_math_defaults(::Val{:pbe_sol_x}, ::Type{Float64}) = (; kappa = 0.804, mu = 0.12345679012345678)
_math_defaults(::Val{:pbe_sol_x}, ::Type{Float32}) = (; kappa = 0.804f0, mu = 0.12345679f0)
_math_defaults(::Val{:pbe_sol_x}, ::Type{BigFloat}) = (; kappa = big"0.804", mu = big"1.234567901234567901234567901234567901234567901234567901234567901234567901234566e-01")
_math_file(::Val{:pbe_tca_x}) = Val(:pbe_x)
_math_external(::Val{:pbe_tca_x}) = ()
_math_defaults(::Val{:pbe_tca_x}, ::Type{Float64}) = (; kappa = 1.227, mu = 0.2195149727645171)
_math_defaults(::Val{:pbe_tca_x}, ::Type{Float32}) = (; kappa = 1.227f0, mu = 0.21951497f0)
_math_defaults(::Val{:pbe_tca_x}, ::Type{BigFloat}) = (; kappa = big"1.227", mu = big"0.2195149727645171")
_math_file(::Val{:pbefe_x}) = Val(:pbe_x)
_math_external(::Val{:pbefe_x}) = ()
_math_defaults(::Val{:pbefe_x}, ::Type{Float64}) = (; kappa = 0.437, mu = 0.346)
_math_defaults(::Val{:pbefe_x}, ::Type{Float32}) = (; kappa = 0.437f0, mu = 0.346f0)
_math_defaults(::Val{:pbefe_x}, ::Type{BigFloat}) = (; kappa = big"0.437", mu = big"0.346")
_math_file(::Val{:pbek1_vdw_x}) = Val(:pbe_x)
_math_external(::Val{:pbek1_vdw_x}) = ()
_math_defaults(::Val{:pbek1_vdw_x}, ::Type{Float64}) = (; kappa = 1.0, mu = 0.2195149727645171)
_math_defaults(::Val{:pbek1_vdw_x}, ::Type{Float32}) = (; kappa = 1.0f0, mu = 0.21951497f0)
_math_defaults(::Val{:pbek1_vdw_x}, ::Type{BigFloat}) = (; kappa = big"1.0", mu = big"0.2195149727645171")
_math_file(::Val{:xpbe_x}) = Val(:pbe_x)
_math_external(::Val{:xpbe_x}) = ()
_math_defaults(::Val{:xpbe_x}, ::Type{Float64}) = (; kappa = 0.91954, mu = 0.23214)
_math_defaults(::Val{:xpbe_x}, ::Type{Float32}) = (; kappa = 0.91954f0, mu = 0.23214f0)
_math_defaults(::Val{:xpbe_x}, ::Type{BigFloat}) = (; kappa = big"0.91954", mu = big"0.23214")
_math_constants(::Val{:pbe_x}, ::Type{Float64}) = (; _c1 = -0.9305257363491001, _c2 = 0.016455307846020558)
_math_constants(::Val{:pbe_x}, ::Type{Float32}) = (; _c1 = -0.9305257f0, _c2 = 0.016455308f0)
_math_constants(::Val{:pbe_x}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c2 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02")

@inline function _math_construct(::Val{:pbe_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2) = _math_constants(Val(:pbe_x), _R)
    (; kappa, mu) = _q
    _q2 = _c2 * mu
    _q1 = _q2 / kappa
    _q3 = 1 + kappa
    _q4 = mu / kappa
    return MathGGA{:pbe_x, _T, _P}((; _q..., _q2, _q1, _q3, _q4), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:pbe_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:pbe_x), _R)
    (; _q1, _q2, _q3, kappa) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _x_ = _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    F = _math_through(
        @inline(
            function (_u1)
                local x = _q1 * _u1
                local _v2 = 1 + x
                local F = _math_select(_math_le(x, 1), 1 + _q2 * fast_div(_u1, _v2), _q3 - fast_div(kappa, _v2))
                return F
            end
        ), _x_
    )
    return (; energy = _c1 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

@inline function _math_value(_f::MathGGA{:pbe_x}, _s2)
    (; _q3, _q4, kappa, mu) = _f.params
    F = _math_through(
        @inline(
            function (_u1)
                local x = _q4 * _u1
                local _v2 = 1 + x
                local F = _math_select(_math_le(x, 1), 1 + mu * fast_div(_u1, _v2), _q3 - fast_div(kappa, _v2))
                return F
            end
        ), _s2
    )
    return F
end

_math_shape(::MathGGA{:pbe_x}) = _ChannelSum()
kind(::MathGGA{:pbe_x}) = :exchange
