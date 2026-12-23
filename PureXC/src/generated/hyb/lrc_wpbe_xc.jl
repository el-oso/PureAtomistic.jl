# Written by gen/convert.jl from math/hyb/lrc_wpbe_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lrc_wpbe_xc}) = Val(:lrc_wpbe_xc)
_math_density(::Val{:lrc_wpbe_xc}) = 1.0e-12
_math_external(::Val{:lrc_wpbe_xc}) = (:hf_lr, :hf_sr_add, :omega)
_math_defaults(::Val{:lrc_wpbe_xc}, ::Type{Float64}) = (; hf_lr = 1.0, hf_sr_add = -1.0, omega = 0.3)
_math_defaults(::Val{:lrc_wpbe_xc}, ::Type{Float32}) = (; hf_lr = 1.0f0, hf_sr_add = -1.0f0, omega = 0.3f0)
_math_defaults(::Val{:lrc_wpbe_xc}, ::Type{BigFloat}) = (; hf_lr = big"1.0", hf_sr_add = big"-1.0", omega = big"0.30")
_math_file(::Val{:lc_wpbe08_whs_xc}) = Val(:lrc_wpbe_xc)
_math_density(::Val{:lc_wpbe08_whs_xc}) = 1.0e-12
_math_external(::Val{:lc_wpbe08_whs_xc}) = (:hf_lr, :hf_sr_add, :omega)
_math_defaults(::Val{:lc_wpbe08_whs_xc}, ::Type{Float64}) = (; hf_lr = 1.0, hf_sr_add = -1.0, omega = 0.45)
_math_defaults(::Val{:lc_wpbe08_whs_xc}, ::Type{Float32}) = (; hf_lr = 1.0f0, hf_sr_add = -1.0f0, omega = 0.45f0)
_math_defaults(::Val{:lc_wpbe08_whs_xc}, ::Type{BigFloat}) = (; hf_lr = big"1.00", hf_sr_add = big"-1.00", omega = big"0.45")
_math_file(::Val{:lc_wpbe_whs_xc}) = Val(:lrc_wpbe_xc)
_math_density(::Val{:lc_wpbe_whs_xc}) = 1.0e-12
_math_external(::Val{:lc_wpbe_whs_xc}) = (:hf_lr, :hf_sr_add, :omega)
_math_defaults(::Val{:lc_wpbe_whs_xc}, ::Type{Float64}) = (; hf_lr = 1.0, hf_sr_add = -1.0, omega = 0.4)
_math_defaults(::Val{:lc_wpbe_whs_xc}, ::Type{Float32}) = (; hf_lr = 1.0f0, hf_sr_add = -1.0f0, omega = 0.4f0)
_math_defaults(::Val{:lc_wpbe_whs_xc}, ::Type{BigFloat}) = (; hf_lr = big"1.00", hf_sr_add = big"-1.00", omega = big"0.40")
_math_file(::Val{:lc_wpbeh_whs_xc}) = Val(:lrc_wpbe_xc)
_math_density(::Val{:lc_wpbeh_whs_xc}) = 1.0e-12
_math_external(::Val{:lc_wpbeh_whs_xc}) = (:hf_lr, :hf_sr_add, :omega)
_math_defaults(::Val{:lc_wpbeh_whs_xc}, ::Type{Float64}) = (; hf_lr = 1.0, hf_sr_add = -0.75, omega = 0.4)
_math_defaults(::Val{:lc_wpbeh_whs_xc}, ::Type{Float32}) = (; hf_lr = 1.0f0, hf_sr_add = -0.75f0, omega = 0.4f0)
_math_defaults(::Val{:lc_wpbeh_whs_xc}, ::Type{BigFloat}) = (; hf_lr = big"1.00", hf_sr_add = big"-0.75", omega = big"0.40")
_math_file(::Val{:lrc_wpbeh_xc}) = Val(:lrc_wpbe_xc)
_math_density(::Val{:lrc_wpbeh_xc}) = 1.0e-12
_math_external(::Val{:lrc_wpbeh_xc}) = (:hf_lr, :hf_sr_add, :omega)
_math_defaults(::Val{:lrc_wpbeh_xc}, ::Type{Float64}) = (; hf_lr = 1.0, hf_sr_add = -0.8, omega = 0.2)
_math_defaults(::Val{:lrc_wpbeh_xc}, ::Type{Float32}) = (; hf_lr = 1.0f0, hf_sr_add = -0.8f0, omega = 0.2f0)
_math_defaults(::Val{:lrc_wpbeh_xc}, ::Type{BigFloat}) = (; hf_lr = big"1.00", hf_sr_add = big"-0.80", omega = big"0.20")
_math_file(::Val{:whpbe0_xc}) = Val(:lrc_wpbe_xc)
_math_density(::Val{:whpbe0_xc}) = 1.0e-12
_math_external(::Val{:whpbe0_xc}) = (:hf_lr, :hf_sr_add, :omega)
_math_defaults(::Val{:whpbe0_xc}, ::Type{Float64}) = (; hf_lr = 0.5, hf_sr_add = -0.25, omega = 0.2)
_math_defaults(::Val{:whpbe0_xc}, ::Type{Float32}) = (; hf_lr = 0.5f0, hf_sr_add = -0.25f0, omega = 0.2f0)
_math_defaults(::Val{:whpbe0_xc}, ::Type{BigFloat}) = (; hf_lr = big"0.50", hf_sr_add = big"-0.25", omega = big"0.20")

@inline function _math_construct(::Val{:lrc_wpbe_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; hf_lr, hf_sr_add, omega) = _q
    return MathMix(XC(((convert(_R, 1), _math_semilocal(pbe_c(_T))), (-hf_sr_add, _math_semilocal(_math_build(Val(:hjs_pbe_x), _T, _P, (; omega = omega)))))), (AttenuatedExchange{:erf, _T}(hf_lr, hf_sr_add, omega),), nothing)
end
