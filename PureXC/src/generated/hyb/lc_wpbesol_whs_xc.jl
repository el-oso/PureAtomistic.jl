# Written by gen/convert.jl from math/hyb/lc_wpbesol_whs_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lc_wpbesol_whs_xc}) = Val(:lc_wpbesol_whs_xc)
_math_density(::Val{:lc_wpbesol_whs_xc}) = 1.0e-12
_math_external(::Val{:lc_wpbesol_whs_xc}) = (:hf_lr, :hf_sr_add, :omega)
_math_defaults(::Val{:lc_wpbesol_whs_xc}, ::Type{Float64}) = (; hf_lr = 1.0, hf_sr_add = -1.0, omega = 0.6)
_math_defaults(::Val{:lc_wpbesol_whs_xc}, ::Type{Float32}) = (; hf_lr = 1.0f0, hf_sr_add = -1.0f0, omega = 0.6f0)
_math_defaults(::Val{:lc_wpbesol_whs_xc}, ::Type{BigFloat}) = (; hf_lr = big"1.0", hf_sr_add = big"-1.0", omega = big"0.60")

@inline function _math_construct(::Val{:lc_wpbesol_whs_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; hf_lr, hf_sr_add, omega) = _q
    return MathMix(XC(((convert(_R, 1), _math_semilocal(_math_build(Val(:pbe_sol_c), _T, _P))), (-hf_sr_add, _math_semilocal(_math_build(Val(:hjs_pbe_sol_x), _T, _P, (; omega = omega)))))), (AttenuatedExchange{:erf, _T}(hf_lr, hf_sr_add, omega),), nothing)
end
