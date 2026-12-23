# Written by gen/convert.jl from math/hyb/cam_o3lyp_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:cam_o3lyp_xc}) = Val(:cam_o3lyp_xc)
_math_external(::Val{:cam_o3lyp_xc}) = (:hf_sr, :cs, :cg, :ac, :hf_lr, :omega)
_math_defaults(::Val{:cam_o3lyp_xc}, ::Type{Float64}) = (; ac = 0.81, cg = 0.8133, cs = 0.9262, hf_lr = 0.8, hf_sr = 0.1161, omega = 0.33)
_math_defaults(::Val{:cam_o3lyp_xc}, ::Type{Float32}) = (; ac = 0.81f0, cg = 0.8133f0, cs = 0.9262f0, hf_lr = 0.8f0, hf_sr = 0.1161f0, omega = 0.33f0)
_math_defaults(::Val{:cam_o3lyp_xc}, ::Type{BigFloat}) = (; ac = big"0.81", cg = big"0.8133", cs = big"0.9262", hf_lr = big"0.80", hf_sr = big"0.1161", omega = big"0.33")
_math_constants(::Val{:cam_o3lyp_xc}, ::Type{Float64}) = (; a1 = 1.05151)
_math_constants(::Val{:cam_o3lyp_xc}, ::Type{Float32}) = (; a1 = 1.05151f0)
_math_constants(::Val{:cam_o3lyp_xc}, ::Type{BigFloat}) = (; a1 = big"1.05151")

@inline function _math_construct(::Val{:cam_o3lyp_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; a1) = _math_constants(Val(:cam_o3lyp_xc), _R)
    (; ac, cg, cs, hf_lr, hf_sr, omega) = _q
    return MathMix(XC(((1 - ac, _math_semilocal(lda_c_vwn(_T))), (ac, _math_semilocal(lyp_c(_T))), (cg, _math_semilocal(_math_build(Val(:ityh_optx_x), _T, _P, (; omega = omega)))), (cs - a1 * cg, _math_semilocal(_math_build(Val(:erf_x), _T, _P, (; omega = omega)))))), (AttenuatedExchange{:erf, _T}(hf_lr, hf_sr - hf_lr, omega),), nothing)
end
