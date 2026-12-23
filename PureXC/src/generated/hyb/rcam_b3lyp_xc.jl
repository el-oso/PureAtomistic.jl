# Written by gen/convert.jl from math/hyb/rcam_b3lyp_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:rcam_b3lyp_xc}) = Val(:rcam_b3lyp_xc)
_math_external(::Val{:rcam_b3lyp_xc}) = (:cb, :hf_sr, :hf_lr_add, :omega)
_math_defaults(::Val{:rcam_b3lyp_xc}, ::Type{Float64}) = (; cb = 0.95238, hf_lr_add = 0.94979, hf_sr = 0.18352, omega = 0.33)
_math_defaults(::Val{:rcam_b3lyp_xc}, ::Type{Float32}) = (; cb = 0.95238f0, hf_lr_add = 0.94979f0, hf_sr = 0.18352f0, omega = 0.33f0)
_math_defaults(::Val{:rcam_b3lyp_xc}, ::Type{BigFloat}) = (; cb = big"0.95238", hf_lr_add = big"0.94979", hf_sr = big"0.18352", omega = big"0.33")

@inline function _math_construct(::Val{:rcam_b3lyp_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; cb, hf_lr_add, hf_sr, omega) = _q
    return MathMix(XC(((1 - hf_sr - cb, _math_semilocal(lda_x(_T))), (cb - hf_lr_add, _math_semilocal(b88_x(_T))), (convert(_R, 1), _math_semilocal(lyp_c(_T))), (hf_lr_add, _math_semilocal(_math_build(Val(:ityh_x), _T, _P, (; omega = omega)))))), (AttenuatedExchange{:erf, _T}(hf_sr + hf_lr_add, -hf_lr_add, omega),), nothing)
end
