# Written by gen/convert.jl from math/hyb/cam_pbeh_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:cam_pbeh_xc}) = Val(:cam_pbeh_xc)
_math_external(::Val{:cam_pbeh_xc}) = (:hf_lr, :hf_sr_add, :omega)
_math_defaults(::Val{:cam_pbeh_xc}, ::Type{Float64}) = (; hf_lr = 0.2, hf_sr_add = 0.8, omega = 0.7)
_math_defaults(::Val{:cam_pbeh_xc}, ::Type{Float32}) = (; hf_lr = 0.2f0, hf_sr_add = 0.8f0, omega = 0.7f0)
_math_defaults(::Val{:cam_pbeh_xc}, ::Type{BigFloat}) = (; hf_lr = big"0.2", hf_sr_add = big"0.8", omega = big"0.7")

@inline function _math_construct(::Val{:cam_pbeh_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; hf_lr, hf_sr_add, omega) = _q
    return MathMix(XC(((1 - hf_lr, _math_semilocal(pbe_x(_T))), (convert(_R, 1), _math_semilocal(pbe_c(_T))), (-hf_sr_add, _math_semilocal(_math_build(Val(:hjs_pbe_x), _T, _P, (; omega = omega)))))), (AttenuatedExchange{:erf, _T}(hf_lr, hf_sr_add, omega),), nothing)
end
