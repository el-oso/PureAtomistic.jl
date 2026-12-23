# Written by gen/convert.jl from math/hyb/camy_b3lyp_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:camy_b3lyp_xc}) = Val(:camy_b3lyp_xc)
_math_external(::Val{:camy_b3lyp_xc}) = (:ac, :hf_lr, :hf_sr_add, :omega)
_math_defaults(::Val{:camy_b3lyp_xc}, ::Type{Float64}) = (; ac = 0.81, hf_lr = 0.65, hf_sr_add = -0.46, omega = 0.34)
_math_defaults(::Val{:camy_b3lyp_xc}, ::Type{Float32}) = (; ac = 0.81f0, hf_lr = 0.65f0, hf_sr_add = -0.46f0, omega = 0.34f0)
_math_defaults(::Val{:camy_b3lyp_xc}, ::Type{BigFloat}) = (; ac = big"0.81", hf_lr = big"0.65", hf_sr_add = big"-0.46", omega = big"0.34")

@inline function _math_construct(::Val{:camy_b3lyp_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; ac, hf_lr, hf_sr_add, omega) = _q
    return MathMix(XC(((1 - hf_lr, _math_semilocal(b88_x(_T))), (1 - ac, _math_semilocal(lda_c_vwn(_T))), (ac, _math_semilocal(lyp_c(_T))), (-hf_sr_add, _math_semilocal(_math_build(Val(:sfat_x), _T, _P, (; omega = omega)))))), (AttenuatedExchange{:yukawa, _T}(hf_lr, hf_sr_add, omega),), nothing)
end
