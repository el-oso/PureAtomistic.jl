# Written by gen/convert.jl from math/mgga/gdme_nv_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:gdme_nv_x}) = Val(:gdme_nv_x)
_math_external(::Val{:gdme_nv_x}) = ()
_math_defaults(::Val{:gdme_nv_x}, ::Type{Float64}) = (; a = 0.5, cA = 7.0685834705770345, cB = 9.16297857297023)
_math_defaults(::Val{:gdme_nv_x}, ::Type{Float32}) = (; a = 0.5f0, cA = 7.0685835f0, cB = 9.162978f0)
_math_defaults(::Val{:gdme_nv_x}, ::Type{BigFloat}) = (; a = big"5e-01", cA = big"7.068583470577034786540947612378881489443631148593988097193625332692586914143997e+00", cB = big"9.162978572970230278849376534565216745575077414844058644510255060897797851668152e+00")
_math_file(::Val{:gdme_0_x}) = Val(:gdme_nv_x)
_math_external(::Val{:gdme_0_x}) = ()
_math_defaults(::Val{:gdme_0_x}, ::Type{Float64}) = (; a = 0.0, cA = 7.0685834705770345, cB = 9.16297857297023)
_math_defaults(::Val{:gdme_0_x}, ::Type{Float32}) = (; a = 0.0f0, cA = 7.0685835f0, cB = 9.162978f0)
_math_defaults(::Val{:gdme_0_x}, ::Type{BigFloat}) = (; a = big"0.0", cA = big"7.068583470577034786540947612378881489443631148593988097193625332692586914143997e+00", cB = big"9.162978572970230278849376534565216745575077414844058644510255060897797851668152e+00")
_math_file(::Val{:gdme_kos_x}) = Val(:gdme_nv_x)
_math_external(::Val{:gdme_kos_x}) = ()
_math_defaults(::Val{:gdme_kos_x}, ::Type{Float64}) = (; a = 0.00638, cA = 7.0685834705770345, cB = 9.16297857297023)
_math_defaults(::Val{:gdme_kos_x}, ::Type{Float32}) = (; a = 0.00638f0, cA = 7.0685835f0, cB = 9.162978f0)
_math_defaults(::Val{:gdme_kos_x}, ::Type{BigFloat}) = (; a = big"0.00638", cA = big"7.068583470577034786540947612378881489443631148593988097193625332692586914143997e+00", cB = big"9.162978572970230278849376534565216745575077414844058644510255060897797851668152e+00")
_math_constants(::Val{:gdme_nv_x}, ::Type{Float64}) = (; _c1 = -0.9305257363491001, _c2 = 1.2599210498948732, _c3 = 8.905857107518964, _r1_2 = 0.5, _c4 = 107.39062946620069)
_math_constants(::Val{:gdme_nv_x}, ::Type{Float32}) = (; _c1 = -0.9305257f0, _c2 = 1.2599211f0, _c3 = 8.905857f0, _r1_2 = 0.5f0, _c4 = 107.39063f0)
_math_constants(::Val{:gdme_nv_x}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c2 = big"1.259921049894873164767210607278228350570251464701507980081975112155299676513956e+00", _c3 = big"8.905857107518963964304626039470661975803225290406782331515926684825444735100371e+00", _r1_2 = big"5e-01", _c4 = big"1.073906294662006904278324496618670449679621871617050927227749714561568715952052e+02")

@inline function _math_construct(::Val{:gdme_nv_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2, _c3, _c4, _r1_2) = _math_constants(Val(:gdme_nv_x), _R)
    (; a, cA, cB) = _q
    _lead_s_p = _c2 * (cA + 3 * cB / 5) / _c3
    _q1 = a^2 - a + _r1_2
    _q2 = cB / _c4
    return MathLaplacian{:gdme_nv_x, _T, _P}((; _q..., _lead_s_p, _q1, _q2), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathLaplacian{:gdme_nv_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:gdme_nv_x), _R)
    (; _lead_s_p, _q1, _q2) = _f.params
    lapl_s = _s.lapl
    n_s = _s.n
    tau_s = _s.tau
    _v1 = _math_rpow(n_s, Val(-5), Val(3))
    _corr_s_ = _q1 * (lapl_s * _v1) - 2 * (tau_s * _v1)
    corr_s = _q2 * _corr_s_
    return (; energy = _c1 * (_math_rpow(n_s, Val(4), Val(3)) * (_lead_s_p + corr_s)))
end

_math_shape(::MathLaplacian{:gdme_nv_x}) = _ChannelSum()
kind(::MathLaplacian{:gdme_nv_x}) = :exchange

_math_uses_tau(::MathLaplacian{:gdme_nv_x}) = Val(true)
