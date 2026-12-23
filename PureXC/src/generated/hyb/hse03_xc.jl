# Written by gen/convert.jl from math/hyb/hse03_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:hse03_xc}) = Val(:hse03_xc)
_math_density(::Val{:hse03_xc}) = 1.0e-14
_math_external(::Val{:hse03_xc}) = (:a0, :omega_hf, :omega_x)
_math_defaults(::Val{:hse03_xc}, ::Type{Float64}) = (; a0 = 0.25, omega_hf = 0.10606601717798213, omega_x = 0.18898815748423098)
_math_defaults(::Val{:hse03_xc}, ::Type{Float32}) = (; a0 = 0.25f0, omega_hf = 0.10606602f0, omega_x = 0.18898816f0)
_math_defaults(::Val{:hse03_xc}, ::Type{BigFloat}) = (; a0 = big"0.25", omega_hf = big"1.060660171779821286601266543157273558927253906532711054882509803493049358846576e-01", omega_x = big"1.889881574842309747150815910917342525855377197052261970122962668232949514770934e-01")
_math_file(::Val{:hse06_xc}) = Val(:hse03_xc)
_math_density(::Val{:hse06_xc}) = 1.0e-14
_math_external(::Val{:hse06_xc}) = (:a0, :omega_hf, :omega_x)
_math_defaults(::Val{:hse06_xc}, ::Type{Float64}) = (; a0 = 0.25, omega_hf = 0.11, omega_x = 0.11)
_math_defaults(::Val{:hse06_xc}, ::Type{Float32}) = (; a0 = 0.25f0, omega_hf = 0.11f0, omega_x = 0.11f0)
_math_defaults(::Val{:hse06_xc}, ::Type{BigFloat}) = (; a0 = big"0.25", omega_hf = big"0.11", omega_x = big"0.11")
_math_file(::Val{:hse12_xc}) = Val(:hse03_xc)
_math_density(::Val{:hse12_xc}) = 1.0e-14
_math_external(::Val{:hse12_xc}) = (:a0, :omega_hf, :omega_x)
_math_defaults(::Val{:hse12_xc}, ::Type{Float64}) = (; a0 = 0.313, omega_hf = 0.0978977840165, omega_x = 0.0978977840165)
_math_defaults(::Val{:hse12_xc}, ::Type{Float32}) = (; a0 = 0.313f0, omega_hf = 0.09789778f0, omega_x = 0.09789778f0)
_math_defaults(::Val{:hse12_xc}, ::Type{BigFloat}) = (; a0 = big"0.313", omega_hf = big"9.789778401649999999999999999999999999999999999999999999999999999999999999999984e-02", omega_x = big"9.789778401649999999999999999999999999999999999999999999999999999999999999999984e-02")
_math_file(::Val{:hse12s_xc}) = Val(:hse03_xc)
_math_density(::Val{:hse12s_xc}) = 1.0e-14
_math_external(::Val{:hse12s_xc}) = (:a0, :omega_hf, :omega_x)
_math_defaults(::Val{:hse12s_xc}, ::Type{Float64}) = (; a0 = 0.425, omega_hf = 0.2159043020472, omega_x = 0.2159043020472)
_math_defaults(::Val{:hse12s_xc}, ::Type{Float32}) = (; a0 = 0.425f0, omega_hf = 0.2159043f0, omega_x = 0.2159043f0)
_math_defaults(::Val{:hse12s_xc}, ::Type{BigFloat}) = (; a0 = big"0.425", omega_hf = big"2.159043020472000000000000000000000000000000000000000000000000000000000000000009e-01", omega_x = big"2.159043020472000000000000000000000000000000000000000000000000000000000000000009e-01")

@inline function _math_construct(::Val{:hse03_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; a0, omega_hf, omega_x) = _q
    return MathMix(XC(((convert(_R, 1), _math_semilocal(pbe_c(_T))), (convert(_R, 1), _math_semilocal(_math_build(Val(:wpbeh_x), _T, _P, (; omega = convert(_R, 0))))), (-a0, _math_semilocal(_math_build(Val(:wpbeh_x), _T, _P, (; omega = omega_x)))))), (AttenuatedExchange{:erf, _T}(0, a0, omega_hf),), nothing)
end
