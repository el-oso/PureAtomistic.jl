# Written by gen/convert.jl from math/hyb/hjs_pbe_sol_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:hjs_pbe_sol_xc}) = Val(:hjs_pbe_sol_xc)
_math_density(::Val{:hjs_pbe_sol_xc}) = 1.0e-12
_math_external(::Val{:hjs_pbe_sol_xc}) = ()
_math_defaults(::Val{:hjs_pbe_sol_xc}, ::Type{Float64}) = (; a0 = 0.25, omega = 0.11)
_math_defaults(::Val{:hjs_pbe_sol_xc}, ::Type{Float32}) = (; a0 = 0.25f0, omega = 0.11f0)
_math_defaults(::Val{:hjs_pbe_sol_xc}, ::Type{BigFloat}) = (; a0 = big"0.25", omega = big"0.11")

@inline function _math_construct(::Val{:hjs_pbe_sol_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; a0, omega) = _q
    return MathMix(XC(((convert(_R, 1), _math_semilocal(pbe_c(_T))), (convert(_R, 1), _math_semilocal(_math_build(Val(:hjs_pbe_sol_x), _T, _P, (; omega = convert(_R, 0))))), (-a0, _math_semilocal(_math_build(Val(:hjs_pbe_sol_x), _T, _P, (; omega = omega)))))), (AttenuatedExchange{:erf, _T}(0, a0, omega),), nothing)
end
