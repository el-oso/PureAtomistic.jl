# Written by gen/convert.jl from math/gga/beefvdw_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:beefvdw_xc}) = Val(:beefvdw_xc)
_math_external(::Val{:beefvdw_xc}) = ()
_math_defaults(::Val{:beefvdw_xc}, ::Type{Float64}) = (; ac = 0.6001664769)
_math_defaults(::Val{:beefvdw_xc}, ::Type{Float32}) = (; ac = 0.6001665f0)
_math_defaults(::Val{:beefvdw_xc}, ::Type{BigFloat}) = (; ac = big"0.6001664769")

@inline function _math_construct(::Val{:beefvdw_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; ac) = _q
    return MathMix(XC(((convert(_R, 1), _math_semilocal(_math_build(Val(:beefvdw_x), _T, _P))), (ac, _math_semilocal(lda_c_pw_mod(_T))), (1 - ac, _math_semilocal(pbe_c(_T))))), (), nothing)
end
