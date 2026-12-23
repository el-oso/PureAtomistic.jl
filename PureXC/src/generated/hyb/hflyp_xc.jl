# Written by gen/convert.jl from math/hyb/hflyp_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:hflyp_xc}) = Val(:hflyp_xc)
_math_density(::Val{:hflyp_xc}) = 1.0e-14
_math_external(::Val{:hflyp_xc}) = ()
_math_defaults(::Val{:hflyp_xc}, ::Type{Float64}) = (;)
_math_defaults(::Val{:hflyp_xc}, ::Type{Float32}) = (;)
_math_defaults(::Val{:hflyp_xc}, ::Type{BigFloat}) = (;)

@inline function _math_construct(::Val{:hflyp_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    return MathMix(XC(((convert(_R, 1), _math_semilocal(lyp_c(_T))),)), (AttenuatedExchange{:erf, _T}(1, 0, 0),), nothing)
end
