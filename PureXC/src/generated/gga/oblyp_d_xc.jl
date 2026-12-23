# Written by gen/convert.jl from math/gga/oblyp_d_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:oblyp_d_xc}) = Val(:oblyp_d_xc)
_math_external(::Val{:oblyp_d_xc}) = ()
_math_defaults(::Val{:oblyp_d_xc}, ::Type{Float64}) = (;)
_math_defaults(::Val{:oblyp_d_xc}, ::Type{Float32}) = (;)
_math_defaults(::Val{:oblyp_d_xc}, ::Type{BigFloat}) = (;)
_math_constants(::Val{:oblyp_d_xc}, ::Type{Float64}) = (; _c1 = 0.05047, _c2 = 0.14, _c3 = 0.2196, _c4 = 0.363, _c5 = 0.00401)
_math_constants(::Val{:oblyp_d_xc}, ::Type{Float32}) = (; _c1 = 0.05047f0, _c2 = 0.14f0, _c3 = 0.2196f0, _c4 = 0.363f0, _c5 = 0.00401f0)
_math_constants(::Val{:oblyp_d_xc}, ::Type{BigFloat}) = (; _c1 = big"0.05047", _c2 = big"0.140", _c3 = big"0.2196", _c4 = big"0.363", _c5 = big"0.00401")

@inline function _math_construct(::Val{:oblyp_d_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1, _c2, _c3, _c4, _c5) = _math_constants(Val(:oblyp_d_xc), _R)
    return MathMix(XC(((convert(_R, 1), _math_semilocal(_math_build(Val(:lyp_c), _T, _P, (; a = _c1, b = _c2, c = _c3, d = _c4)))), (convert(_R, 1), _math_semilocal(_math_build(Val(:b88_x), _T, _P, (; beta = _c5, gamma = convert(_R, 6))))))), (), nothing)
end
