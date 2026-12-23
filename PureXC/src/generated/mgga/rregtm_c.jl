# Written by gen/convert.jl from math/mgga/rregtm_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:rregtm_c}) = Val(:rregtm_c)
_math_external(::Val{:rregtm_c}) = ()
_math_defaults(::Val{:rregtm_c}, ::Type{Float64}) = (;)
_math_defaults(::Val{:rregtm_c}, ::Type{Float32}) = (;)
_math_defaults(::Val{:rregtm_c}, ::Type{BigFloat}) = (;)

@inline function _math_construct(::Val{:rregtm_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    return MathMix(XC(((convert(_R, 1), _math_semilocal(scan_c(_T))),)), (), nothing)
end
