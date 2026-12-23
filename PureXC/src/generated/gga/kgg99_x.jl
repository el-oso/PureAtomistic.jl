# Written by gen/convert.jl from math/gga/kgg99_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:kgg99_x}) = Val(:kgg99_x)
_math_external(::Val{:kgg99_x}) = ()
_math_defaults(::Val{:kgg99_x}, ::Type{Float64}) = (; k = 0.047)
_math_defaults(::Val{:kgg99_x}, ::Type{Float32}) = (; k = 0.047f0)
_math_defaults(::Val{:kgg99_x}, ::Type{BigFloat}) = (; k = big"0.047")
_math_constants(::Val{:kgg99_x}, ::Type{Float64}) = (; Cx = 0.9305257363491001)
_math_constants(::Val{:kgg99_x}, ::Type{Float32}) = (; Cx = 0.9305257f0)
_math_constants(::Val{:kgg99_x}, ::Type{BigFloat}) = (; Cx = big"9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:kgg99_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; Cx) = _math_constants(Val(:kgg99_x), _R)
    (; k) = _q
    return MathMix(XC((((-k) / Cx, _math_semilocal(lda_x(_T))), (convert(_R, 1), _math_semilocal(_math_build(Val(:gg99_x), _T, _P))))), (), nothing)
end
