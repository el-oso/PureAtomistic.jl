# Matrix products of Taylor numbers. For matrix-matrix products LinearAlgebra's generic method
# fails the StrictMode :noboxing proof on concrete signatures (its operand wrapping depends on
# run-time characters) and takes about 4.3 times as long as this loop for 7 to 66 rows of
# Taylor{9,1}. Matrix-vector products keep the generic method, which passes the proofs and is as fast.

# A strided matrix of Taylor numbers, or its transpose or adjoint (the same for a real eltype).
const _TaylorMatrix{D} = Union{StridedMatrix{D}, Transpose{D, <:StridedMatrix{D}}, Adjoint{D, <:StridedMatrix{D}}}

# `C = α A B + β C`; with `β` zero `C` is overwritten, so its previous entries may be anything.
function _mul_kernel!(C::AbstractMatrix{D}, A::_TaylorMatrix{D}, B::_TaylorMatrix{D}, α::Real, β::Real) where {D <: Taylor}
    axes(A, 2) == axes(B, 1) && axes(C, 1) == axes(A, 1) && axes(C, 2) == axes(B, 2) ||
        throw(DimensionMismatch("mul!: C $(axes(C)), A $(axes(A)) and B $(axes(B)) do not match"))
    (Base.mightalias(C, A) || Base.mightalias(C, B)) && throw(ArgumentError("mul!: C must not share memory with A or B"))
    a = D(α)
    b = D(β)
    for j in axes(C, 2), i in axes(C, 1)
        s = zero(D)
        for k in axes(A, 2)
            s += A[i, k] * B[k, j]
        end
        C[i, j] = iszero(β) ? a * s : a * s + b * C[i, j]
    end
    return C
end

"""
    mul!(C, A, B[, α, β])

`C = α A B + β C` for matrices of one Taylor type, `C` strided and `A` and `B` each strided or the
transpose or adjoint of a strided matrix. With `β` zero `C` is overwritten. Throws a
`DimensionMismatch` when the axes do not match and an `ArgumentError` when `C` shares memory with
`A` or `B`.
"""
LinearAlgebra.mul!(C::StridedMatrix{D}, A::_TaylorMatrix{D}, B::_TaylorMatrix{D}, α::Real, β::Real) where {D <: Taylor} =
    _mul_kernel!(C, A, B, α, β)
LinearAlgebra.mul!(C::StridedMatrix{D}, A::_TaylorMatrix{D}, B::_TaylorMatrix{D}) where {D <: Taylor} =
    _mul_kernel!(C, A, B, true, false)
