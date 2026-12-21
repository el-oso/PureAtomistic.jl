# The matrix products of Taylor numbers against LinearAlgebra's generic method (reached by
# `invoke`), in exact arithmetic so that the order of the sums does not matter.
@testitem "mul! on Taylor matrices equals the generic product (exact)" begin
    using LinearAlgebra: LinearAlgebra, mul!
    using PureTaylor: stored_indices
    D = Taylor{2, 2, 3, Rational{BigInt}, length(stored_indices(Val(2), Val(2), Val(3)))}
    t(i, j) = D(ntuple(q -> Rational{BigInt}(mod(3i + 5j + 7q, 11) - 5, 1 + mod(i + q, 4)), Val(6)))
    A, B = [t(i, j) for i in 1:3, j in 1:4], [t(i + 4, j) for i in 1:4, j in 1:2]
    generic = Tuple{AbstractMatrix, AbstractVecOrMat, AbstractVecOrMat, Number, Number}
    reference(C, A, B, α, β) = invoke(mul!, generic, copy(C), A, B, α, β)
    C0 = [t(i, -j) for i in 1:3, j in 1:2]
    @test mul!(copy(C0), A, B) == reference(C0, A, B, true, false)
    @test mul!(copy(C0), A, B, 2, -1 // 3) == reference(C0, A, B, 2, -1 // 3)
    @test mul!(copy(C0), transpose(permutedims(A)), B, 1, 1) == reference(C0, A, B, 1, 1)
    @test mul!(copy(C0), permutedims(A)', B) == reference(C0, A, B, true, false)
    C1 = [t(i, j) for i in 1:4, j in 1:4]
    @test mul!(copy(C1), transpose(A), A, 1, 2) == reference(C1, transpose(A), A, 1, 2)
    # With β zero the old entries of C do not enter, even when they are not finite.
    Cn = fill(D(ntuple(q -> q == 1 ? Rational{BigInt}(1, 0) : zero(Rational{BigInt}), Val(6))), 3, 2)
    @test mul!(Cn, A, B) == reference(C0, A, B, true, false)
    @test_throws "mul!: C (Base.OneTo(3), Base.OneTo(2)), A (Base.OneTo(3), Base.OneTo(4)) and B (Base.OneTo(3), Base.OneTo(2)) do not match" mul!(copy(C0), A, C0)
    S = [t(i, j) for i in 1:3, j in 1:3]
    @test_throws "mul!: C must not share memory with A or B" mul!(S, S, S)
end
