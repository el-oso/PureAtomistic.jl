# The workspace symmetric eigensolver of `SCF`: accuracy against LinearAlgebra, the lower-triangle
# contract, exact cases, generic indexing, errors and allocation.

@testmodule EigenRef begin
    using LinearAlgebra: Symmetric
    using Random: AbstractRNG

    export random_symmetric

    """A random symmetric `n×n` `Matrix{T}` with entries uniform in [-1, 1)."""
    function random_symmetric(rng::AbstractRNG, ::Type{T}, n::Int) where {T}
        M = 2 .* rand(rng, T, n, n) .- 1
        return Matrix(Symmetric(M, :L))
    end
end

# The constants 8 and 16 are class (c). Measured maxima, as multiples of n eps(T) opnorm(A) for the
# residual and the eigenvalue difference and of n eps(T) for the orthogonality, at n = 1, 2, 7, 13, 66:
#   Float64 residual       0, 0.077, 0.30, 0.14, 0.038
#   Float64 orthogonality  0, 0.50, 0.43, 0.35, 0.17
#   Float64 eigenvalues    0, 0.12, 0.57, 0.14, 0.12
#   Float32 residual       0, 0.33, 0.32, 0.23, 0.042
#   Float32 orthogonality  0, 0.50, 0.43, 0.46, 0.16
#   Float32 eigenvalues    0, 0.33, 0.21, 0.21, 0.095
@testitem "eigen: against LinearAlgebra" setup = [EigenRef] begin
    using QuantumEngine.SCF: EigenWorkspace, symmetric_eigen!
    using LinearAlgebra: Symmetric, Diagonal, I, eigvals, opnorm
    using Random: MersenneTwister
    rng = MersenneTwister(41)
    for T in (Float64, Float32), n in (1, 2, 7, 13, 66)
        A = random_symmetric(rng, T, n)
        A0 = copy(A)
        ws = EigenWorkspace{T}(n)
        λ, V = zeros(T, n), zeros(T, n, n)
        @test symmetric_eigen!(λ, V, A, ws) === λ
        @test A == A0
        nA = opnorm(A)
        @test maximum(abs, A * V - V * Diagonal(λ)) <= 8 * n * eps(T) * nA
        @test maximum(abs, V' * V - I) <= 8 * n * eps(T)
        @test maximum(abs, λ - eigvals(Symmetric(A))) <= 16 * n * eps(T) * nA
        @test issorted(λ)
    end
end

# Entries far below the largest one: f² + g² of a rotation falls below floatmin(T) (the 3×3 cases,
# where √(f² + g²) of subnormal squares gives an orthogonality error near 7.6e9 n eps for Float64
# and 2.5e4 n eps for Float32), and the 5×5 one, found by a random search, has a rotation with
# f = g = 0. Measured maxima, as multiples of the bounds' scales: residual 0.073, orthogonality
# 0.33, eigenvalues 0.15.
@testitem "eigen: graded matrices" begin
    using QuantumEngine.SCF: EigenWorkspace, symmetric_eigen!
    using LinearAlgebra: SymTridiagonal, Symmetric, Diagonal, I, eigvals, opnorm
    cases = (
        Matrix(SymTridiagonal([1.0e-306, 1.0e-321, 1.0e-167, 1.0e-246, -1.0e-112], [1.0e-307, -1.0e-177, 1.0e-11, 1.0e-51])),
        [1.0 0.0 0.0; 0.0 1.0e-160 1.0e-160; 0.0 1.0e-160 3.0e-160],
        Float32[1 0 0; 0 1.0f-22 1.0f-22; 0 1.0f-22 3.0f-22],
    )
    for A in cases
        T, n = eltype(A), size(A, 1)
        λ, V = zeros(T, n), zeros(T, n, n)
        symmetric_eigen!(λ, V, A, EigenWorkspace{T}(n))
        nA = opnorm(A)
        @test maximum(abs, A * V - V * Diagonal(λ)) <= 8 * n * eps(T) * nA
        @test maximum(abs, V' * V - I) <= 8 * n * eps(T)
        @test maximum(abs, λ - eigvals(Symmetric(A))) <= 16 * n * eps(T) * nA
        @test issorted(λ)
    end
end

@testitem "eigen: lower triangle only" setup = [EigenRef] begin
    using QuantumEngine.SCF: EigenWorkspace, symmetric_eigen!
    using Random: MersenneTwister
    rng = MersenneTwister(3)
    for T in (Float64, Float32)
        A = random_symmetric(rng, T, 13)
        ws = EigenWorkspace{T}(13)
        λ1, V1, λ2, V2 = zeros(T, 13), zeros(T, 13, 13), zeros(T, 13), zeros(T, 13, 13)
        symmetric_eigen!(λ1, V1, A, ws)
        A[1, 2] = 100
        symmetric_eigen!(λ2, V2, A, ws)
        @test λ1 == λ2
        @test V1 == V2
    end
end

@testitem "eigen: exact cases" begin
    using QuantumEngine.SCF: EigenWorkspace, symmetric_eigen!
    using LinearAlgebra: Diagonal
    ws = EigenWorkspace{Float64}(3)
    λ, V = zeros(3), zeros(3, 3)
    symmetric_eigen!(λ, V, Diagonal([3.0, 1.0, 2.0]), ws)
    @test λ == [1.0, 2.0, 3.0]
    @test V == [0.0 0.0 1.0; 1.0 0.0 0.0; 0.0 1.0 0.0]
    # Class (b): by Weyl's theorem each eigenvalue moves by at most the backward error ‖ΔA‖₂, which
    # the residual bound of "eigen: against LinearAlgebra" caps at 8 n eps(T) ‖A‖₂ = 8 · 2 · eps · 3.
    ws2 = EigenWorkspace{Float64}(2)
    λ2, V2 = zeros(2), zeros(2, 2)
    symmetric_eigen!(λ2, V2, [2.0 1.0; 1.0 2.0], ws2)
    @test all(abs.(λ2 - [1.0, 3.0]) .<= 48 * eps(Float64))
    # A zero matrix: eigenvalues zero, eigenvectors the identity.
    symmetric_eigen!(λ2, V2, zeros(2, 2), ws2)
    @test λ2 == [0.0, 0.0]
    @test V2 == [1.0 0.0; 0.0 1.0]
    # Equal eigenvalues keep their order of appearance (a stable sort).
    symmetric_eigen!(λ, V, Diagonal([2.0, 1.0, 2.0]), ws)
    @test λ == [1.0, 2.0, 2.0]
    @test V == [0.0 1.0 0.0; 1.0 0.0 0.0; 0.0 0.0 1.0]
    # A one-by-one matrix.
    ws1 = EigenWorkspace{Float32}(1)
    λ1, V1 = zeros(Float32, 1), zeros(Float32, 1, 1)
    symmetric_eigen!(λ1, V1, fill(-3.0f0, 1, 1), ws1)
    @test λ1 == [-3.0f0] && V1 == fill(1.0f0, 1, 1)
end

@testitem "eigen: generic indexing" setup = [EigenRef] begin
    using QuantumEngine.SCF: EigenWorkspace, symmetric_eigen!
    using OffsetArrays: OffsetArray
    using Random: MersenneTwister
    rng = MersenneTwister(7)
    for T in (Float64, Float32)
        n = 13
        A = random_symmetric(rng, T, n)
        ws = EigenWorkspace{T}(n)
        λ, V = zeros(T, n), zeros(T, n, n)
        symmetric_eigen!(λ, V, A, ws)
        OA = OffsetArray(copy(A), -3, 5)
        Oλ, OV = OffsetArray(zeros(T, n), 4), OffsetArray(zeros(T, n, n), -6, 2)
        @test symmetric_eigen!(Oλ, OV, OA, ws) === Oλ
        @test parent(Oλ) == λ
        @test parent(OV) == V
        @test axes(Oλ) == (5:(n + 4),) && axes(OV) == (-5:(n - 6), 3:(n + 2))
        PA, Pλ, PV = zeros(T, n + 2, n + 1), zeros(T, n + 3), zeros(T, n + 1, n + 4)
        PA[2:(n + 1), 1:n] .= A
        vA, vλ, vV = view(PA, 2:(n + 1), 1:n), view(Pλ, 3:(n + 2)), view(PV, 1:n, 4:(n + 3))
        symmetric_eigen!(vλ, vV, vA, ws)
        @test parent(vλ)[3:(n + 2)] == λ
        @test parent(vV)[1:n, 4:(n + 3)] == V
        # The workspace's own buffers as outputs, and a workspace scratch matrix as input.
        ws.B .= A
        @test symmetric_eigen!(ws.λ, ws.V, ws.B, ws) === ws.λ
        @test ws.λ == λ && ws.V == V
        @test ws.B == A
    end
end

@testitem "eigen: errors" begin
    using QuantumEngine.SCF: EigenWorkspace, symmetric_eigen!
    using QuantumEngine: NumericalError
    ws = EigenWorkspace{Float64}(3)
    @test ws.n == 3 && ws.nfloored == 0
    @test size(ws.A) == size(ws.B) == size(ws.V) == (3, 3) && length(ws.λ) == 3
    @test_throws "scf: symmetric_eigen! needs λ of length 3, got 2" symmetric_eigen!(zeros(2), zeros(3, 3), zeros(3, 3), ws)
    @test_throws "scf: symmetric_eigen! needs V of size (3, 3), got (3, 2)" symmetric_eigen!(zeros(3), zeros(3, 2), zeros(3, 3), ws)
    @test_throws "scf: symmetric_eigen! needs A of size (3, 3), got (4, 3)" symmetric_eigen!(zeros(3), zeros(3, 3), zeros(4, 3), ws)
    @test_throws DimensionMismatch symmetric_eigen!(zeros(3), zeros(3, 3), zeros(4, 3), ws)
    @test_throws "scf: EigenWorkspace needs n ≥ 0, got -1" EigenWorkspace{Float64}(-1)
    A = [1.0 0.0 0.0; NaN 2.0 0.0; 0.0 1.0 3.0]
    @test_throws NumericalError symmetric_eigen!(zeros(3), zeros(3, 3), A, ws)
    @test_throws "the symmetric eigensolver did not converge in 90 sweeps" symmetric_eigen!(zeros(3), zeros(3, 3), A, ws)
    # An empty matrix has no eigenpairs.
    ws0 = EigenWorkspace{Float64}(0)
    @test symmetric_eigen!(zeros(0), zeros(0, 0), zeros(0, 0), ws0) == zeros(0)
end

@testitem "eigen: inference" begin
    using QuantumEngine.SCF: EigenWorkspace, symmetric_eigen!
    using OffsetArrays: OffsetArray
    for T in (Float64, Float32)
        ws = @inferred EigenWorkspace{T}(4)
        @test ws isa EigenWorkspace{T}
        @test (@inferred symmetric_eigen!(zeros(T, 4), zeros(T, 4, 4), ones(T, 4, 4), ws)) isa Vector{T}
        Oλ = OffsetArray(zeros(T, 4), 2)
        @test (@inferred symmetric_eigen!(Oλ, view(zeros(T, 5, 5), 1:4, 2:5), ones(T, 4, 4), ws)) === Oλ
    end
end

@testitem "eigen: allocation-free" tags = [:checks] setup = [EigenRef] begin
    using QuantumEngine.SCF: EigenWorkspace, symmetric_eigen!
    using StrictModeTest
    using Random: MersenneTwister
    rng = MersenneTwister(11)
    n = 13
    for T in (Float64, Float32)
        A = random_symmetric(rng, T, n)
        ws = EigenWorkspace{T}(n)
        λ, V = zeros(T, n), zeros(T, n, n)
        # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
        @test (@test_noalloc symmetric_eigen!(λ, V, A, ws)) === λ
        PA, Pλ, PV = zeros(T, n + 1, n + 1), zeros(T, n + 1), zeros(T, n + 1, n + 1)
        PA[2:end, 2:end] .= A
        vλ, vV, vA = view(Pλ, 2:(n + 1)), view(PV, 2:(n + 1), 1:n), view(PA, 2:(n + 1), 2:(n + 1))
        @test (@test_noalloc symmetric_eigen!(vλ, vV, vA, ws)) === vλ
        @test vλ == λ
    end
end
