# The Davidson iteration of `SCF` on matrices whose spectra are known: clustered and degenerate low
# ends, a lowest root that no unit seed reaches, restarts, and the errors.

@testmodule DavidsonOps begin
    using QuantumEngine.SCF: SCF
    using LinearAlgebra: mul!, qr, Diagonal, Symmetric
    using Random: MersenneTwister

    export MatrixOperator, with_spectrum

    "The symmetric matrix `A` as an operator that counts the calls and the columns of `products!`."
    mutable struct MatrixOperator{T}
        const A::Matrix{T}
        calls::Int
        columns::Int
    end
    MatrixOperator(A::Matrix) = MatrixOperator(A, 0, 0)
    function SCF.products!(AV::AbstractMatrix, op::MatrixOperator, V::AbstractMatrix)
        op.calls += 1
        op.columns += size(V, 2)
        return mul!(AV, op.A, V)
    end

    """
        with_spectrum(λ, seed; mixing = 0.02) -> Matrix

    A symmetric matrix with the eigenvalues `λ` and eigenvectors near the unit vectors (`mixing` is the
    size of the random part of the matrix that is orthogonalized), so that its diagonal preconditions it.
    """
    function with_spectrum(λ::Vector{T}, seed; mixing = 0.02) where {T}
        m = length(λ)
        Q = Matrix(qr(Diagonal(ones(m)) + mixing .* (2 .* rand(MersenneTwister(seed), m, m) .- 1)).Q)
        return T.(Matrix(Symmetric(Q * Diagonal(Float64.(λ)) * Q')))
    end
end

# A Ritz value lies within its residual norm of an eigenvalue of a symmetric matrix, and the dense eigenvalues carry a
# rounding error of `2m eps ‖A‖_F`. The vectors are orthogonalized twice, which leaves their products at the
# rounding of a sum of `m` terms, `m eps`.
@testitem "davidson: matrix" setup = [DavidsonOps] begin
    using QuantumEngine.SCF: davidson
    using LinearAlgebra: Symmetric, eigvals, diag, norm, I
    m = 200
    # Eight roots within 0.02 at the low end, the others spread over 1 to 20.
    A = with_spectrum([collect(range(0.5, 0.52; length = 8)); collect(range(1.0, 20.0; length = m - 8))], 1)
    λ = eigvals(Symmetric(A))
    tol = 1.0e-9
    bound = tol + 2m * eps() * norm(A)
    for nroots in (1, 3, 8, 12)
        op = MatrixOperator(A)
        θ, X, res, products = davidson(op, diag(A), nroots; tol)
        @test maximum(abs, θ .- λ[1:nroots]) <= bound
        @test all(<=(tol), res)
        @test [norm(A * X[:, k] - θ[k] * X[:, k]) for k in 1:nroots] ≈ res atol = 2m * eps() * norm(A)
        @test X' * X ≈ I atol = m * eps()
        # The vectors of one iteration go through one call.
        @test op.columns == products
        @test op.calls < products
    end
    # A limit that forces restarts gives the same roots.
    θ, _, res, products = davidson(MatrixOperator(A), diag(A), 3; tol, max_products = 1000, limit = 12)
    @test products > 12
    @test maximum(abs, θ .- λ[1:3]) <= bound
    A32 = Float32.(A)
    θ32, _, res32, _ = davidson(MatrixOperator(A32), diag(A32), 3; tol = 1.0f-3)
    @test θ32 isa Vector{Float32}
    @test all(<=(1.0f-3), res32)
    @test maximum(abs, θ32 .- λ[1:3]) <= 1.0e-3 + 2m * eps(Float32) * norm(A)
    # A space smaller than the subspace is spanned whole.
    B = with_spectrum([1.0, 2.0, 3.0], 2)
    @test davidson(MatrixOperator(B), diag(B), 3; tol)[1] ≈ [1.0, 2.0, 3.0] atol = 1.0e-13
end

@testitem "davidson: degenerate" setup = [DavidsonOps] begin
    using QuantumEngine.SCF: davidson
    using LinearAlgebra: diag, norm, I
    m = 80
    A = with_spectrum([0.3, 0.3, 0.3, 0.7, 0.7, collect(range(1.0, 5.0; length = m - 5))...], 3)
    tol = 1.0e-9
    θ, X, _, _ = davidson(MatrixOperator(A), diag(A), 5; tol)
    @test maximum(abs, θ .- [0.3, 0.3, 0.3, 0.7, 0.7]) <= tol + 2m * eps() * norm(A)
    @test X' * X ≈ I atol = m * eps()
    # A request that ends inside a degenerate set gives its value as often as asked.
    @test davidson(MatrixOperator(A), diag(A), 2; tol)[1] ≈ [0.3, 0.3] atol = tol + 2m * eps() * norm(A)
end

# The lowest root lies in a block whose diagonal entries are the largest, so that every unit seed lies in
# the other block and the products never couple the two: only the random seeds reach it.
@testitem "davidson: hidden block" setup = [DavidsonOps] begin
    using QuantumEngine.SCF: davidson
    using LinearAlgebra: diag, norm
    n1, n2 = 50, 20
    A = zeros(n1 + n2, n1 + n2)
    A[1:n1, 1:n1] = with_spectrum(collect(range(1.0, 5.0; length = n1)), 4)
    # 10 I − 0.6 J has the eigenvalue 10 − 0.6 · 20 = −2 once and 10 otherwise.
    A[(n1 + 1):end, (n1 + 1):end] .= -0.6
    for i in (n1 + 1):(n1 + n2)
        A[i, i] += 10
    end
    θ, X, _, _ = davidson(MatrixOperator(A), diag(A), 1; tol = 1.0e-9)
    @test θ[1] ≈ -2 atol = 1.0e-9 + 2 * (n1 + n2) * eps() * norm(A)
    @test norm(X[1:n1, 1]) <= 1.0e-8
end

@testitem "davidson: not converged" setup = [DavidsonOps] begin
    using QuantumEngine.SCF: davidson
    using QuantumEngine.Errors: NumericalError
    using LinearAlgebra: diag
    A = with_spectrum(collect(range(1.0, 5.0; length = 60)), 5; mixing = 0.2)
    op = MatrixOperator(A)
    @test_throws NumericalError davidson(op, diag(A), 2; tol = 1.0e-10, max_products = 12)
    @test_throws "davidson: not converged within max_products = 12" davidson(op, diag(A), 2; tol = 1.0e-10, max_products = 12)
    @test_throws "scf: davidson needs nroots in 1:60, the dimension of the space, got 61" davidson(op, diag(A), 61; tol = 1.0e-10)
    @test_throws "scf: davidson needs nroots in 1:60" davidson(op, diag(A), 0; tol = 1.0e-10)
    @test_throws "scf: davidson needs a finite positive tol" davidson(op, diag(A), 1; tol = 0.0)
    @test_throws "scf: davidson needs max_products ≥ 1, got 0" davidson(op, diag(A), 1; tol = 1.0e-10, max_products = 0)
end
