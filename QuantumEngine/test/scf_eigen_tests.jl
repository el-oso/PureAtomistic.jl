# The workspace symmetric eigensolver of `SCF`: accuracy against LinearAlgebra, the lower-triangle
# contract, exact cases, generic indexing, errors and allocation.

@testmodule EigenRef begin
    using LinearAlgebra: Symmetric, Diagonal, I, opnorm
    using Random: AbstractRNG
    using QuantumEngine.SCF: EigenWorkspace, symmetric_eigen!

    export random_symmetric, bound_checks

    """A random symmetric `n×n` `Matrix{T}` with entries uniform in [-1, 1)."""
    function random_symmetric(rng::AbstractRNG, ::Type{T}, n::Int) where {T}
        M = 2 .* rand(rng, T, n, n) .- 1
        return Matrix(Symmetric(M, :L))
    end

    """
    The number of eigenvalues of the symmetric `A` below `μ`: the number of negative pivots of
    `A − μI` (Sylvester's law of inertia), eliminated in 512-bit BigFloat, where every entry of a
    Float64 or Float32 matrix is exact.
    """
    function count_below(A::AbstractMatrix, μ)
        return setprecision(BigFloat, 512) do
            n = size(A, 1)
            M = BigFloat.(A) - BigFloat(μ) * I
            c = 0
            for k in 1:n
                p = M[k, k]
                iszero(p) && error("count_below: zero pivot at μ = $μ")
                c += p < 0
                for j in (k + 1):n, i in (k + 1):n
                    M[i, j] -= M[i, k] * M[k, j] / p
                end
            end
            c
        end
    end

    """
    The eigenpairs of `A` from `symmetric_eigen!` checked against the brief's bounds: the residual
    `‖AV − VΛ‖_max ≤ 8 n eps(T) opnorm(A)` and the orthogonality `‖VᵀV − I‖_max ≤ 8 n eps(T)`, in
    Float64 from the `T` results, and the eigenvalues: the i-th lies within
    `16 n eps(T) opnorm(A)` of the i-th exact eigenvalue, which holds when `count_below` gives at
    most i − 1 below `λ[i] − tol` and at least i below `λ[i] + tol`. The exact counts stand in for
    `eigvals`, which on some graded matrices is itself off by more than the bound. Also whether
    `λ` is sorted.
    """
    function bound_checks(A::AbstractMatrix{T}) where {T}
        n = size(A, 1)
        λ, V = zeros(T, n), zeros(T, n, n)
        symmetric_eigen!(λ, V, A, EigenWorkspace{T}(n))
        A64, λ64, V64 = Float64.(A), Float64.(λ), Float64.(V)
        nA = opnorm(A64)
        res = maximum(abs, A64 * V64 - V64 * Diagonal(λ64)) <= 8 * n * eps(T) * nA
        orth = maximum(abs, V64' * V64 - I) <= 8 * n * eps(T)
        tol = 16 * n * eps(T) * nA
        ev = all(i -> count_below(A64, λ64[i] - tol) <= i - 1 && count_below(A64, λ64[i] + tol) >= i, eachindex(λ64))
        return (; res, orth, ev, sorted = issorted(λ))
    end
end

# The constants 8 and 16 are class (c). Measured maxima, as multiples of n eps(T) opnorm(A) for the
# residual and the eigenvalue difference and of n eps(T) for the orthogonality, at n = 1, 2, 7, 13, 66:
#   Float64 residual       0, 0.077, 0.37, 0.16, 0.054
#   Float64 orthogonality  0, 0.50, 0.86, 0.46, 0.19
#   Float64 eigenvalues    0, 0.12, 0.23, 0.29, 0.14
#   Float32 residual       0, 0.33, 0.27, 0.28, 0.054
#   Float32 orthogonality  0, 0.50, 0.38, 0.46, 0.19
#   Float32 eigenvalues    0, 0.33, 0.23, 0.28, 0.16
@testitem "eigen: against LinearAlgebra" setup = [EigenRef] begin
    using QuantumEngine.SCF: EigenWorkspace, symmetric_eigen!
    using LinearAlgebra: Symmetric, Diagonal, I, eigvals, opnorm
    using Random: MersenneTwister
    rng = MersenneTwister(41)
    bad_return, bad_input, bad_residual, bad_orth, bad_eigvals, bad_sorted = ntuple(_ -> Tuple{DataType,Int}[], 6)
    for T in (Float64, Float32), n in (1, 2, 7, 13, 66)
        A = random_symmetric(rng, T, n)
        A0 = copy(A)
        ws = EigenWorkspace{T}(n)
        λ, V = zeros(T, n), zeros(T, n, n)
        symmetric_eigen!(λ, V, A, ws) === λ || push!(bad_return, (T, n))
        A == A0 || push!(bad_input, (T, n))
        nA = opnorm(A)
        maximum(abs, A * V - V * Diagonal(λ)) <= 8 * n * eps(T) * nA || push!(bad_residual, (T, n))
        maximum(abs, V' * V - I) <= 8 * n * eps(T) || push!(bad_orth, (T, n))
        maximum(abs, λ - eigvals(Symmetric(A))) <= 16 * n * eps(T) * nA || push!(bad_eigvals, (T, n))
        issorted(λ) || push!(bad_sorted, (T, n))
    end
    @test isempty(bad_return)
    @test isempty(bad_input)
    @test isempty(bad_residual)
    @test isempty(bad_orth)
    @test isempty(bad_eigvals)
    @test isempty(bad_sorted)
end

# Entries far below the largest one. The deflation floor sets them aside before any rotation;
# rotations that form √(f² + g²) from their subnormal squares give orthogonality errors near
# 7.6e9 n eps (Float64) and 2.5e4 n eps (Float32) on the 3×3 cases. Measured maxima, as multiples
# of the bounds' scales: residual 0.073, orthogonality 0.20, eigenvalues 0.15 (the 5×5 case).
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
    # A non-finite entry of the lower triangle is rejected before any work; the upper triangle is
    # not read.
    msg = "the symmetric eigensolver needs a finite matrix; the lower triangle of A has a non-finite entry"
    A = [1.0 0.0 0.0; NaN 2.0 0.0; 0.0 1.0 3.0]
    @test_throws NumericalError symmetric_eigen!(zeros(3), zeros(3, 3), A, ws)
    @test_throws msg symmetric_eigen!(zeros(3), zeros(3, 3), A, ws)
    @test_throws msg symmetric_eigen!(zeros(1), zeros(1, 1), fill(NaN, 1, 1), EigenWorkspace{Float64}(1))
    @test_throws msg symmetric_eigen!(zeros(2), zeros(2, 2), [Inf 0.0; 0.0 1.0], EigenWorkspace{Float64}(2))
    @test symmetric_eigen!(zeros(2), zeros(2, 2), [1.0 NaN; 0.0 2.0], EigenWorkspace{Float64}(2)) == [1.0, 2.0]
    # The QL iteration's step limit, reached through a NaN placed in the tridiagonal matrix itself
    # (finite input converges).
    ws.d .= [1.0, NaN, 3.0]
    ws.e .= [1.0, 1.0, 0.0]
    @test_throws "the symmetric eigensolver did not converge in 90 sweeps" QuantumEngine.SCF._ql!(ws)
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

# Columns whose entries below the diagonal are tiny beside the largest entry of the matrix: their
# squares are subnormal unless the reflector is built from the column scaled by a power of two.
# Unscaled, the reflectors are not orthogonal (Float64 t = 1e-160: 9.4e12 times each bound; the
# Float32 4×4: an orthogonality error of 2e4 n eps in Q). In the random family below (X + Xᵀ, the
# entries of X (2u − 1)·10^(−15v)), the unscaled reflectors fail the bounds on 10 of the 5000.
@testitem "eigen: reflectors of tiny columns" setup = [EigenRef] begin
    using Random: MersenneTwister
    cases = Any[[1 t t; t 1 0; t 0 2] for t in (1.0e-160, 1.0e-155, 1.0e-154, 1.0f-20, 1.0f-19)]
    push!(cases, Float32[1 0.5 0 0; 0.5 2 1.0f-21 2.0f-21; 0 1.0f-21 3 0.1; 0 2.0f-21 0.1 4])
    rng = MersenneTwister(17)
    for _ in 1:5000
        n = rand(rng, 2:7)
        M = (2 .* rand(rng, Float32, n, n) .- 1) .* 10.0f0 .^ (-15 .* rand(rng, Float32, n, n))
        push!(cases, M + M')
    end
    bad = [i for i in eachindex(cases) if (r = bound_checks(cases[i]); !(r.res && r.orth && r.ev && r.sorted))]
    @test isempty(bad)
end

# A subnormal largest entry: the factor 2^−k that brings it into [1, 2) overflows, so it is applied
# in two exact steps. Every scaling by a power of two is exact here, so the eigenvectors equal those
# of A·2^600 (a matrix of normal numbers, held to the bounds) and the eigenvalues equal its
# eigenvalues times 2^−600, each rounded once.
@testitem "eigen: subnormal largest entry" setup = [EigenRef] begin
    using QuantumEngine.SCF: EigenWorkspace, symmetric_eigen!
    using LinearAlgebra: Symmetric
    using Random: MersenneTwister
    for (A, λexact) in (
            (fill(1.0e-308, 1, 1), [1.0e-308]), (fill(-2.57e-313, 1, 1), [-2.57e-313]),
            (fill(-2.57f-40, 1, 1), [-2.57f-40]), ([1.0e-310 0; 0 2.0e-310], [1.0e-310, 2.0e-310]),
        )
        T, n = eltype(A), size(A, 1)
        λ, V = zeros(T, n), zeros(T, n, n)
        symmetric_eigen!(λ, V, A, EigenWorkspace{T}(n))
        @test λ == λexact
    end
    rng = MersenneTwister(5)
    M = randn(rng, 5, 5)
    for A in ([1.0e-310 1.0e-311; 1.0e-311 2.0e-310], Matrix(Symmetric(M, :L)) .* 4.94e-322)
        n = size(A, 1)
        λ, V, λs, Vs = zeros(n), zeros(n, n), zeros(n), zeros(n, n)
        symmetric_eigen!(λ, V, A, EigenWorkspace{Float64}(n))
        As = A .* 2.0^600
        symmetric_eigen!(λs, Vs, As, EigenWorkspace{Float64}(n))
        @test all(isfinite, λ) && λ == λs .* 2.0^-600 && V == Vs
        r = bound_checks(As)
        @test r.res && r.orth && r.ev && r.sorted
    end
end

# Off-diagonal entries far below the largest entry, beside diagonal entries so small that the
# relative deflation test eps(T)(|d[m]| + |d[m+1]|) is out of reach of the rotations: without the
# floor √floatmin(T) (LAPACK dsteqr adds floatmin(T) to its test on e[m]²) these do not converge.
@testitem "eigen: deflation floor" setup = [EigenRef] begin
    using LinearAlgebra: SymTridiagonal
    cases = (
        Float32[
            5.735037f-13 6.997439f-33 4.4263267f-13 -2.7548248f-33 -6.186367f-30;
            6.997439f-33 0 1.6040241f-33 0 0;
            4.4263267f-13 1.6040241f-33 8.431838f-13 -6.806648f-33 -4.3920915f-30;
            -2.7548248f-33 0 -6.806648f-33 0 0;
            -6.186367f-30 0 -4.3920915f-30 0 0
        ],
        Matrix(
            SymTridiagonal(
                [-8.203224120534073e-81, -4.820105948118907e-257, 7.751105954943139e-273, 1.32e-321],
                [-6.4656736268351e-17, 8.637837553109175e-185, 3.831635595864857e-257],
            )
        ),
    )
    bad = [i for i in eachindex(cases) if (r = bound_checks(cases[i]); !(r.res && r.orth && r.ev && r.sorted))]
    @test isempty(bad)
end

# A rotation whose f and g are subnormal: c = g/r and s = f/r carry the absolute rounding error of
# f and g unless both are first scaled by a power of two. The tridiagonal matrix (an orthogonality
# error of 1.5e11 n eps with neither this scaling nor the deflation floor) is kept accurate by the
# floor alone, which deflates its tiny off-diagonal entries; the rotation itself is checked on
# subnormal f and g, where the unscaled quotients have c² + s² far from 1.
@testitem "eigen: rotations of subnormal entries" setup = [EigenRef] begin
    using LinearAlgebra: SymTridiagonal
    using QuantumEngine.SCF: _scaled_rotation
    A = Matrix(
        SymTridiagonal(
            [-6.5757536164e-313, -2.94643901296936e-129, -3.7316883825107627e-169, -2.0805151342385343e-193, -9.078158181658722e-241, -1.3192484254477187e-233],
            [-3.486100687667659e-257, 8.226e-321, -9.987750061619978e-161, -6.677286471473325e-177, -9.061724646145146e-9],
        )
    )
    r = bound_checks(A)
    @test r.res && r.orth && r.ev && r.sorted
    for (f, g) in ((3.0e-321, -7.0e-322), (-1.0e-310, 4.0e-315), (2.0f-44, 3.0f-45), (5.0e-324, 5.0e-324))
        T = typeof(f)
        local r, s, c
        r, s, c = _scaled_rotation(f, g)
        @test abs(c^2 + s^2 - 1) <= 2 * eps(T)
        @test abs(big(r) - sqrt(big(f)^2 + big(g)^2)) <= nextfloat(zero(T))
    end
    @test _scaled_rotation(0.0, 0.0) == (0.0, 0.0, 1.0)
end

# Zeros of either sign are stored as +0.0, so a −0.0 eigenvalue does not sort after a +0.0 one.
@testitem "eigen: signed zeros" begin
    using QuantumEngine.SCF: EigenWorkspace, symmetric_eigen!
    λ, V = zeros(2), zeros(2, 2)
    symmetric_eigen!(λ, V, [0.0 0.0; 0.0 -0.0], EigenWorkspace{Float64}(2))
    @test issorted(λ) && λ == [0.0, 0.0] && all(x -> !signbit(x), λ)
end
