# The direct-KKT kernels of the constrained-step gate (`test/scans/constrained_step_kernels.jl`).

@testitem "qp kkt: steps solve the constrained problem" begin
    using LinearAlgebra
    using Random: Xoshiro
    Base.include(@__MODULE__, joinpath(pkgdir(QuantumEngine), "test", "scans", "constrained_step_kernels.jl"))
    K = ConstrainedStepKernels
    rng = Xoshiro(7)
    bad_return = Tuple[]
    bad_dev = Tuple[]
    bad_res = Tuple[]
    for T in (Float64, Float32), (n, m) in ((9, 3), (36, 12))
        A = randn(rng, T, n, n)
        H = A * A' + T(n) * I
        g = randn(rng, T, n)
        C = randn(rng, T, m, n)
        r = randn(rng, T, m) / 10
        ws = K.KKTWorkspace{T}(n, m)
        K.kkt_assemble!(ws, H, g, C, r)
        KKT = copy(ws.K)
        # The solution in BigFloat of the same system is the reference.
        ref = T.(BigFloat.(KKT) \ BigFloat.(ws.rhs))[1:n]
        κ = cond(Float64.(KKT))
        bound = 10 * κ * eps(T)
        for (name, f) in (("getrf", K.kkt_getrf_step!), ("lu", K.kkt_lu_step), ("bk", K.kkt_bk_step))
            dx = zeros(T, n)
            f(dx, ws, H, g, C, r) === dx || push!(bad_return, (name, T, n, m))
            dev = maximum(abs, dx - ref) / maximum(abs, ref)
            res = maximum(abs, C * dx + r)
            println("kkt $name $T n=$n m=$m: dev $(dev / (κ * eps(T))) κ eps, residual $(res / (κ * eps(T))) κ eps")
            dev <= bound || push!(bad_dev, (name, T, n, m))
            res <= bound * maximum(abs, ref) || push!(bad_res, (name, T, n, m))
        end
    end
    @test isempty(bad_return)
    @test isempty(bad_dev)
    @test isempty(bad_res)
end

@testitem "qp kkt: errors" begin
    using LinearAlgebra: SingularException
    Base.include(@__MODULE__, joinpath(pkgdir(QuantumEngine), "test", "scans", "constrained_step_kernels.jl"))
    K = ConstrainedStepKernels
    n, m = 6, 2
    H = [i == j ? 2.0 : 0.0 for i in 1:n, j in 1:n]
    g = ones(n)
    C = [Float64(i + j) for i in 1:m, j in 1:n]
    C[2, :] .= C[1, :]
    r = ones(m)
    ws = K.KKTWorkspace{Float64}(n, m)
    for f in (K.kkt_getrf_step!, K.kkt_lu_step, K.kkt_bk_step)
        @test_throws SingularException f(zeros(n), ws, H, g, C, r)
        @test_throws "kkt: dx must have 6 entries, got 5" f(zeros(n - 1), ws, H, g, C, r)
        @test_throws "kkt: H must be 6 × 6, got 5 × 5" f(zeros(n), ws, H[1:5, 1:5], g, C, r)
        @test_throws "kkt: C must be 2 × 6, got 2 × 5" f(zeros(n), ws, H, g, C[:, 1:5], r)
        @test_throws "kkt: r must have 2 entries, got 3" f(zeros(n), ws, H, g, C, ones(3))
    end
    @test_throws "kkt: rhs must have 8 entries, got 7" K.kkt_rhs!(zeros(7), g, r)
end

@testitem "qp kkt: generic indexing is declared" begin
    using OffsetArrays: OffsetVector
    Base.include(@__MODULE__, joinpath(pkgdir(QuantumEngine), "test", "scans", "constrained_step_kernels.jl"))
    K = ConstrainedStepKernels
    @test_throws ArgumentError K.kkt_rhs!(OffsetVector(zeros(5), 0:4), ones(3), ones(2))
end

@testitem "qp kkt: StrictMode policy" tags = [:checks] begin
    using StrictModeTest: test_signatures
    Base.include(@__MODULE__, joinpath(pkgdir(QuantumEngine), "test", "scans", "constrained_step_kernels.jl"))
    K = ConstrainedStepKernels
    sigs = Any[]
    for T in (Float64, Float32)
        V, M, W = Vector{T}, Matrix{T}, K.KKTWorkspace{T}
        append!(
            sigs, [
                (K.kkt_rhs!, (V, V, V)),
                (K.kkt_assemble!, (W, M, V, M, V)),
                (K.kkt_getrf_step!, (V, W, M, V, M, V)),
                (K.kkt_lu_step, (V, W, M, V, M, V)),
                (K.kkt_bk_step, (V, W, M, V, M, V)),
                (K._check, (W, V, M, V, M, V)),
            ]
        )
    end
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
    noalloc = filter(s -> endswith(string(nameof(s[1])), "!"), sigs)
    @test all(f -> f.status === :pass, test_signatures(noalloc; guarantees = (:noalloc,)))
end

# The range-space prototype (`test/scans/range_space_step.jl`) against the dense KKT solve of the
# same problem, on random dense constraint rows and on rows with the zero pattern of constraint rows.
@testitem "range space prototype: matches the KKT step" begin
    using LinearAlgebra
    using Random: Xoshiro
    Base.include(@__MODULE__, joinpath(pkgdir(QuantumEngine), "test", "scans", "range_space_step.jl"))
    Base.include(@__MODULE__, joinpath(pkgdir(QuantumEngine), "test", "scans", "constrained_step_kernels.jl"))
    R, K = RangeSpaceStep, ConstrainedStepKernels
    rng = Xoshiro(5)
    for T in (Float64, Float32), (n, m) in ((9, 1), (36, 6), (93, 12)), sparse in (false, true)
        A = randn(rng, T, n, n)
        H = A * A' + T(n) * I
        Hinv = inv(H)
        Hinv = (Hinv + Hinv') / 2
        g, r = randn(rng, T, n), randn(rng, T, m) / 10
        C = randn(rng, T, m, n)
        sparse && (C .*= [abs(j - 3i) < 6 for i in 1:m, j in 1:n])
        dx = zeros(T, n)
        @test R.range_space_step!(dx, R.RangeSpaceWorkspace{T}(n, m), Hinv, g, C, r) === dx
        ref = K.kkt_lu_step(zeros(T, n), K.KKTWorkspace{T}(n, m), H, g, C, r)
        κ = cond(Float64.([H C'; C zeros(T, m, m)]))
        @test maximum(abs, dx - ref) <= 10 * κ * eps(T) * maximum(abs, ref)
    end
    C = [1.0 0 0 0; 2.0 0 0 0]
    @test_throws "range space: the Schur complement is not positive definite" R.range_space_step!(zeros(4), R.RangeSpaceWorkspace{Float64}(4, 2), Matrix(0.5I, 4, 4), ones(4), C, ones(2))
    @test_throws "range space: the workspace is for n = 4 and m = 2" R.range_space_step!(zeros(3), R.RangeSpaceWorkspace{Float64}(4, 2), Matrix(0.5I, 4, 4), ones(4), C, ones(2))
end

@testitem "range space prototype: StrictMode policy" tags = [:checks] begin
    using StrictModeTest: test_signatures
    Base.include(@__MODULE__, joinpath(pkgdir(QuantumEngine), "test", "scans", "range_space_step.jl"))
    R = RangeSpaceStep
    sigs = Any[]
    for T in (Float64, Float32)
        V, M = Vector{T}, Matrix{T}
        S = SubArray{T, 1, M, Tuple{Base.Slice{Base.OneTo{Int}}, Int}, true}
        push!(sigs, (R.range_space_step!, (V, R.RangeSpaceWorkspace{T}, M, V, M, V)), (R.cholesky_solve!, (M, V)), (R.scaled_add!, (V, T, V)), (R.scaled_add!, (S, T, S)))
    end
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing, :noalloc)))
end
