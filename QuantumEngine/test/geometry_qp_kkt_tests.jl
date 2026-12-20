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

@testitem "qp kkt: allocation-free" tags = [:checks] begin
    using LinearAlgebra
    using StrictModeTest: @test_noalloc
    Base.include(@__MODULE__, joinpath(pkgdir(QuantumEngine), "test", "scans", "constrained_step_kernels.jl"))
    K = ConstrainedStepKernels
    for T in (Float64, Float32)
        n, m = 9, 3
        H = Matrix{T}(2I, n, n)
        g, r = ones(T, n), ones(T, m)
        C = T[i == j ? 1 : 0 for i in 1:m, j in 1:n]
        ws = K.KKTWorkspace{T}(n, m)
        dx = zeros(T, n)
        @test (@test_noalloc K.kkt_getrf_step!(dx, ws, H, g, C, r)) === dx
        @test (@test_noalloc K.kkt_assemble!(ws, H, g, C, r)) === ws
        @test (@test_noalloc K.kkt_rhs!(ws.rhs, g, r)) === ws.rhs
    end
end
