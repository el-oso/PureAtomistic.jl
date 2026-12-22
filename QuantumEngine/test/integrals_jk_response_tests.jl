# The linear-response forms of `Integrals`: `jk_response!` on a stack of densities against `jk!` on
# each density, on the integral-direct engine and the packed store; its antisymmetric exchange
# against the explicit four-index sum; `ri_exchange_density!` against `ri_exchange!` and its
# formula; generic indexing; threads; errors.

@testmodule JKResponseRef begin
    using Random: MersenneTwister

    export random_stack, max_rel

    """`nd` symmetric (`sym`) or antisymmetric `n × n` slices with entries in [−1, 1)."""
    function random_stack(seed, n, nd; sym = true)
        rng = MersenneTwister(seed)
        D = zeros(n, n, nd)
        for k in 1:nd
            A = 2 .* rand(rng, n, n) .- 1
            D[:, :, k] .= sym ? (A .+ A') ./ 2 : (A .- A') ./ 2
        end
        return D
    end

    """`max |X − R| / max |R|`."""
    max_rel(X, R) = maximum(abs, X .- R) / maximum(abs, R)
end

# Each slice is `jk!` of its density up to summation order. Measured: at most 13.7 eps of the largest
# entry of a slice (water/6-31G); the density screen of the stack keeps every quartet `jk!` keeps here.
@testitem "jk response: equals jk" setup = [Fixtures, JKResponseRef] begin
    using QuantumEngine.Integrals: MDEngine, JKWorkspace, PackedERI, jk!, JKResponseWorkspace, jk_response!
    mol = Fixtures.water()
    worst = Ref(0.0)
    for basis in ("sto-3g", "6-31g")
        bs = build_basis(mol, basis)
        n = bs.nao
        nd = 7
        D = random_stack(5, n, nd)
        eng = MDEngine(bs)
        store = PackedERI(eng; memory_limit_bytes = 10^7)
        jws = JKWorkspace(eng)
        for src in (eng, store)
            ws = JKResponseWorkspace(src, n; nmax = 8)
            J, K = zeros(n, n, nd), zeros(n, n, nd)
            @test jk_response!(J, K, ws, src, D) === (J, K)
            Jr, Kr = zeros(n, n), zeros(n, n)
            for k in 1:nd
                src === eng ? jk!((Jr,), (Kr,), jws, eng, (D[:, :, k],)) : jk!((Jr,), (Kr,), store, (D[:, :, k],))
                worst[] = max(worst[], max_rel(J[:, :, k], Jr), max_rel(K[:, :, k], Kr))
                @test max_rel(J[:, :, k], Jr) <= 16eps()
                @test max_rel(K[:, :, k], Kr) <= 16eps()
            end
            # Without K, K is neither read nor written and J is unchanged.
            J2, K2 = zeros(n, n, nd), fill(NaN, n, n, nd)
            jk_response!(J2, K2, ws, src, D; want_K = false)
            @test all(isapprox.(J2, J; rtol = 8eps()))
            @test all(isnan, K2)
            # Fewer densities than nmax, and the upper triangle of each slice is not read.
            Du = copy(D[:, :, 1:3])
            for k in 1:3, j in 1:n, i in 1:(j - 1)
                Du[i, j, k] = NaN
            end
            J3, K3 = zeros(n, n, 3), zeros(n, n, 3)
            jk_response!(J3, K3, ws, src, Du)
            @test all(isapprox.(J3, J[:, :, 1:3]; rtol = 8eps()))
            @test all(isapprox.(K3, K[:, :, 1:3]; rtol = 8eps()))
        end
    end
    println("jk response: equals jk, worst relative difference ", worst[] / eps(), " eps")
    @test worst[] > 0
end

# The antisymmetric exchange against the explicit sum `K_μλ = Σ_νσ (μν|λσ) P_νσ`, within the class (b)
# bound of `jk_tests.jl`; J is zero.
@testitem "jk response: antisymmetric exchange" setup = [Fixtures, JKRef, JKResponseRef] begin
    using QuantumEngine.Integrals: MDEngine, PackedERI, JKResponseWorkspace, jk_response!
    bs = build_basis(Fixtures.water(), "sto-3g")
    n = bs.nao
    D = random_stack(9, n, 3; sym = false)
    G, Nq = eri_tensor(MDEngine(bs; thresholds = OFF))
    eng = MDEngine(bs)
    for src in (eng, PackedERI(eng; memory_limit_bytes = 10^7))
        ws = JKResponseWorkspace(src, n; nmax = 3)
        J, K = fill(NaN, n, n, 3), zeros(n, n, 3)
        jk_response!(J, K, ws, src, D; antisymmetric = true)
        @test all(iszero, J)
        for k in 1:3
            P = D[:, :, k]
            _, Kx = explicit_jk(G, P)
            _, bK = rounding_bounds(G, Nq, P)
            @test all(abs.(K[:, :, k] .- Kx) .<= bK)
            @test all(isapprox.(K[:, :, k], -transpose(K[:, :, k]); rtol = 8eps()))
            @test maximum(abs, Kx) > 0.1
        end
        # Only the antisymmetric part of a slice is read.
        Dn = D .+ random_stack(10, n, 3)
        K2 = zeros(n, n, 3)
        jk_response!(J, K2, ws, src, Dn; antisymmetric = true)
        @test maximum(abs, K2 .- K) <= 16eps() * maximum(abs, K)
    end
end

# A symmetric call after an antisymmetric one on the same workspace equals (`==`) the call on a new
# workspace, and `antisymmetric = false` is the default.
@testitem "jk response: symmetric unchanged" setup = [Fixtures, JKResponseRef] begin
    using QuantumEngine.Integrals: MDEngine, PackedERI, JKResponseWorkspace, jk_response!
    bs = build_basis(Fixtures.water(), "sto-3g")
    n = bs.nao
    D, A = random_stack(12, n, 3), random_stack(13, n, 3; sym = false)
    eng = MDEngine(bs)
    for src in (eng, PackedERI(eng; memory_limit_bytes = 10^7))
        J, K, J1, K1 = (zeros(n, n, 3) for _ in 1:4)
        jk_response!(J, K, JKResponseWorkspace(src, n; nmax = 3), src, D)
        ws = JKResponseWorkspace(src, n; nmax = 3)
        jk_response!(J1, K1, ws, src, A; antisymmetric = true)
        jk_response!(J1, K1, ws, src, D; antisymmetric = false)
        @test J1 == J
        @test K1 == K
    end
end

# `ri_exchange_density!` of `C Cᵀ` equals `ri_exchange!` of `C`, and of a general square density it is
# `Σ_P B^P D B^P` from the three-center tensor, each within the class (b) bound of `ri_tests.jl`
# (`8 eps · naux · cond_kept · Σ|terms|`; two such bounds between two computed results). Forming
# `B^P` first sums terms far larger than the result, and the metric of def2-universal-jkfit on water
# has condition 4.6e11: measured, the two differ from `ri_exchange!` and from the explicit sum by
# 1.0e3 to 1.8e3 (by machine) and 1.6e3 eps relative to the largest entry. With STO-3G as the auxiliary set (condition 188)
# the difference from `ri_exchange!` is 2.2 eps, held to 16 eps.
@testitem "ri exchange density: equals ri_exchange" setup = [Fixtures, RIRef, JKResponseRef] begin
    using QuantumEngine.Integrals: RIContext, ri_exchange!, ri_exchange_density!, RI_INVSQRT_CUTOFF
    using Random: MersenneTwister
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    aux = build_basis(mol, "def2-universal-jkfit")
    ctx = RIContext(bs, aux)
    n = bs.nao
    C = 2 .* rand(MersenneTwister(4), n, 5) .- 1
    D = zeros(n, n, 2)
    D[:, :, 1] .= C * C'
    D[:, :, 2] .= 2 .* rand(MersenneTwister(6), n, n) .- 1
    K = zeros(n, n, 2)
    @test ri_exchange_density!(K, ctx, D) === K
    Kc = zeros(n, n)
    ri_exchange!(Kc, ctx, C)
    G3 = three_center_tensor(ctx)
    W = Float64.(ctx.Vinvhalf)
    c = cond_kept(ctx, RI_INVSQRT_CUTOFF)
    _, Ka = explicit_K(G3, W, C)
    b = bound_K(Ka, aux.nao, Float64, c)
    @test all(abs.(K[:, :, 1] .- Kc) .<= 2 .* b)
    Kx, Kxa = zeros(n, n), zeros(n, n)
    for P in axes(W, 2)
        B = sum(G3[:, :, A] .* W[A, P] for A in axes(W, 1))
        Ba = sum(abs.(G3[:, :, A]) .* abs(W[A, P]) for A in axes(W, 1))
        Kx .+= B * D[:, :, 2] * B
        Kxa .+= Ba * abs.(D[:, :, 2]) * Ba
    end
    @test all(abs.(K[:, :, 2] .- Kx) .<= 2 .* bound_K(Kxa, aux.nao, Float64, c))
    @test maximum(abs, K[:, :, 2] .- transpose(K[:, :, 2])) > 0.1
    rel(A, B) = maximum(abs, A .- B) / (eps() * maximum(abs, B))
    println(
        "ri exchange density: def2-universal-jkfit, metric condition ", c, ", against ri_exchange! ",
        rel(K[:, :, 1], Kc), " eps, against the explicit sum ", rel(K[:, :, 2], Kx), " eps",
    )
    # The antisymmetric part of a density gives the antisymmetric part of its exchange matrix, which
    # is the exchange of antisymmetric densities on the fitted paths.
    Dt = (D[:, :, 2:2] .- permutedims(D[:, :, 2:2], (2, 1, 3))) ./ 2
    Kt = zeros(n, n, 1)
    ri_exchange_density!(Kt, ctx, Dt)
    @test all(abs.(Kt[:, :, 1] .- (Kx .- Kx') ./ 2) .<= 2 .* bound_K((Kxa .+ Kxa') ./ 2, aux.nao, Float64, c))
    # With the orbital set STO-3G as the auxiliary set the metric is well conditioned, and the two
    # agree within 16 eps of the largest entry.
    ctx3 = RIContext(bs, build_basis(mol, "sto-3g"))
    K3, Kc3 = zeros(n, n, 1), zeros(n, n)
    ri_exchange_density!(K3, ctx3, D[:, :, 1:1])
    ri_exchange!(Kc3, ctx3, C)
    c3, w3 = cond_kept(ctx3, RI_INVSQRT_CUTOFF), rel(K3[:, :, 1], Kc3)
    println("ri exchange density: sto-3g, metric condition ", c3, ", against ri_exchange! ", w3, " eps")
    @test w3 <= 16
end

# `OffsetArray` and `view` stacks give the `Array` results to 8 eps, written through their own axes.
@testitem "jk response: generic" setup = [Fixtures, JKResponseRef] begin
    using QuantumEngine.Integrals: MDEngine, PackedERI, JKResponseWorkspace, jk_response!
    using OffsetArrays: OffsetArray
    bs = build_basis(Fixtures.water(), "sto-3g")
    n = bs.nao
    D = random_stack(3, n, 4)
    eng = MDEngine(bs)
    for src in (eng, PackedERI(eng; memory_limit_bytes = 10^7)), anti in (false, true)
        ws = JKResponseWorkspace(src, n; nmax = 4)
        J, K = zeros(n, n, 4), zeros(n, n, 4)
        jk_response!(J, K, ws, src, D; antisymmetric = anti)
        ax = (-2:(n - 3), 5:(n + 4), 0:3)
        Jo, Ko = OffsetArray(zeros(n, n, 4), ax...), OffsetArray(zeros(n, n, 4), ax...)
        jk_response!(Jo, Ko, ws, src, OffsetArray(copy(D), ax...); antisymmetric = anti)
        @test all(isapprox.(parent(Jo), J; rtol = 8eps()))
        @test all(isapprox.(parent(Ko), K; rtol = 8eps()))
        big = zeros(n + 2, n + 2, 6)
        big[2:(n + 1), 2:(n + 1), 2:5] .= D
        Jb, Kb = zeros(n + 2, n + 2, 6), zeros(n + 2, n + 2, 6)
        vw(A) = view(A, 2:(n + 1), 2:(n + 1), 2:5)
        jk_response!(vw(Jb), vw(Kb), ws, src, vw(big); antisymmetric = anti)
        @test all(isapprox.(Jb[2:(n + 1), 2:(n + 1), 2:5], J; rtol = 8eps()))
        @test all(isapprox.(Kb[2:(n + 1), 2:(n + 1), 2:5], K; rtol = 8eps()))
        @test iszero(Jb[1, :, :]) && iszero(Kb[:, :, 6])
    end
end

@testitem "jk response: errors" setup = [Fixtures] begin
    using QuantumEngine.Integrals: MDEngine, PackedERI, JKResponseWorkspace, jk_response!, RIContext, ri_exchange_density!
    using OffsetArrays: OffsetArray
    mol = Fixtures.water()
    bs = build_basis(mol, "sto-3g")
    n = bs.nao
    eng = MDEngine(bs)
    @test_throws "integrals: nao = 6, the basis has 7 functions" JKResponseWorkspace(eng, 6; nmax = 2)
    @test_throws "integrals: nmax must be ≥ 1, got 0" JKResponseWorkspace(eng, n; nmax = 0)
    @test_throws "integrals: nworkers must be ≥ 1, got 0" JKResponseWorkspace(eng, n; nmax = 2, nworkers = 0)
    @test_throws "above the" JKResponseWorkspace(eng, n; nmax = 2, nworkers = 10^6)
    ws = JKResponseWorkspace(eng, n; nmax = 2)
    D = zeros(n, n, 2)
    J, K = zeros(n, n, 2), zeros(n, n, 2)
    @test_throws "integrals: the JKResponseWorkspace belongs to another integral source" jk_response!(J, K, ws, MDEngine(bs), D)
    @test_throws "integrals: 3 densities, above nmax = 2 of the JKResponseWorkspace" jk_response!(zeros(n, n, 3), zeros(n, n, 3), ws, eng, zeros(n, n, 3))
    @test_throws "integrals: D is 6×7×2, the basis has 7 functions" jk_response!(J, K, ws, eng, zeros(n - 1, n, 2))
    @test_throws "integrals: J has axes" jk_response!(zeros(n, n, 1), K, ws, eng, D)
    @test_throws "integrals: K has axes" jk_response!(J, OffsetArray(K, 0:(n - 1), 1:n, 1:2), ws, eng, D)
    @test jk_response!(J, zeros(1, 1, 1), ws, eng, D; want_K = false)[1] === J
    @test_throws "integrals: nao = 8" JKResponseWorkspace(PackedERI(eng; memory_limit_bytes = 10^6), 8; nmax = 1)
    ctx = RIContext(bs, build_basis(mol, "def2-universal-jkfit"))
    @test_throws "integrals: D is 7×6×2" ri_exchange_density!(zeros(n, 6, 2), ctx, zeros(n, 6, 2))
    @test_throws "integrals: K is (7, 7, 1), D is (7, 7, 2)" ri_exchange_density!(zeros(n, n, 1), ctx, D)
    @test_throws ArgumentError ri_exchange_density!(OffsetArray(K, 0:(n - 1), 1:n, 1:2), ctx, D)
    direct = RIContext(bs, build_basis(mol, "def2-universal-jkfit"); memory_limit_bytes = 0)
    @test_throws "integrals: ri_exchange_density! needs an in-core RIContext" ri_exchange_density!(K, direct, D)
end

# Four workers on a child process with four default threads: close to the serial result, within 8 eps
# across calls, and no allocation.
@testitem "jk response: two workers" setup = [Fixtures, JKResponseRef] begin
    using QuantumEngine.Integrals: MDEngine, PackedERI, JKResponseWorkspace, jk_response!
    bs = build_basis(Fixtures.water(), "sto-3g")
    n = bs.nao
    D = random_stack(2, n, 3)
    eng = MDEngine(bs)
    w = Threads.nthreads() >= 2 ? 2 : 1
    for src in (eng, PackedERI(eng; memory_limit_bytes = 10^6))
        ws1, ws = JKResponseWorkspace(src, n; nmax = 3), JKResponseWorkspace(src, n; nmax = 3, nworkers = w)
        # A packed store serves one and two densities by another loop than three.
        for nd in 1:3
            J1, K1, J2, K2 = (zeros(n, n, nd) for _ in 1:4)
            jk_response!(J1, K1, ws1, src, D[:, :, 1:nd])
            jk_response!(J2, K2, ws, src, D[:, :, 1:nd])
            @test isapprox(J2, J1; rtol = 0, atol = 16eps() * maximum(abs, J1))
            @test isapprox(K2, K1; rtol = 0, atol = 16eps() * maximum(abs, K1))
        end
        close(ws1)
        close(ws)
    end
end

@testitem "jk response: threads equal serial" tags = [:checks] begin
    code = """
    using QuantumEngine, QuantumEngine.Integrals
    using Random: MersenneTwister
    mol = Molecule([Atom("O", [0.0, 0.0, 0.2]), Atom("H", [0.0, 1.43, -0.9]), Atom("H", [0.0, -1.43, -0.9])])
    bs = build_basis(mol, "6-31g")
    n = bs.nao
    D = 2 .* rand(MersenneTwister(1), n, n, 5) .- 1
    eng = MDEngine(bs)
    ok = Ref(true)
    # A function, so that @allocated measures the call and not the dispatch on untyped globals.
    alloc(J, K, ws, src, D, anti) = @allocated jk_response!(J, K, ws, src, D; antisymmetric = anti)
    for src in (eng, PackedERI(eng; memory_limit_bytes = 10^7)), anti in (false, true)
        J1, K1 = zeros(n, n, 5), zeros(n, n, 5)
        jk_response!(J1, K1, JKResponseWorkspace(src, n; nmax = 5), src, D; antisymmetric = anti)
        ws = JKResponseWorkspace(src, n; nmax = 5, nworkers = 4)
        J4, K4, J5, K5 = (zeros(n, n, 5) for _ in 1:4)
        jk_response!(J4, K4, ws, src, D; antisymmetric = anti)
        jk_response!(J5, K5, ws, src, D; antisymmetric = anti)
        ok[] &= all(isapprox.(J4, J5; rtol = 8eps())) && all(isapprox.(K4, K5; rtol = 8eps()))
        ok[] &= maximum(abs, J4 .- J1) <= 16eps() * maximum(abs, J1; init = 1.0)
        ok[] &= maximum(abs, K4 .- K1) <= 16eps() * maximum(abs, K1)
        alloc(J5, K5, ws, src, D, anti)
        ok[] &= iszero(alloc(J5, K5, ws, src, D, anti))
        close(ws)
    end
    println(ok[] ? "THREADS OK" : "THREADS FAIL")
    """
    cmd = `$(Base.julia_cmd()) --startup-file=no --threads=4 --project=$(Base.active_project()) -e $code`
    out = withenv(() -> read(cmd, String), "JULIA_LOAD_PATH" => join(LOAD_PATH, Sys.iswindows() ? ";" : ":"))
    occursin("THREADS OK", out) || print(out)
    @test occursin("THREADS OK", out)
end
