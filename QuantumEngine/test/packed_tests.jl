# The in-core packed ERI store `PackedERI` and its `jk!`: against the integral-direct `jk!` with
# the same Schwarz and integral screens, the lower-triangle contract, two densities, generic
# indexing, the memory limit, size errors and allocation.

# Class (b): the store and the direct path sum the same integrals in different orders, so each
# entry of their difference is within `8 eps · N_q · Σ|terms|` (spec), N_q and the sums from the
# test's tensor over every ordered shell quartet.
@testitem "packed: matches direct J/K" setup = [Fixtures, JKRef] begin
    using QuantumEngine.Integrals: MDEngine, JKWorkspace, IntegralThresholds, PackedERI, jk!
    using Random: MersenneTwister
    bs = build_basis(Fixtures.water(), "6-31g")
    @test bs.nao == 13
    P = symmetric_random(MersenneTwister(21), bs.nao)
    G, Nq = eri_tensor(MDEngine(bs))
    bJ, bK = rounding_bounds(G, Nq, P)
    # The default screens, and loose screens: Schwarz 1e-2 drops 44 of the 1035 unique quartets.
    for th in (IntegralThresholds{Float64}(), IntegralThresholds{Float64}(schwarz = 1.0e-2, primitive = 1.0e-5))
        store = PackedERI(MDEngine(bs; thresholds = th); memory_limit_bytes = 10^6)
        direct = MDEngine(bs; thresholds = IntegralThresholds{Float64}(th.schwarz, 0.0, th.primitive, th.prefactor, th.exponent_cut))
        ws = JKWorkspace(direct)
        J, K, Jd, Kd = (zeros(13, 13) for _ in 1:4)
        @test jk!((J,), (K,), store, (P,)) === nothing
        jk!((Jd,), (Kd,), ws, direct, (P,))
        @test ws.ndensity == 0
        @test all(abs.(J .- Jd) .<= bJ)
        @test all(abs.(K .- Kd) .<= bK)
        @test maximum(abs, J) > 0.1 && maximum(abs, K) > 0.1
        th.schwarz > 1.0e-6 && @test ws.nschwarz > 0
        # Without K, K is neither read nor written.
        J2 = fill(NaN, 13, 13)
        K2 = fill(7.0, 13, 13)
        @test jk!((J2,), (K2,), store, (P,); want_K = false) === nothing
        @test J2 == J
        @test K2 == fill(7.0, 13, 13)
    end
    # The loose screens drop part of the store's entries.
    full = PackedERI(MDEngine(bs); memory_limit_bytes = 10^6)
    loose = PackedERI(MDEngine(bs; thresholds = IntegralThresholds{Float64}(schwarz = 1.0e-2, primitive = 1.0e-5)); memory_limit_bytes = 10^6)
    @test count(!iszero, loose.eri) < count(!iszero, full.eri)
end

@testitem "packed: lower triangle only" setup = [Fixtures, JKRef] begin
    using QuantumEngine.Integrals: MDEngine, PackedERI, jk!
    using Random: MersenneTwister
    bs = build_basis(Fixtures.water(), "6-31g")
    store = PackedERI(MDEngine(bs); memory_limit_bytes = 10^6)
    P = symmetric_random(MersenneTwister(22), bs.nao)
    J, K = zeros(13, 13), zeros(13, 13)
    jk!((J,), (K,), store, (P,))
    P2 = copy(P)
    P2[1, 2] = 100.0
    J2, K2 = zeros(13, 13), zeros(13, 13)
    jk!((J2,), (K2,), store, (P2,))
    @test J2 == J && K2 == K
end

# `==`: the two-density call accumulates each density in the order of the one-density call, and
# the store has no density screen.
@testitem "packed: two densities" setup = [Fixtures, JKRef] begin
    using QuantumEngine.Integrals: MDEngine, PackedERI, jk!
    using Random: MersenneTwister
    bs = build_basis(Fixtures.water(), "6-31g")
    store = PackedERI(MDEngine(bs); memory_limit_bytes = 10^6)
    rng = MersenneTwister(23)
    Pa = symmetric_random(rng, bs.nao)
    Pb = symmetric_random(rng, bs.nao)
    Ja, Jb, Ka, Kb, Ja1, Jb1, Ka1, Kb1 = (zeros(13, 13) for _ in 1:8)
    @test jk!((Ja, Jb), (Ka, Kb), store, (Pa, Pb)) === nothing
    jk!((Ja1,), (Ka1,), store, (Pa,))
    jk!((Jb1,), (Kb1,), store, (Pb,))
    @test Ja == Ja1 && Ka == Ka1
    @test Jb == Jb1 && Kb == Kb1
    @test Ja != Jb
end

# `OffsetArray` and `view` densities and outputs give `==` the `Array` results, written through
# the outputs' own axes.
@testitem "packed: generic indexing" setup = [Fixtures, JKRef] begin
    using QuantumEngine.Integrals: MDEngine, PackedERI, jk!
    using OffsetArrays: OffsetArray
    using Random: MersenneTwister
    bs = build_basis(Fixtures.water(), "6-31g")
    store = PackedERI(MDEngine(bs); memory_limit_bytes = 10^6)
    rng = MersenneTwister(24)
    Pa = symmetric_random(rng, bs.nao)
    Pb = symmetric_random(rng, bs.nao)
    n = bs.nao
    Ja, Jb, Ka, Kb, J_ref, K_ref = (zeros(n, n) for _ in 1:6)
    jk!((Ja, Jb), (Ka, Kb), store, (Pa, Pb))
    jk!((J_ref,), (K_ref,), store, (Pa,))
    off(M, i, j) = OffsetArray(copy(M), i:(i + n - 1), j:(j + n - 1))
    Oa, Ob = off(Pa, -3, 5), off(Pb, 0, 2)
    OJ, OK = off(zeros(n, n), 2, -1), off(zeros(n, n), -6, 4)
    OJ2, OK2 = off(zeros(n, n), 7, 7), off(zeros(n, n), 0, 0)
    jk!((OJ,), (OK,), store, (Oa,))
    @test axes(OJ) == (2:(n + 1), -1:(n - 2)) && axes(OK) == (-6:(n - 7), 4:(n + 3))
    @test parent(OJ) == J_ref && parent(OK) == K_ref
    jk!((OJ, OJ2), (OK, OK2), store, (Oa, Ob))
    @test parent(OJ) == Ja && parent(OJ2) == Jb && parent(OK) == Ka && parent(OK2) == Kb
    # Views into larger arrays: the entries outside the view stay untouched.
    big(M) = (B = fill(NaN, n + 3, n + 2); B[3:(n + 2), 2:(n + 1)] = M; B)
    Va, Vb = view(big(Pa), 3:(n + 2), 2:(n + 1)), view(big(Pb), 3:(n + 2), 2:(n + 1))
    BJ, BK, BJ2, BK2 = (fill(NaN, n + 2, n + 1) for _ in 1:4)
    VJ, VK, VJ2, VK2 = (view(B, 2:(n + 1), 1:n) for B in (BJ, BK, BJ2, BK2))
    jk!((VJ,), (VK,), store, (Va,))
    @test VJ == J_ref && VK == K_ref
    @test all(isnan, BJ[1, :]) && all(isnan, BJ[:, n + 1]) && all(isnan, BK[n + 2, :])
    jk!((VJ, VJ2), (VK, VK2), store, (Va, Vb))
    @test VJ == Ja && VJ2 == Jb && VK == Ka && VK2 == Kb
end

# Water/6-31G: 13 functions, 91 function pairs, 91 · 92 / 2 = 4186 packed entries.
@testitem "packed: memory limit" setup = [Fixtures] begin
    using QuantumEngine.Integrals: MDEngine, PackedERI
    for (T, bytes) in ((Float64, 33488), (Float32, 16744))
        eng = MDEngine(build_basis(Fixtures.water(), "6-31g", T))
        @test_throws ArgumentError PackedERI(eng; memory_limit_bytes = 1000)
        @test_throws "integrals: PackedERI needs $(bytes) bytes, above memory_limit_bytes = 1000" PackedERI(
            eng; memory_limit_bytes = 1000
        )
        @test_throws "integrals: PackedERI needs $(bytes) bytes, above memory_limit_bytes = $(bytes - 1)" PackedERI(
            eng; memory_limit_bytes = bytes - 1
        )
        store = PackedERI(eng; memory_limit_bytes = bytes)
        @test store isa PackedERI{T}
        @test length(store.eri) == 4186
        @test store.nao == 13
    end
end

@testitem "packed: size mismatch" setup = [Fixtures] begin
    using QuantumEngine.Integrals: MDEngine, PackedERI, jk!
    bs = build_basis(Fixtures.water(), "6-31g")
    store = PackedERI(MDEngine(bs); memory_limit_bytes = 10^6)
    P = zeros(13, 13)
    M = zeros(13, 13)
    S = zeros(12, 12)
    @test_throws DimensionMismatch jk!((M,), (M,), store, (S,))
    @test_throws "integrals: density 1 is 12×12, the basis has 13 functions" jk!((M,), (M,), store, (S,))
    @test_throws "integrals: density 2 is 12×12, the basis has 13 functions" jk!((M, M), (M, M), store, (P, S))
    @test_throws "integrals: density 1 is 13×12, the basis has 13 functions" jk!((M,), (M,), store, (zeros(13, 12),))
    @test_throws "integrals: J 1 is 12×12, the basis has 13 functions" jk!((S,), (M,), store, (P,))
    @test_throws "integrals: K 1 is 12×12, the basis has 13 functions" jk!((M,), (S,), store, (P,))
    @test_throws "integrals: K 2 is 12×12, the basis has 13 functions" jk!((M, M), (M, S), store, (P, P))
    # With want_K = false, K is not read and its size is not checked.
    @test jk!((M,), (S,), store, (P,); want_K = false) === nothing
    # The matrices of another basis set.
    bsd = build_basis(Fixtures.water(), "6-31g*")
    n = bsd.nao
    @test n != 13
    Md = zeros(n, n)
    @test_throws "integrals: density 1 is $(n)×$(n), the basis has 13 functions" jk!((Md,), (Md,), store, (Md,))
    stored = PackedERI(MDEngine(bsd); memory_limit_bytes = 10^6)
    @test_throws "integrals: density 1 is 13×13, the basis has $(n) functions" jk!((M,), (M,), stored, (P,))
    # The number of densities, and tuples of unequal lengths.
    @test_throws "integrals: jk! takes one or two densities, got 3" jk!((M, M, M), (M, M, M), store, (P, P, P))
    @test_throws MethodError jk!((M,), (M,), store, (P, P))
end

@testitem "packed: allocation-free" tags = [:checks] setup = [Fixtures, JKRef] begin
    using QuantumEngine.Integrals: MDEngine, PackedERI, jk!
    using StrictModeTest
    using Random: MersenneTwister
    for T in (Float64, Float32)
        bs = build_basis(Fixtures.water(), "6-31g", T)
        store = PackedERI(MDEngine(bs); memory_limit_bytes = 10^6)
        rng = MersenneTwister(25)
        Pa = T.(symmetric_random(rng, bs.nao))
        Pb = T.(symmetric_random(rng, bs.nao))
        Ja, Jb, Ka, Kb = (zeros(T, 13, 13) for _ in 1:4)
        # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
        @test (@test_noalloc jk!((Ja,), (Ka,), store, (Pa,))) === nothing
        @test (@test_noalloc jk!((Ja, Jb), (Ka, Kb), store, (Pa, Pb))) === nothing
        @test all(isfinite, Ja) && all(isfinite, Ka)
    end
end

# A workspace of one worker is the serial call on its store, with no pool and no accumulators.
@testitem "packed: one-worker workspace" tags = [:checks] setup = [Fixtures, JKRef] begin
    using QuantumEngine.Integrals: MDEngine, PackedERI, PackedJKWorkspace, jk!, park!, unpark!
    using StrictModeTest
    using Random: MersenneTwister
    for T in (Float64, Float32)
        bs = build_basis(Fixtures.water(), "6-31g", T)
        store = PackedERI(MDEngine(bs); memory_limit_bytes = 10^6)
        ws = PackedJKWorkspace(store)
        @test ws.nworkers == 1 && isnothing(ws.workers) && isempty(ws.accJ)
        rng = MersenneTwister(26)
        Pa = T.(symmetric_random(rng, bs.nao))
        Pb = T.(symmetric_random(rng, bs.nao))
        J, K, Jb, Kb, J0, K0, Jb0, Kb0 = (zeros(T, 13, 13) for _ in 1:8)
        jk!((J0, Jb0), (K0, Kb0), store, (Pa, Pb))
        @test isnothing(@test_noalloc jk!((J,), (K,), ws, (Pa,)))
        @test isnothing(@test_noalloc jk!((J, Jb), (K, Kb), ws, (Pa, Pb)))
        @test J == J0 && K == K0 && Jb == Jb0 && Kb == Kb0
        @test isnothing(close(ws)) && isnothing(park!(ws)) && isnothing(unpark!(ws))
    end
    store = PackedERI(MDEngine(build_basis(Fixtures.water(), "6-31g")); memory_limit_bytes = 10^6)
    @test_throws "integrals: nworkers must be ≥ 1, got 0" PackedJKWorkspace(store; nworkers = 0)
end
