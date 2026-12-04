# The integral-direct Coulomb and exchange matrices of `Integrals`: `jk!`, `coulomb!` and
# `exchange!` against explicit four-index sums, their screens and screen counts, two densities,
# `want_K = false`, the lower-triangle contract, generic indexing, errors, allocation, and the
# `AbstractIntegralEngine` contract.

# Explicit sums, rounding bounds and screen enumerations on water/6-31G.
@testmodule JKRef begin
    using QuantumEngine
    using QuantumEngine.Basis: ncart, ao_range
    using QuantumEngine.Integrals: IntegralThresholds, eri_shell_quartet!, schwarz_bounds

    export OFF, eri_tensor, explicit_jk, rounding_bounds, symmetric_random, block_max, screen_enum
    export o_aos, h_aos

    """Every screen of `jk!` off; the exponent and prefactor cuts keep their defaults."""
    const OFF = IntegralThresholds{Float64}(schwarz = 0.0, density = 0.0, primitive = 0.0)

    """
        eri_tensor(eng) -> (G, Nq)

    `G[μ, ν, λ, σ] = (μν|λσ)` from `eri_shell_quartet!` over every ordered shell quartet, and `Nq`,
    the number of ordered shell quartets with a nonzero integral.
    """
    function eri_tensor(eng)
        sh = eng.basis.shells
        n = eng.basis.nao
        ws = eng.workspaces[1]
        G = zeros(n, n, n, n)
        Nq = 0
        for a in eachindex(sh), b in eachindex(sh), c in eachindex(sh), d in eachindex(sh)
            buf = zeros(ncart(sh[a].l), ncart(sh[b].l), ncart(sh[c].l), ncart(sh[d].l))
            eri_shell_quartet!(buf, ws, eng, a, b, c, d)
            any(!iszero, buf) && (Nq += 1)
            G[ao_range(sh[a]), ao_range(sh[b]), ao_range(sh[c]), ao_range(sh[d])] = buf
        end
        return G, Nq
    end

    """
        explicit_jk(G, P) -> (J, K)

    `J_μν = Σ_λσ (μν|λσ) P_λσ` and `K_μλ = Σ_νσ (μν|λσ) P_νσ` for a symmetric `P`.
    """
    function explicit_jk(G, P)
        n = size(P, 1)
        J = zeros(n, n)
        K = zeros(n, n)
        for σ in 1:n, λ in 1:n, ν in 1:n, μ in 1:n
            J[μ, ν] += G[μ, ν, λ, σ] * P[λ, σ]
            K[μ, λ] += G[μ, ν, λ, σ] * P[ν, σ]
        end
        return J, K
    end

    """
        rounding_bounds(G, Nq, P) -> (bJ, bK)

    The class (b) bounds of the spec per entry: `8 eps · Nq · Σ_λσ |(μν|λσ) P_λσ|` for J and
    `8 eps · Nq · Σ_νσ |(μν|λσ) P_νσ|` for K.
    """
    function rounding_bounds(G, Nq, P)
        n = size(P, 1)
        SJ = zeros(n, n)
        SK = zeros(n, n)
        for σ in 1:n, λ in 1:n, ν in 1:n, μ in 1:n
            SJ[μ, ν] += abs(G[μ, ν, λ, σ] * P[λ, σ])
            SK[μ, λ] += abs(G[μ, ν, λ, σ] * P[ν, σ])
        end
        c = 8 * eps(Float64) * Nq
        return c .* SJ, c .* SK
    end

    """A symmetric `n × n` matrix with entries uniform in [−1, 1), exactly symmetric."""
    function symmetric_random(rng, n)
        A = 2 .* rand(rng, n, n) .- 1
        return (A .+ A') ./ 2
    end

    o_aos(bs) = findall(μ -> any(s -> s.atom == 1 && μ in ao_range(s), bs.shells), 1:bs.nao)
    h_aos(bs) = setdiff(1:bs.nao, o_aos(bs))

    """
        block_max(bs, Ps...) -> Matrix

    The screen's shell-pair density maxima: for each shell pair, the sum over the densities of
    the largest `|P_μν|` of the pair's block, read from the lower triangle.
    """
    function block_max(bs, Ps...)
        sh = bs.shells
        m = zeros(length(sh), length(sh))
        for a in eachindex(sh), b in eachindex(sh)
            for P in Ps
                m[a, b] += maximum(abs(P[max(μ, ν), min(μ, ν)]) for μ in ao_range(sh[a]), ν in ao_range(sh[b]))
            end
        end
        return m
    end

    const BLOCKS = Dict(
        :jk => (a, b, c, d) -> ((a, b), (c, d), (a, c), (a, d), (b, c), (b, d)),
        :j => (a, b, c, d) -> ((a, b), (c, d)),
        :k => (a, b, c, d) -> ((a, c), (a, d), (b, c), (b, d)),
    )

    """
        screen_enum(eng, pm, rule) -> (nschwarz, ndensity, dropped, bound)

    The unique quartets of the loop of `jk!` (`a` ascending, `b ≤ a`, `c ≤ a`,
    `d ≤ (c == a ? b : c)`) dropped by the Schwarz screen `Q_ab Q_cd < schwarz` and, of the
    rest, by the density screen `Q_ab Q_cd P_max < density`, `P_max` the largest of `pm` over
    the blocks of `rule` (`:jk` six, `:j` `{ab, cd}`, `:k` `{ac, ad, bc, bd}`); the set of the
    dropped quartets; and the sum of `Q_ab Q_cd P_max` over them.
    """
    function screen_enum(eng, pm, rule)
        Q = schwarz_bounds(eng)
        th = eng.thresholds
        blocks = BLOCKS[rule]
        ns = nd = 0
        dropped = Set{NTuple{4, Int}}()
        bound = 0.0
        n = length(eng.basis.shells)
        for a in 1:n, b in 1:a, c in 1:a, d in 1:(c == a ? b : c)
            q = Q[a, b] * Q[c, d]
            pmax = maximum(pm[x, y] for (x, y) in blocks(a, b, c, d))
            if q < th.schwarz
                ns += 1
            elseif q * pmax < th.density
                nd += 1
            else
                continue
            end
            push!(dropped, (a, b, c, d))
            bound += q * pmax
        end
        return ns, nd, dropped, bound
    end
end

# Class (b): `8 eps · N_q · Σ|terms|` per entry (spec), N_q and the sums from the test's tensor.
@testitem "jk: matches the explicit sum" setup = [Fixtures, JKRef] begin
    using QuantumEngine.Integrals: MDEngine, JKWorkspace, jk!
    using Random: MersenneTwister
    bs = build_basis(Fixtures.water(), "6-31g")
    @test bs.nao == 13
    eng = MDEngine(bs; thresholds = OFF)
    ws = JKWorkspace(eng)
    P = symmetric_random(MersenneTwister(11), bs.nao)
    G, Nq = eri_tensor(eng)
    Jx, Kx = explicit_jk(G, P)
    bJ, bK = rounding_bounds(G, Nq, P)
    J = zeros(13, 13)
    K = zeros(13, 13)
    @test jk!((J,), (K,), ws, eng, (P,)) === nothing
    @test (ws.nschwarz, ws.ndensity) == (0, 0)
    @test all(abs.(J .- Jx) .<= bJ)
    @test all(abs.(K .- Kx) .<= bK)
    @test maximum(abs, Kx) > 0.1 && maximum(abs, Jx) > 0.1
end

@testitem "jk: density screening bound" setup = [Fixtures, JKRef] begin
    using QuantumEngine.Integrals: MDEngine, JKWorkspace, jk!
    using Random: MersenneTwister
    bs = build_basis(Fixtures.water(), "6-31g")
    o, h = o_aos(bs), h_aos(bs)
    @test (length(o), length(h)) == (9, 4)
    # Nonzero only between the O and the H functions.
    R = symmetric_random(MersenneTwister(12), bs.nao)
    P = zeros(bs.nao, bs.nao)
    P[o, h] = R[o, h]
    P[h, o] = R[h, o]
    @test P == P'
    eng = MDEngine(bs)
    off = MDEngine(bs; thresholds = OFF)
    J, K, J0, K0 = (zeros(13, 13) for _ in 1:4)
    ws = JKWorkspace(eng)
    jk!((J,), (K,), ws, eng, (P,))
    jk!((J0,), (K0,), JKWorkspace(off), off, (P,))
    ns, nd, dropped, bound = screen_enum(eng, block_max(bs, P), :jk)
    @test (ws.nschwarz, ws.ndensity) == (ns, nd)
    @test ws.nschwarz + ws.ndensity == length(dropped)
    @test ws.ndensity > 0
    G, Nq = eri_tensor(off)
    bJ, bK = rounding_bounds(G, Nq, P)
    @test all(abs.(J .- J0) .<= bound .+ bJ)
    @test all(abs.(K .- K0) .<= bound .+ bK)
end

@testitem "jk: J-only and K-only screens" setup = [Fixtures, JKRef] begin
    using QuantumEngine.Integrals: MDEngine, JKWorkspace, jk!, coulomb!, exchange!
    using Random: MersenneTwister
    bs = build_basis(Fixtures.water(), "6-31g")
    o, h = o_aos(bs), h_aos(bs)
    rng = MersenneTwister(13)
    R = symmetric_random(rng, bs.nao)
    Poh = zeros(bs.nao, bs.nao)
    Poh[o, h] = R[o, h]
    Poh[h, o] = R[h, o]
    R = symmetric_random(rng, bs.nao)
    Pdiag = zeros(bs.nao, bs.nao)
    Pdiag[o, o] = R[o, o]
    Pdiag[h, h] = R[h, h]
    eng = MDEngine(bs)
    ws = JKWorkspace(eng)
    off = MDEngine(bs; thresholds = OFF)
    wsoff = JKWorkspace(off)
    G, Nq = eri_tensor(off)
    for (P, narrow) in ((Poh, :j), (Pdiag, :k))
        pm = block_max(bs, P)
        bJ, bK = rounding_bounds(G, Nq, P)
        Jjk, Kjk, Jc, Ke = (zeros(13, 13) for _ in 1:4)
        jk!((Jjk,), (Kjk,), ws, eng, (P,))
        njk = screen_enum(eng, pm, :jk)
        @test (ws.nschwarz, ws.ndensity) == njk[1:2]
        coulomb!(Jc, ws, eng, P)
        nj = screen_enum(eng, pm, :j)
        @test (ws.nschwarz, ws.ndensity) == nj[1:2]
        exchange!(Ke, ws, eng, P)
        nk = screen_enum(eng, pm, :k)
        @test (ws.nschwarz, ws.ndensity) == nk[1:2]
        @test nj[1] == nk[1] == njk[1]
        # The narrower screen drops quartets that `jk!` keeps.
        @test (narrow === :j ? nj : nk)[2] > njk[2]
        # Quartets the two screens treat differently, bounded with the narrower entry's P_max.
        for (rule, n, Δ, b) in ((:j, nj, Jc .- Jjk, bJ), (:k, nk, Ke .- Kjk, bK))
            differ = symdiff(n[3], njk[3])
            Q = eng.pairs.Q
            bound = sum(
                (Q[a, bb] * Q[c, d] * maximum(pm[x, y] for (x, y) in JKRef.BLOCKS[rule](a, bb, c, d)) for (a, bb, c, d) in differ);
                init = 0.0,
            )
            @test all(abs.(Δ) .<= bound .+ b)
        end
        # With the screens off, the three entries sum the same quartets.
        jk!((Jjk,), (Kjk,), wsoff, off, (P,))
        coulomb!(Jc, wsoff, off, P)
        exchange!(Ke, wsoff, off, P)
        @test all(abs.(Jc .- Jjk) .<= bJ)
        @test all(abs.(Ke .- Kjk) .<= bK)
    end
end

# `==`: the two-density call accumulates each density in the order of the one-density call. Its
# density screen uses the sum of the two block maxima, which keeps every quartet either
# one-density screen keeps, so the calls sum the same quartets when neither drops any.
@testitem "jk: two densities" setup = [Fixtures, JKRef] begin
    using QuantumEngine.Integrals: MDEngine, JKWorkspace, jk!
    using Random: MersenneTwister
    bs = build_basis(Fixtures.water(), "6-31g")
    eng = MDEngine(bs)
    ws = JKWorkspace(eng)
    rng = MersenneTwister(14)
    Pa = symmetric_random(rng, bs.nao)
    Pb = symmetric_random(rng, bs.nao)
    Ja, Jb, Ka, Kb, Ja1, Jb1, Ka1, Kb1 = (zeros(13, 13) for _ in 1:8)
    jk!((Ja, Jb), (Ka, Kb), ws, eng, (Pa, Pb))
    @test (ws.nschwarz, ws.ndensity) == screen_enum(eng, block_max(bs, Pa, Pb), :jk)[1:2]
    jk!((Ja1,), (Ka1,), ws, eng, (Pa,))
    @test ws.ndensity == 0
    jk!((Jb1,), (Kb1,), ws, eng, (Pb,))
    @test ws.ndensity == 0
    @test Ja == Ja1 && Ka == Ka1
    @test Jb == Jb1 && Kb == Kb1
end

@testitem "jk: want_K = false" setup = [Fixtures, JKRef] begin
    using QuantumEngine.Integrals: MDEngine, JKWorkspace, jk!
    using Random: MersenneTwister
    bs = build_basis(Fixtures.water(), "6-31g")
    eng = MDEngine(bs)
    ws = JKWorkspace(eng)
    P = symmetric_random(MersenneTwister(15), bs.nao)
    J, K = zeros(13, 13), zeros(13, 13)
    jk!((J,), (K,), ws, eng, (P,))
    J2 = fill(NaN, 13, 13)
    K2 = fill(7.0, 13, 13)
    @test jk!((J2,), (K2,), ws, eng, (P,); want_K = false) === nothing
    @test K2 == fill(7.0, 13, 13)
    @test J2 == J
end

@testitem "jk: lower triangle only" setup = [Fixtures, JKRef] begin
    using QuantumEngine.Integrals: MDEngine, JKWorkspace, jk!, coulomb!, exchange!
    using Random: MersenneTwister
    bs = build_basis(Fixtures.water(), "6-31g")
    eng = MDEngine(bs)
    ws = JKWorkspace(eng)
    P = symmetric_random(MersenneTwister(16), bs.nao)
    J, K, Jc, Ke = (zeros(13, 13) for _ in 1:4)
    jk!((J,), (K,), ws, eng, (P,))
    coulomb!(Jc, ws, eng, P)
    exchange!(Ke, ws, eng, P)
    P2 = copy(P)
    P2[1, 2] = 100.0
    J2, K2, Jc2, Ke2 = (zeros(13, 13) for _ in 1:4)
    jk!((J2,), (K2,), ws, eng, (P2,))
    coulomb!(Jc2, ws, eng, P2)
    exchange!(Ke2, ws, eng, P2)
    @test J2 == J && K2 == K
    @test Jc2 == Jc && Ke2 == Ke
end

# `OffsetArray` and `view` densities and outputs give `==` the `Array` results, written through
# the outputs' own axes.
@testitem "jk: generic indexing" setup = [Fixtures, JKRef] begin
    using QuantumEngine.Integrals: MDEngine, JKWorkspace, jk!, coulomb!, exchange!
    using OffsetArrays: OffsetArray
    using Random: MersenneTwister
    bs = build_basis(Fixtures.water(), "6-31g")
    eng = MDEngine(bs)
    ws = JKWorkspace(eng)
    rng = MersenneTwister(17)
    Pa = symmetric_random(rng, bs.nao)
    Pb = symmetric_random(rng, bs.nao)
    n = bs.nao
    Ja, Jb, Ka, Kb, Jc, Ke = (zeros(n, n) for _ in 1:6)
    jk!((Ja, Jb), (Ka, Kb), ws, eng, (Pa, Pb))
    J1, K1 = zeros(n, n), zeros(n, n)
    jk!((J1,), (K1,), ws, eng, (Pa,))
    coulomb!(Jc, ws, eng, Pa)
    exchange!(Ke, ws, eng, Pa)
    off(M, i, j) = OffsetArray(copy(M), i:(i + n - 1), j:(j + n - 1))
    Oa, Ob = off(Pa, -3, 5), off(Pb, 0, 2)
    OJ, OK = off(zeros(n, n), 2, -1), off(zeros(n, n), -6, 4)
    OJ2, OK2 = off(zeros(n, n), 7, 7), off(zeros(n, n), 0, 0)
    jk!((OJ,), (OK,), ws, eng, (Oa,))
    @test axes(OJ) == (2:(n + 1), -1:(n - 2)) && axes(OK) == (-6:(n - 7), 4:(n + 3))
    @test parent(OJ) == J1 && parent(OK) == K1
    jk!((OJ, OJ2), (OK, OK2), ws, eng, (Oa, Ob))
    @test parent(OJ) == Ja && parent(OJ2) == Jb && parent(OK) == Ka && parent(OK2) == Kb
    coulomb!(OJ, ws, eng, Oa)
    @test parent(OJ) == Jc
    exchange!(OK, ws, eng, Oa)
    @test parent(OK) == Ke
    # Views into larger arrays: the entries outside the view stay untouched.
    big(M) = (B = fill(NaN, n + 3, n + 2); B[3:(n + 2), 2:(n + 1)] = M; B)
    Va, Vb = view(big(Pa), 3:(n + 2), 2:(n + 1)), view(big(Pb), 3:(n + 2), 2:(n + 1))
    BJ, BK, BJ2, BK2 = (fill(NaN, n + 2, n + 1) for _ in 1:4)
    VJ, VK, VJ2, VK2 = (view(B, 2:(n + 1), 1:n) for B in (BJ, BK, BJ2, BK2))
    jk!((VJ,), (VK,), ws, eng, (Va,))
    @test VJ == J1 && VK == K1
    @test all(isnan, BJ[1, :]) && all(isnan, BJ[:, n + 1]) && all(isnan, BK[n + 2, :])
    jk!((VJ, VJ2), (VK, VK2), ws, eng, (Va, Vb))
    @test VJ == Ja && VJ2 == Jb && VK == Ka && VK2 == Kb
    coulomb!(VJ, ws, eng, Va)
    @test VJ == Jc
    exchange!(VK, ws, eng, Va)
    @test VK == Ke
end

@testitem "jk: errors" setup = [Fixtures] begin
    using QuantumEngine.Integrals: MDEngine, JKWorkspace, ERIWorkspace, jk!, coulomb!, exchange!, eri_shell_quartet!
    bs = build_basis(Fixtures.water(), "6-31g")
    eng = MDEngine(bs)
    ws = JKWorkspace(eng)
    P = zeros(13, 13)
    M = zeros(13, 13)
    S = zeros(12, 12)
    @test_throws "integrals: density 1 is 12×12, the basis has 13 functions" jk!((M,), (M,), ws, eng, (S,))
    @test_throws "integrals: density 2 is 12×12, the basis has 13 functions" jk!((M, M), (M, M), ws, eng, (P, S))
    @test_throws "integrals: density 1 is 12×12, the basis has 13 functions" coulomb!(M, ws, eng, S)
    @test_throws "integrals: density 1 is 12×12, the basis has 13 functions" exchange!(M, ws, eng, S)
    @test_throws "integrals: density 1 is 13×12, the basis has 13 functions" jk!((M,), (M,), ws, eng, (zeros(13, 12),))
    @test_throws "integrals: J 1 is 12×12, the basis has 13 functions" jk!((S,), (M,), ws, eng, (P,))
    @test_throws "integrals: J 1 is 12×12, the basis has 13 functions" coulomb!(S, ws, eng, P)
    @test_throws "integrals: K 1 is 12×12, the basis has 13 functions" jk!((M,), (S,), ws, eng, (P,))
    @test_throws "integrals: K 2 is 12×12, the basis has 13 functions" jk!((M, M), (M, S), ws, eng, (P, P))
    @test_throws "integrals: K 1 is 12×12, the basis has 13 functions" exchange!(S, ws, eng, P)
    # With want_K = false, K is not read and its size is not checked.
    @test jk!((M,), (S,), ws, eng, (P,); want_K = false) === nothing
    other = MDEngine(bs)
    msg = "integrals: the JKWorkspace belongs to another engine"
    @test_throws msg jk!((M,), (M,), ws, other, (P,))
    @test_throws msg coulomb!(M, ws, other, P)
    @test_throws msg exchange!(M, ws, other, P)
    eng32 = MDEngine(build_basis(Fixtures.water(), "6-31g", Float32))
    @test_throws msg jk!((M,), (M,), ws, eng32, (P,))
    # The number of densities.
    @test_throws "integrals: jk! takes one or two densities, got 3" jk!((M, M, M), (M, M, M), ws, eng, (P, P, P))
    @test_throws "integrals: jk! takes one or two densities, got 0" jk!((), (), ws, eng, ())
    # Tuples of unequal lengths or of non-matrices, and buffers or workspaces of another
    # element type or dimension, have no method.
    @test_throws MethodError jk!((M,), (M,), ws, eng, (P, P))
    @test_throws MethodError jk!((M, M), (M,), ws, eng, (P, P))
    @test_throws MethodError jk!((M,), (M,), ws, eng, (1.0,))
    @test_throws MethodError eri_shell_quartet!(zeros(1, 1, 1), eng.workspaces[1], eng, 1, 1, 1, 1)
    @test_throws MethodError eri_shell_quartet!(zeros(1, 1, 1, 1), ERIWorkspace(4, Float32), eng, 1, 1, 1, 1)
    @test_throws MethodError eri_shell_quartet!(zeros(Float32, 1, 1, 1, 1), eng.workspaces[1], eng, 1, 1, 1, 1)
end

@testitem "jk: allocation-free" tags = [:checks] setup = [Fixtures, JKRef] begin
    using QuantumEngine.Integrals: MDEngine, JKWorkspace, jk!, coulomb!, exchange!
    using StrictModeTest
    using Random: MersenneTwister
    for T in (Float64, Float32)
        bs = build_basis(Fixtures.water(), "6-31g", T)
        eng = MDEngine(bs)
        ws = JKWorkspace(eng)
        rng = MersenneTwister(18)
        Pa = T.(symmetric_random(rng, bs.nao))
        Pb = T.(symmetric_random(rng, bs.nao))
        Ja, Jb, Ka, Kb = (zeros(T, 13, 13) for _ in 1:4)
        # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
        @test (@test_noalloc jk!((Ja,), (Ka,), ws, eng, (Pa,))) === nothing
        @test (@test_noalloc jk!((Ja, Jb), (Ka, Kb), ws, eng, (Pa, Pb))) === nothing
        @test (@test_noalloc coulomb!(Ja, ws, eng, Pa)) === nothing
        @test (@test_noalloc exchange!(Ka, ws, eng, Pa)) === nothing
        @test all(isfinite, Ja) && all(isfinite, Ka)
    end
end

@testitem "engine contract" begin
    using QuantumEngine.Integrals: AbstractIntegralEngine, MDEngine, ERIWorkspace, JKWorkspace, boys!
    using QuantumEngine: Integrals
    using TypeContracts
    for T in (Float64, Float32)
        @test MDEngine{T, typeof(boys!)} <: AbstractIntegralEngine{T}
        @test implements(MDEngine{T, typeof(boys!)}, AbstractIntegralEngine)
    end
    @verify MDEngine{Float64, typeof(boys!)} trim_compat = true
    @verify MDEngine{Float32, typeof(boys!)}
    # An engine without the contract's methods fails the check.
    struct NoEngine <: AbstractIntegralEngine{Float64} end
    @test !implements(NoEngine, AbstractIntegralEngine)
    @test_throws [
        "NoEngine does not satisfy interface contract", "jk!(", "eri_shell_quartet!(", "schwarz_bounds(",
    ] @verify NoEngine
    # An engine missing one real method fails the check, which names that method only.
    function contract_message(E)
        try
            check_contract(E)
        catch err
            err isa InterfaceError || rethrow()
            return sprint(showerror, err)
        end
        return ""
    end
    struct NoJK <: AbstractIntegralEngine{Float64} end
    Integrals.schwarz_bounds(::NoJK) = zeros(1, 1)
    Integrals.eri_shell_quartet!(
        buf::AbstractArray{Float64, 4}, ::ERIWorkspace{Float64}, ::NoJK, ::Int, ::Int, ::Int, ::Int
    ) = buf
    @test !implements(NoJK, AbstractIntegralEngine)
    @test_throws ["NoJK does not satisfy interface contract", "jk!("] @verify NoJK
    msg = contract_message(NoJK)
    @test occursin("jk!(", msg)
    @test !occursin("eri_shell_quartet!(", msg) && !occursin("schwarz_bounds(", msg)
    struct NoERI <: AbstractIntegralEngine{Float64} end
    Integrals.schwarz_bounds(::NoERI) = zeros(1, 1)
    Integrals.jk!(
        ::Tuple{AbstractMatrix{Float64}}, ::Tuple{AbstractMatrix{Float64}}, ::JKWorkspace, ::NoERI,
        ::Tuple{AbstractMatrix{Float64}},
    ) = nothing
    @test !implements(NoERI, AbstractIntegralEngine)
    @test_throws ["NoERI does not satisfy interface contract", "eri_shell_quartet!("] @verify NoERI
    msg = contract_message(NoERI)
    @test occursin("eri_shell_quartet!(", msg)
    @test !occursin("jk!(", msg) && !occursin("schwarz_bounds(", msg)
end

# The three checks of the threaded constructor, the memory check before the thread check; the
# expected bytes are those of every buffer: `w` ERI workspaces, block buffers (`ncart(lmax)^4`) and
# screen-count pairs, `4 w + 2` matrices `nao × nao` and `pmax`.
@testitem "jk: nworkers errors" setup = [Fixtures] begin
    using QuantumEngine.Integrals: MDEngine, JKWorkspace, ERIWorkspace
    bs = build_basis(Fixtures.water(), "6-31g")
    eng = MDEngine(bs)
    @test (bs.nao, length(bs.shells)) == (13, 9)
    @test_throws "integrals: nworkers must be ≥ 1, got 0" JKWorkspace(eng; nworkers = 0)
    e = ERIWorkspace(eng.workspaces[1].L, Float64)
    eri = sum(f -> (x = getfield(e, f); x isa Array ? sizeof(x) : 0), fieldnames(ERIWorkspace{Float64}))
    w = Threads.nthreads(:default) + 1
    bytes = w * (eri + 3^4 * 8 + 2 * 8) + (4w + 2) * 13 * 13 * 8 + 9 * 9 * 8
    @test_throws "integrals: JKWorkspace needs $bytes bytes for $w workers, above memory_limit_bytes = 1000" JKWorkspace(
        eng; nworkers = w, memory_limit_bytes = 1000
    )
    nt = Threads.nthreads(:default)
    @test_throws "integrals: nworkers = $w is above the $nt threads of the default pool" JKWorkspace(eng; nworkers = w)
end
