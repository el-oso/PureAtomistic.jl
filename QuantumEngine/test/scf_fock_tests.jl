# Hartree–Fock Fock builders of `SCF`: the Fock matrix and the energy terms against `jk!`, the
# packed and the integral-direct paths, two densities, symmetry, the builder contract, the serial
# packed path, the Boys keywords, generic indexing, errors and allocation.

@testmodule FockRef begin
    using QuantumEngine
    using QuantumEngine.Integrals: core_hamiltonian, overlap

    export water_setup, lower_fock, lower_trace

    """
        water_setup(mol) -> (bs, mol, S, H)

    `mol` with 6-31G, its overlap and its core Hamiltonian.
    """
    function water_setup(mol)
        bs = build_basis(mol, "6-31g")
        return bs, mol, overlap(bs), core_hamiltonian(bs, mol)
    end

    """
        lower_fock(H, J, K, c) -> F

    `F[i, j] = (H[i, j] + J[i, j]) − c K[i, j]` on `i ≥ j`, mirrored onto the upper triangle.
    """
    function lower_fock(H, J, K, c)
        n = size(H, 1)
        F = zeros(n, n)
        for j in 1:n, i in j:n
            F[i, j] = (H[i, j] + J[i, j]) - c * K[i, j]
        end
        for j in 1:n, i in (j + 1):n
            F[j, i] = F[i, j]
        end
        return F
    end

    """
        lower_trace(P, M) -> Σ_j Σ_{i≥j} w_ij P[i, j] M[i, j]

    `w = 1` on the diagonal and 2 off it, summed column by column, `i` ascending from `j`.
    """
    function lower_trace(P, M)
        n = size(P, 1)
        s = 0.0
        for j in 1:n
            s += P[j, j] * M[j, j]
            for i in (j + 1):n
                s += 2 * P[i, j] * M[i, j]
            end
        end
        return s
    end
end

@testitem "fock: against jk!" setup = [Fixtures, FockRef, JKRef] begin
    using QuantumEngine.SCF: HartreeFock, DirectJK, RestrictedReference, fock_builder, fock!, exact_exchange
    using QuantumEngine.Integrals: MDEngine, JKWorkspace, jk!
    using Random: MersenneTwister
    bs, mol, S, H = water_setup(Fixtures.water())
    n = bs.nao
    P = symmetric_random(MersenneTwister(51), n)
    b = fock_builder(HartreeFock(DirectJK()), RestrictedReference(), bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8)
    @test exact_exchange(b) === 1.0
    F = zeros(n, n)
    e = fock!((F,), b, (P,), (zeros(n, n),), (zeros(n),))
    eng = MDEngine(bs)
    J, K = zeros(n, n), zeros(n, n)
    jk!((J,), (K,), JKWorkspace(eng), eng, (P,))
    @test F == lower_fock(H, J, K, 0.5)
    @test e.coulomb == 0.5 * lower_trace(P, J)
    @test e.exchange == -0.25 * lower_trace(P, K)
    @test e.one_electron == 0 && e.xc == 0 && e.nuclear == 0 && e.entropy == 0
    @test maximum(abs, F) > 1
    close(b)
end

# Class (b): step 03's in-core-against-direct bound (`test/packed_tests.jl`, "packed: matches
# direct J/K"): each entry of J and K differs by at most `8 eps · N_q · Σ|terms|`
# (`rounding_bounds`), so F = (H + J) − ½K differs by at most `bJ + ½ bK` plus the rounding of the
# two operations in each arm, `2 · 2 eps (|H| + |J| + ½|K|)`. The direct path's density screen drops
# no quartet for this density (`ndensity == 0`), so both paths sum the same integrals.
@testitem "fock: packed equals direct" setup = [Fixtures, FockRef, JKRef] begin
    using QuantumEngine.SCF: HartreeFock, DirectJK, PackedJK, RestrictedReference, fock_builder, fock!
    using QuantumEngine.Integrals: MDEngine
    using Random: MersenneTwister
    bs, mol, S, H = water_setup(Fixtures.water())
    n = bs.nao
    P = symmetric_random(MersenneTwister(51), n)
    kw = (nworkers = 1, memory_limit_bytes = 10^8)
    bd = fock_builder(HartreeFock(DirectJK()), RestrictedReference(), bs, mol, S, H; kw...)
    bp = fock_builder(HartreeFock(PackedJK()), RestrictedReference(), bs, mol, S, H; kw...)
    Fd, Fp = zeros(n, n), zeros(n, n)
    C, occ = (zeros(n, n),), (zeros(n),)
    fock!((Fd,), bd, (P,), C, occ)
    fock!((Fp,), bp, (P,), C, occ)
    @test bd.jk.ndensity == 0
    G, Nq = eri_tensor(MDEngine(bs))
    bJ, bK = rounding_bounds(G, Nq, P)
    J, K = explicit_jk(G, P)
    bound = bJ .+ bK ./ 2 .+ 4 * eps() .* (abs.(H) .+ abs.(J) .+ abs.(K) ./ 2)
    println("fock: packed against direct max|ΔF| = $(maximum(abs, Fp - Fd)), min bound = $(minimum(bound))")
    @test all(abs.(Fp .- Fd) .<= bound)
    close(bd)
    close(bp)
end

@testitem "fock: unrestricted" setup = [Fixtures, FockRef, JKRef] begin
    using QuantumEngine.SCF: HartreeFock, DirectJK, PackedJK, RestrictedReference, UnrestrictedReference, fock_builder, fock!
    using QuantumEngine.Integrals: MDEngine, JKWorkspace, jk!
    using Random: MersenneTwister
    bs, mol, S, H = water_setup(Fixtures.water())
    n = bs.nao
    rng = MersenneTwister(52)
    Pa, Pb = symmetric_random(rng, n), symmetric_random(rng, n)
    C, occ = (zeros(n, n), zeros(n, n)), (zeros(n), zeros(n))
    b = fock_builder(HartreeFock(DirectJK()), UnrestrictedReference(), bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8)
    Fa, Fb = zeros(n, n), zeros(n, n)
    e = fock!((Fa, Fb), b, (Pa, Pb), C, occ)
    # J is the sum of both spins' J from one `jk!` call with the two densities.
    eng = MDEngine(bs)
    Ja, Jb, Ka, Kb = (zeros(n, n) for _ in 1:4)
    jk!((Ja, Jb), (Ka, Kb), JKWorkspace(eng), eng, (Pa, Pb))
    J = Ja + Jb
    @test Fa == lower_fock(H, J, Ka, 1.0)
    @test Fb == lower_fock(H, J, Kb, 1.0)
    @test e.coulomb == 0.5 * (lower_trace(Pa, J) + lower_trace(Pb, J))
    @test e.exchange == -0.5 * (lower_trace(Pa, Ka) + lower_trace(Pb, Kb))

    # P_α = P_β = P/2: the Unrestricted F_α and F_β equal the Restricted F, and the energy terms
    # agree. The class-(b) bound is zero here: halving a density scales every product of `jk!` and
    # every trace term by an exact ½ (the shell-pair maxima of two densities sum to those of P, so
    # both calls keep the same quartets in the same order), so J_α + J_β == J(P), K_α == K(P)/2 and
    # the traces are exact halves and quarters of the Restricted ones.
    P = symmetric_random(MersenneTwister(51), n)
    for path in (DirectJK(), PackedJK())
        br = fock_builder(HartreeFock(path), RestrictedReference(), bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8)
        bu = fock_builder(HartreeFock(path), UnrestrictedReference(), bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8)
        F = zeros(n, n)
        er = fock!((F,), br, (P,), (zeros(n, n),), (zeros(n),))
        eu = fock!((Fa, Fb), bu, (P / 2, P / 2), C, occ)
        @test Fa == F
        @test Fb == F
        @test eu.coulomb == er.coulomb
        @test eu.exchange == er.exchange
        close(br)
        close(bu)
    end
    close(b)
end

@testitem "fock: symmetric output" setup = [Fixtures, FockRef, JKRef] begin
    using QuantumEngine.SCF: HartreeFock, DirectJK, PackedJK, RestrictedReference, fock_builder, fock!
    using Random: MersenneTwister
    bs, mol, S, H = water_setup(Fixtures.water())
    n = bs.nao
    rng = MersenneTwister(53)
    # Densities that are not symmetric: only their lower triangles are read.
    Pa, Pb = randn(rng, n, n), randn(rng, n, n)
    for path in (DirectJK(), PackedJK())
        b = fock_builder(HartreeFock(path), RestrictedReference(), bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8)
        F, Fa, Fb = zeros(n, n), zeros(n, n), zeros(n, n)
        fock!((F,), b, (Pa,), (zeros(n, n),), (zeros(n),))
        @test F == F'
        fock!((Fa, Fb), b, (Pa, Pb), (zeros(n, n), zeros(n, n)), (zeros(n), zeros(n)))
        @test Fa == Fa'
        @test Fb == Fb'
        close(b)
    end
end

@testitem "fock: contract" setup = [Fixtures, FockRef] begin
    using QuantumEngine.SCF: AbstractFockBuilder, HFBuilder, HartreeFock, DirectJK, PackedJK, RestrictedReference, fock_builder
    using TypeContracts
    bs, mol, S, H = water_setup(Fixtures.water())
    for path in (DirectJK(), PackedJK())
        b = fock_builder(HartreeFock(path), RestrictedReference(), bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8)
        B = typeof(b)
        @test B <: HFBuilder{Float64}
        @test B <: AbstractFockBuilder{Float64}
        @test implements(B, AbstractFockBuilder)
        @verify B
        close(b)
    end
    # A builder without the contract's methods fails the check.
    struct NoFock <: AbstractFockBuilder{Float64} end
    @test !implements(NoFock, AbstractFockBuilder)
    @test_throws ["NoFock does not satisfy interface contract", "fock!(", "exact_exchange("] @verify NoFock
end

@testitem "fock: packed workers" setup = [Fixtures, FockRef] begin
    using QuantumEngine.SCF: HartreeFock, PackedJK, RestrictedReference, fock_builder
    using QuantumEngine.Integrals: _packed_eri_bytes
    bs, mol, S, H = water_setup(Fixtures.water())
    @test_throws "scf: fock_builder needs nworkers ≥ 1" fock_builder(
        HartreeFock(PackedJK()), RestrictedReference(), bs, mol, S, H; nworkers = 0, memory_limit_bytes = 10^8
    )
    # The store fits the limit, the store and the workspace's buffers together do not.
    @test_throws "integrals: PackedJKWorkspace needs" fock_builder(
        HartreeFock(PackedJK()), RestrictedReference(), bs, mol, S, H;
        nworkers = 2, memory_limit_bytes = Int(_packed_eri_bytes(Float64, bs.nao)),
    )
    @test_throws ArgumentError fock_builder(
        HartreeFock(PackedJK()), RestrictedReference(), bs, mol, S, H; nworkers = 2, memory_limit_bytes = 10
    )
end

@testitem "fock: boys keyword" setup = [Fixtures, FockRef, JKRef] begin
    using QuantumEngine.SCF: HartreeFock, DirectJK, PackedJK, RestrictedReference, fock_builder, fock!
    using QuantumEngine: boys!
    using Random: MersenneTwister
    bs, mol, S, H = water_setup(Fixtures.water())
    n = bs.nao
    P = symmetric_random(MersenneTwister(51), n)
    for path in (DirectJK(), PackedJK())
        b0 = fock_builder(HartreeFock(path), RestrictedReference(), bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8)
        b1 = fock_builder(
            HartreeFock(path), RestrictedReference(), bs, mol, S, H;
            nworkers = 1, memory_limit_bytes = 10^8, boys = boys!, boys_eri = boys!,
        )
        F0, F1 = zeros(n, n), zeros(n, n)
        e0 = fock!((F0,), b0, (P,), (zeros(n, n),), (zeros(n),))
        e1 = fock!((F1,), b1, (P,), (zeros(n, n),), (zeros(n),))
        @test F1 == F0
        @test e1 == e0
        close(b0)
        close(b1)
    end
end

@testitem "fock: generic indexing" setup = [Fixtures, FockRef, JKRef] begin
    using QuantumEngine.SCF: HartreeFock, DirectJK, PackedJK, RestrictedReference, UnrestrictedReference, fock_builder,
        fock!, exact_exchange, on_iteration!
    using OffsetArrays: OffsetArray
    using Random: MersenneTwister
    bs, mol, S, H = water_setup(Fixtures.water())
    n = bs.nao
    rng = MersenneTwister(54)
    Pa, Pb = symmetric_random(rng, n), symmetric_random(rng, n)
    C, occ = (zeros(n, n), zeros(n, n)), (zeros(n), zeros(n))
    off(A) = OffsetArray(copy(A), -3, 2)
    function padded(A)
        B = fill(NaN, size(A) .+ 2)
        B[2:(end - 1), 2:(end - 1)] .= A
        return view(B, 2:(size(A, 1) + 1), 2:(size(A, 2) + 1))
    end
    for path in (DirectJK(), PackedJK())
        b = fock_builder(HartreeFock(path), UnrestrictedReference(), bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8)
        F1, Fa, Fb = zeros(n, n), zeros(n, n), zeros(n, n)
        e1 = @inferred fock!((F1,), b, (Pa,), (C[1],), (occ[1],))
        e2 = @inferred fock!((Fa, Fb), b, (Pa, Pb), C, occ)
        @test (@inferred exact_exchange(b)) === 1.0
        @test (@inferred on_iteration!(b, F1, S, 0)) === nothing
        for wrap in (off, padded)
            G1 = wrap(zeros(n, n))
            @test fock!((G1,), b, (wrap(Pa),), (wrap(C[1]),), (occ[1],)) == e1
            @test collect(G1) == F1
            @test axes(G1) == axes(wrap(F1))
            Ga, Gb = wrap(zeros(n, n)), wrap(zeros(n, n))
            @test fock!((Ga, Gb), b, (wrap(Pa), wrap(Pb)), C, occ) == e2
            @test collect(Ga) == Fa && collect(Gb) == Fb
        end
        # The builder also takes H through its axes.
        b2 = fock_builder(HartreeFock(path), RestrictedReference(), bs, mol, off(S), padded(H); nworkers = 1, memory_limit_bytes = 10^8)
        F2 = zeros(n, n)
        @test fock!((F2,), b2, (Pa,), (C[1],), (occ[1],)) == e1
        @test F2 == F1
        close(b)
        close(b2)
    end
    for T in (Float64, Float32)
        bsT = build_basis(mol, "6-31g", T)
        bT = fock_builder(HartreeFock(DirectJK()), RestrictedReference(), bsT, mol, T.(S), T.(H); nworkers = 1, memory_limit_bytes = 10^8)
        FT = zeros(T, n, n)
        @test (@inferred fock!((FT,), bT, (T.(Pa),), (zeros(T, n, n),), (zeros(T, n),))).coulomb isa T
        @test (@inferred exact_exchange(bT)) === one(T)
        @test (@inferred close(bT)) === nothing
    end
end

@testitem "fock: errors" setup = [Fixtures, FockRef, Throws] begin
    using QuantumEngine.SCF: HartreeFock, DirectJK, PackedJK, RestrictedReference, fock_builder, fock!
    using QuantumEngine: NumericalError
    bs, mol, S, H = water_setup(Fixtures.water())
    n = bs.nao
    kw = (nworkers = 1, memory_limit_bytes = 10^8)
    for path in (DirectJK(), PackedJK())
        m = HartreeFock(path)
        @test_throws "scf: fock_builder needs nworkers ≥ 1, got 0" fock_builder(m, RestrictedReference(), bs, mol, S, H; nworkers = 0, memory_limit_bytes = 10^8)
        @test_throws "scf: fock_builder needs S and H of size 13 × 13, got 12 × 13 and 13 × 13" fock_builder(m, RestrictedReference(), bs, mol, S[1:12, :], H; kw...)
        @test_throws "scf: fock_builder needs S and H of size 13 × 13, got 13 × 13 and 13 × 12" fock_builder(m, RestrictedReference(), bs, mol, S, H[:, 1:12]; kw...)
        Hn = copy(H)
        Hn[3, 2] = NaN
        @test_throws NumericalError fock_builder(m, RestrictedReference(), bs, mol, S, Hn; kw...)
        @test_throws "fock_builder needs a finite H" fock_builder(m, RestrictedReference(), bs, mol, S, Hn; kw...)
        b = fock_builder(m, RestrictedReference(), bs, mol, S, H; kw...)
        F, P = zeros(n, n), zeros(n, n)
        C, occ = (zeros(n, n),), (zeros(n),)
        @test_throws "scf: fock! needs F and P of size 13 × 13, got 13 × 12 and 13 × 13" fock!((F[:, 1:12],), b, (P,), C, occ)
        @test_throws "scf: fock! needs F and P of size 13 × 13, got 13 × 13 and 12 × 12" fock!((F,), b, (P[1:12, 1:12],), C, occ)
        @test_throws "scf: fock! takes one or two densities, got 3" fock!((F, F, F), b, (P, P, P), (P, P, P), (occ[1], occ[1], occ[1]))
        @test_throws NumericalError fock!((F,), b, (fill(Inf, n, n),), C, occ)
        @test_throws "fock! needs a finite density" fock!((F,), b, (fill(NaN, n, n),), C, occ)
        # F is written last, from the builder's own buffers: an F that shares their memory, or two
        # F that share memory, are refused.
        shared = ((:H, b.H), (:P2, b.P[2]), (:J1, b.J[1]), (:K2, b.K[2]), (:F1, b.F[1]))
        bad_shared = [name for (name, M) in shared if !Throws.raises("scf: fock! needs F that shares no memory with the builder or with the other F", () -> fock!((M,), b, (P,), C, occ))]
        @test isempty(bad_shared)
        @test_throws "scf: fock! needs F that shares no memory with the builder or with the other F" fock!(
            (F, view(F, :, :)), b, (P, P), (P, P), (occ[1], occ[1])
        )
        # The densities are copied into the builder in order: a density held in the other spin's
        # buffer would be overwritten before it is read, and is refused.
        @test_throws "scf: fock! needs a density that shares no memory with the builder's other density buffer" fock!(
            (F, zeros(n, n)), b, (P, b.P[1]), (P, P), (occ[1], occ[1])
        )
        # A density in a wider type whose entries overflow the builder's type is refused.
        b32 = fock_builder(m, RestrictedReference(), build_basis(mol, "6-31g", Float32), mol, Float32.(S), Float32.(H); kw...)
        @test_throws "fock! needs a finite density" fock!((zeros(Float32, n, n),), b32, (fill(1.0e300, n, n),), (zeros(Float32, n, n),), (zeros(Float32, n),))
        close(b)
        close(b32)
    end
end

@testitem "fock: allocation-free" tags = [:checks] setup = [Fixtures, FockRef, JKRef] begin
    using QuantumEngine.SCF: HartreeFock, DirectJK, PackedJK, RestrictedReference, UnrestrictedReference, fock_builder,
        fock!, on_iteration!, EnergyComponents
    using StrictModeTest
    using Random: MersenneTwister
    bs, mol, S, H = water_setup(Fixtures.water())
    n = bs.nao
    rng = MersenneTwister(55)
    Pa, Pb = symmetric_random(rng, n), symmetric_random(rng, n)
    C, occ = (zeros(n, n), zeros(n, n)), (zeros(n), zeros(n))
    Fa, Fb = zeros(n, n), zeros(n, n)
    v(A) = view(A, axes(A)...)
    for path in (DirectJK(), PackedJK())
        b = fock_builder(HartreeFock(path), UnrestrictedReference(), bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8)
        # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
        @test (@test_noalloc fock!((Fa,), b, (Pa,), (C[1],), (occ[1],))) isa EnergyComponents{Float64}
        @test (@test_noalloc fock!((Fa, Fb), b, (Pa, Pb), C, occ)) isa EnergyComponents{Float64}
        @test (@test_noalloc fock!((v(Fa), v(Fb)), b, (v(Pa), v(Pb)), C, occ)) isa EnergyComponents{Float64}
        @test (@test_noalloc on_iteration!(b, Fa, S, 1)) === nothing
        close(b)
    end
end
