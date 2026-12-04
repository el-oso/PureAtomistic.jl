# The overlap, kinetic-energy and nuclear-attraction matrices and the core Hamiltonian of
# `Integrals`: the oracle's H2 overlap, normalization up to h shells, the s-s closed forms,
# symmetry, ghosts and point charges, Float32, generic indexing, allocation and the errors.

# Oracle: the oracle's H2/STO-3G overlap literal (`tests/gradients_opt/test_gradient_h2.rs:223-234`).
# Class (a): the oracle's own tolerance, 1e-6.
@testitem "one-electron: H2 overlap literal" setup = [Fixtures] begin
    using QuantumEngine.Integrals: overlap
    S = overlap(build_basis(Fixtures.h2(), "sto-3g"))
    @test abs(S[1, 2] - 0.65931812) <= 1.0e-6
end

# Oracle: a normalized function has ⟨μ|μ⟩ = 1. Class (b): S_μμ sums K² primitive-pair terms, each
# a product of at most 4(l + 1) rounded factors (the stored coefficient and contraction renorm, the
# E coefficients and the prefactor), so |S_μμ − 1| ≤ 4(l + 1) · eps · K² per shell.
@testitem "one-electron: normalization" begin
    using QuantumEngine.Basis: Shell, BasisSet, ao_range, contraction_renorm
    using QuantumEngine.Integrals: overlap, kinetic, nuclear_attraction
    using StaticArrays: SVector
    function check_diag(bs)
        S = overlap(bs)
        bad = String[]
        for s in bs.shells
            K = length(s.exponents)
            for μ in ao_range(s)
                abs(S[μ, μ] - 1) <= 4 * (s.l + 1) * eps(Float64) * K^2 ||
                    push!(bad, "l = $(s.l), μ = $μ: $(S[μ, μ] - 1)")
            end
        end
        isempty(bad) || foreach(println, bad)
        return isempty(bad)
    end
    o = Molecule([Atom("O", [0.0, 0.0, 0.0])])
    qz = build_basis(o, "cc-pvqz")
    @test maximum(s.l for s in qz.shells) == 4
    @test check_diag(qz)
    e = [3.0, 1.1, 0.4]
    raw = [0.3, 0.5, 0.4]
    c = raw .* contraction_renorm(e, raw, 5)
    h = BasisSet([Shell(SVector(0.0, 0.0, 0.0), 1, 5, e, c, 0)], 21, "h")
    @test check_diag(h)
    # The h block of T and V: finite and symmetric, with one nucleus at the shell center (Boys
    # argument 0) and one off it.
    T = kinetic(h)
    V = nuclear_attraction(h, Molecule([Atom("O", [0.0, 0.0, 0.0]), Atom("H", [0.3, -0.2, 1.1])]))
    @test all(isfinite, T) && all(isfinite, V)
    @test T == T' && V == V'
end

# Oracle: the closed forms of two normalized s primitives, evaluated in 256-bit BigFloat from the
# same Float64 inputs, with F_0 from `boys_big`. Tolerance: the class (b) budget of 16 eps relative.
# The dominant terms are the Boys function in V, ≤ 9 ulp, and the two normalization constants and
# the exponential, a few roundings each; the prefactor, the single-term E recursion of an s-s pair
# and the single-term Hermite sum add one or two each.
@testitem "one-electron: s-s closed forms" setup = [BoysReference] begin
    using QuantumEngine.Basis: Shell, BasisSet, primitive_norm
    using QuantumEngine.Integrals: overlap, kinetic, nuclear_attraction
    using StaticArrays: SVector
    α, β = 0.8, 1.3
    A = SVector(0.0, 0.0, 0.0)
    B = SVector(1.1 / 3, 2.2 / 3, 2.2 / 3)
    C = SVector(0.4, -0.3, 0.9)
    bs = BasisSet([Shell(A, 1, 0, [α], [1.0], 0), Shell(B, 2, 0, [β], [1.0], 1)], 2, "ss")
    mol = Molecule([Atom("H@", [0.0, 0.0, 5.0])]; point_charges = [PointCharge(1.0, C)])
    S = overlap(bs)[1, 2]
    T = kinetic(bs)[1, 2]
    V = nuclear_attraction(bs, mol)[1, 2]
    Sref, Tref, Vref = setprecision(BigFloat, 256) do
        a, b = big(α), big(β)
        p = a + b
        μ = a * b / p
        R2 = sum(abs2, big.(A) .- big.(B))
        Sr = (2sqrt(a * b) / p)^(big(3) / 2) * exp(-μ * R2)
        Tr = μ * (3 - 2μ * R2) * Sr
        P = (a .* big.(A) .+ b .* big.(B)) ./ p
        PC2 = sum(abs2, P .- big.(C))
        Na = (2a / big(π))^(big(3) / 4)
        Nb = (2b / big(π))^(big(3) / 4)
        Vr = -2big(π) / p * Na * Nb * exp(-μ * R2) * boys_big(0, p * PC2)
        (Sr, Tr, Vr)
    end
    @test abs(S - Sref) <= 16 * eps(Float64) * abs(Sref)
    @test abs(T - Tref) <= 16 * eps(Float64) * abs(Tref)
    @test abs(V - Vref) <= 16 * eps(Float64) * abs(Vref)
end

# Mirrored by construction, so exactly symmetric; the core Hamiltonian is T + V exactly.
@testitem "one-electron: symmetry" setup = [Fixtures] begin
    using QuantumEngine.Integrals: overlap, kinetic, nuclear_attraction, core_hamiltonian
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g*")
    S, T, V = overlap(bs), kinetic(bs), nuclear_attraction(bs, mol)
    @test S == S'
    @test T == T'
    @test V == V'
    @test core_hamiltonian(bs, mol) == T + V
end

# A ghost carries no nucleus; a point charge q = 0 adds nothing (both `==`). A point charge q = +1
# at H1 adds the attraction of a second H1 nucleus: V(mol + q) = 2 V(mol) − V(mol, H1 a ghost).
# Class (b): each side sums the same nprim² primitive-pair terms with at most 8 roundings each, so
# the difference is within 8 eps · nprim² · max|V|.
@testitem "one-electron: ghosts and point charges" setup = [Fixtures] begin
    using QuantumEngine.Integrals: nuclear_attraction
    mol = Fixtures.water()
    atoms = mol.atoms
    bs = build_basis(mol, "6-31g")
    n = bs.nao
    V = nuclear_attraction(bs, mol)
    @test all(isfinite, V)
    gmol = Molecule([atoms; Atom("O@", atoms[2].position)])
    gV = nuclear_attraction(build_basis(gmol, "6-31g"), gmol)
    @test size(gV, 1) > n
    @test all(isfinite, gV)
    @test gV[1:n, 1:n] == V
    q0 = Molecule(atoms; point_charges = [PointCharge(0.0, atoms[2].position)])
    @test nuclear_attraction(bs, q0) == V
    q1 = Molecule(atoms; point_charges = [PointCharge(1.0, atoms[2].position)])
    h1ghost = Molecule([atoms[1], Atom("H@", atoms[2].position), atoms[3]])
    @test build_basis(h1ghost, "6-31g").nao == n
    Vq = nuclear_attraction(bs, q1)
    Vg = nuclear_attraction(bs, h1ghost)
    @test all(isfinite, Vq) && all(isfinite, Vg)
    nprim = maximum(length(s.exponents) for s in bs.shells)
    @test maximum(abs.(Vq .- (2 .* V .- Vg))) <= 8 * eps(Float64) * nprim^2 * maximum(abs, V)
end

# Oracle: the Float64 matrix. Class (b): the Float32 basis rounds each exponent and coefficient
# once, and each of the K² primitive-pair terms takes at most 8 Float32 roundings.
@testitem "one-electron: Float32" setup = [Fixtures] begin
    using QuantumEngine.Integrals: overlap
    mol = Fixtures.water()
    S64 = overlap(build_basis(mol, "6-31g*"))
    bs32 = build_basis(mol, "6-31g*", Float32)
    S32 = overlap(bs32)
    @test S32 isa Matrix{Float32}
    K = maximum(length(s.exponents) for s in bs32.shells)
    @test maximum(abs.(Float64.(S32) .- S64)) <= 8 * eps(Float32) * K^2
end

@testitem "one-electron: generic indexing" setup = [Fixtures] begin
    using QuantumEngine.Integrals: OneElectronWorkspace, overlap, overlap!, kinetic, kinetic!,
        nuclear_attraction, nuclear_attraction!
    using OffsetArrays: OffsetArray
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g*")
    ws = OneElectronWorkspace(bs)
    n = bs.nao
    refs = (overlap(bs), kinetic(bs), nuclear_attraction(bs, mol))
    fill_S!(M) = overlap!(M, bs, ws)
    fill_T!(M) = kinetic!(M, bs, ws)
    fill_V!(M) = nuclear_attraction!(M, bs, mol, ws)
    for (f!, ref) in zip((fill_S!, fill_T!, fill_V!), refs)
        O = OffsetArray(zeros(n, n), 0:(n - 1), 0:(n - 1))
        @test f!(O) === O
        @test parent(O) == ref
        big_M = fill(NaN, n + 3, n + 4)
        v = view(big_M, 2:(n + 1), 3:(n + 2))
        @test f!(v) === v
        @test v == ref
        @test all(isnan, big_M[1, :]) && all(isnan, big_M[:, 1:2]) && all(isnan, big_M[(n + 2):end, :])
    end
    omol = Molecule(OffsetArray(collect(mol.atoms), -1:1))
    @test nuclear_attraction(bs, omol) == refs[3]
end

@testitem "one-electron: allocation-free" tags = [:checks] setup = [Fixtures] begin
    using QuantumEngine.Integrals: OneElectronWorkspace, overlap, kinetic, nuclear_attraction,
        overlap!, kinetic!, nuclear_attraction!
    using StrictModeTest
    mol = Fixtures.water()
    for T in (Float64, Float32)
        bs = build_basis(mol, "6-31g*", T)
        ws = OneElectronWorkspace(bs)
        M = zeros(T, bs.nao, bs.nao)
        # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
        @test (@test_noalloc overlap!(M, bs, ws)) == overlap(bs)
        @test (@test_noalloc kinetic!(M, bs, ws)) == kinetic(bs)
        @test (@test_noalloc nuclear_attraction!(M, bs, mol, ws)) == nuclear_attraction(bs, mol)
    end
end

@testitem "one-electron: errors" setup = [Fixtures] begin
    using QuantumEngine.Basis: Shell, BasisSet
    using QuantumEngine.Integrals: OneElectronWorkspace, overlap!, kinetic!, nuclear_attraction!
    using StaticArrays: SVector
    mol = Fixtures.water()
    for T in (Float64, Float32)
        bs = build_basis(mol, "6-31g", T)
        @test bs.nao == 13
        ws = OneElectronWorkspace(bs)
        @test_throws "integrals: S is 12×12, the basis has 13 functions" overlap!(zeros(T, 12, 12), bs, ws)
        @test_throws "integrals: T is 13×12, the basis has 13 functions" kinetic!(zeros(T, 13, 12), bs, ws)
        @test_throws "integrals: V is 12×13, the basis has 13 functions" nuclear_attraction!(zeros(T, 12, 13), bs, mol, ws)
        z = SVector{3, T}(0, 0, 0)
        h6 = BasisSet([Shell(z, 1, 0, T[1], T[1], 0), Shell(z, 1, 6, T[1], T[1], 1)], 29, "t")
        @test_throws "integrals: l = 6 is above the supported l ≤ 5" OneElectronWorkspace(h6)
        # A workspace serves only shells up to its own lmax.
        ws0 = OneElectronWorkspace(build_basis(Fixtures.h2(), "sto-3g", T))
        @test_throws "integrals: the workspace holds l ≤ 0, the basis has a shell with l = 1" overlap!(zeros(T, 13, 13), bs, ws0)
        # The threaded constructor: the memory check (every buffer: `w` accumulators and `w + 1`
        # copies of the scratch) before the thread check.
        @test_throws "integrals: nworkers must be ≥ 1, got 0" OneElectronWorkspace(bs; nworkers = 0)
        @test_throws "integrals: l = 6 is above the supported l ≤ 5" OneElectronWorkspace(h6; nworkers = 0)
        w = Threads.nthreads(:default) + 1
        scratch = sum(sizeof, ws.E) + sum(f -> sizeof(getfield(ws, f)), (:R, :Fm, :W, :block, :comp, :scale))
        bytes = (w + 1) * scratch + w * 13 * 13 * sizeof(T)
        @test_throws "integrals: OneElectronWorkspace needs $bytes bytes for $w workers, above memory_limit_bytes = 1000" OneElectronWorkspace(
            bs; nworkers = w, memory_limit_bytes = 1000
        )
        nt = Threads.nthreads(:default)
        @test_throws "integrals: nworkers = $w is above the $nt threads of the default pool" OneElectronWorkspace(bs; nworkers = w)
        # A serial workspace has no workers to close.
        @test close(ws) === nothing
    end
end

# The fixtures of the later integral items: benzene has 12 atoms with C1 and C4 2.80 Å apart
# (the file gives C at x = ±1.400000; class (b): each coordinate is rounded once in Å and once in
# bohr, and the distance adds 4 roundings, so within 8 eps relative), its overlap is symmetric,
# and the density fits the water STO-3G basis.
@testitem "one-electron: fixtures" setup = [Fixtures] begin
    using QuantumEngine.Integrals: overlap
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    bz = Fixtures.benzene()
    @test length(bz.atoms) == 12
    @test [a.symbol for a in bz.atoms] == [fill("C", 6); fill("H", 6)]
    d = sqrt(sum(abs2, bz.atoms[1].position - bz.atoms[4].position))
    @test abs(d - 2.8 * ANGSTROM_TO_BOHR) <= 8 * eps(Float64) * d
    S = overlap(build_basis(bz, "6-31g"))
    @test S == S'
    P = Fixtures.h2o_sto3g_jk_density()
    @test size(P) == (7, 7) == size(overlap(build_basis(Fixtures.water_eri(), "sto-3g")))
end

# `==`: the nuclear-attraction kernel for l ≤ 1 repeats the arithmetic of the general one in the
# same order, over atoms and a point charge.
@testitem "one-electron: s and p nuclear kernel equals the general one" setup = [Fixtures] begin
    using QuantumEngine.Integrals: OneElectronWorkspace, nuclear_attraction, _one_electron!, _nuclear_general!
    atoms = Fixtures.water().atoms
    mol = Molecule(atoms; point_charges = [PointCharge(0.7, atoms[1].position .+ 0.5)])
    for T in (Float64, Float32)
        bs = build_basis(mol, "6-31g", T)
        V = nuclear_attraction(bs, mol)
        G = _one_electron!(_nuclear_general!, zeros(T, bs.nao, bs.nao), bs, OneElectronWorkspace(bs), 1, 1, mol)
        @test V isa Matrix{T}
        @test V == G
        @test all(isfinite, V)
    end
end
