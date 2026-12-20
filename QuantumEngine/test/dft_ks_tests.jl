# The Kohn–Sham builder of `SCF`: the builder contract, the Hartree–Fock limit, the energies against the
# oracle's captures, a hybrid assembled by hand, the density-fitted paths, Float32, generic inputs,
# errors, threads and allocation.

@testmodule KSCheck begin
    using QuantumEngine
    using QuantumEngine.SCF: KohnSham, run_scf, SCFOptions, RestrictedReference, UnrestrictedReference
    using QuantumEngine.DFT: resolve_functional
    using QuantumEngine.Integrals: overlap, core_hamiltonian

    export OPTIONS, ks_run, spec, setup

    const OPTIONS = SCFOptions(energy_tol = 1.0e-10)

    spec(name::Symbol, ::Type{T} = Float64) where {T} = resolve_functional(Val(name), T)

    "`(bs, S, H)` of `mol` in `basis`."
    function setup(mol, basis = "6-31g")
        bs = build_basis(mol, basis)
        return bs, overlap(bs), core_hamiltonian(bs, mol)
    end

    """
        ks_run(mol, name, jk; basis = "6-31g", options = OPTIONS, kw...) -> SCFResult

    The run of `KohnSham(spec(name), jk; kw...)` on `mol`, restricted for a singlet and unrestricted
    otherwise.
    """
    function ks_run(mol, name::Symbol, jk; basis = "6-31g", options = OPTIONS, kw...)
        ref = mol.multiplicity == 1 ? RestrictedReference() : UnrestrictedReference()
        return run_scf(ref, mol, build_basis(mol, basis), KohnSham(spec(name), jk; kw...); options)
    end
end

@testitem "ks: contract" setup = [Fixtures, KSCheck] begin
    using QuantumEngine.SCF: KSBuilder, AbstractFockBuilder, fock_builder, KohnSham, PackedJK, RestrictedReference, UnrestrictedReference
    using TypeContracts
    mol = Fixtures.water()
    bs, S, H = setup(mol)
    for ref in (RestrictedReference(), UnrestrictedReference()), name in (:pbe, :rhf)
        b = fock_builder(KohnSham(spec(name), PackedJK()), ref, bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8)
        B = typeof(b)
        @test B <: KSBuilder{Float64}
        @test B <: AbstractFockBuilder{Float64}
        @test implements(B, AbstractFockBuilder)
        @verify B
        close(b)
    end
end

# A builder with no functional is the Hartree–Fock builder: the same arithmetic, so equal runs.
@testitem "ks: rhf limit" setup = [Fixtures, KSCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: KohnSham, HartreeFock, PackedJK, DirectJK, run_scf, RestrictedReference, UnrestrictedReference
    for (mol, ref) in ((Fixtures.water(), RestrictedReference()), (Fixtures.o2_triplet(), UnrestrictedReference())), jk in (PackedJK(), DirectJK())
        bs = build_basis(mol, "6-31g")
        hf = run_scf(ref, mol, bs, HartreeFock(jk); options = OPTIONS)
        ks = run_scf(ref, mol, bs, KohnSham(spec(:rhf), jk); options = OPTIONS)
        @test ks.energy == hf.energy
        @test ks.iterations == hf.iterations
        @test ks.mo_coefficients == hf.mo_coefficients
    end
end

# Level-1 LDA against the oracle's capture, converged to 1e-10 (the capture to 1e-12). The oracle's Lebedev
# tables are exact to rounding, so no table split applies and the two agree to rounding. The
# gradient-corrected runs differ from this oracle by 6e-7 to 3e-5 Ha (docs/src/parity.md), so they
# are not compared with it.
@testitem "ks: oracle lda capture" setup = [Fixtures, KSCheck, OracleHarness] begin
    using QuantumEngine.SCF: PackedJK
    r = ks_run(Fixtures.water(), :lda, PackedJK())
    d = r.energy - OracleHarness.reference("water_lda_631g_1e12", "total_energy")
    println("ks: water lda, $(r.iterations) iterations, E_QE - E_oracle = $d")
    @test abs(d) <= 1.0e-11
end

@testitem "ks: hybrid by hand" setup = [Fixtures, KSCheck] begin
    using QuantumEngine.SCF: KohnSham, KSBuilder, fock_builder, fock!, exact_exchange, PackedJK, RestrictedReference, UnrestrictedReference, EnergyComponents
    using QuantumEngine.DFT: build_grid, grid_level_spec, XCWorkspace, xc_energy_potential!
    using QuantumEngine.SCF: DirectJK
    using QuantumEngine.Integrals: MDEngine, JKWorkspace, jk!
    for (mol, ref, N) in ((Fixtures.water(), RestrictedReference(), 1), (Fixtures.o2_triplet(), UnrestrictedReference(), 2))
        bs, S, H = setup(mol)
        n = bs.nao
        # Fixed positive semi-definite densities, not converged ones: the Fock matrix is a function of P.
        mk(k) = (C = [sin(i * j + k) / (i + j) for i in 1:n, j in 1:5]; (2 / N) .* (C * C'))
        P = ntuple(σ -> mk(0.3σ), N)
        sp = spec(:pbe0)
        b = fock_builder(KohnSham(sp, DirectJK()), ref, bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8)
        @test exact_exchange(b) == 0.25
        F = ntuple(_ -> zeros(n, n), N)
        c = fock!(F, b, P, ntuple(_ -> zeros(n, 0), N), ntuple(_ -> zeros(0), N))
        close(b)
        # By hand: J and K of the exact integrals, V_xc of the same functional on the same grid.
        eng = MDEngine(bs)
        J = ntuple(_ -> zeros(n, n), N)
        K = ntuple(_ -> zeros(n, n), N)
        jk!(J, K, JKWorkspace(eng), eng, P)
        grid = build_grid(mol, bs, grid_level_spec(1))
        ws = XCWorkspace{Float64}(sp, grid, bs)
        V = ntuple(_ -> zeros(n, n), N)
        Exc = N == 1 ? xc_energy_potential!(V[1], ws, P[1]) : xc_energy_potential!(V[1], V[2], ws, P[1], P[2])
        close(ws)
        Jt = N == 1 ? J[1] : J[1] .+ J[2]
        for σ in 1:N
            Fref = H .+ Jt .+ V[σ] .- (N == 1 ? 0.25 / 2 : 0.25) .* K[σ]
            @test maximum(abs.(F[σ] .- Fref)) <= 8 * n * eps() * maximum(abs, Fref)
        end
        @test c.xc == Exc
        @test c.exchange ≈ -(0.25 / (N == 1 ? 4 : 2)) * sum(sum(P[σ] .* K[σ]) for σ in 1:N) rtol = 1.0e-13
    end
end

@testitem "ks: ri paths" setup = [Fixtures, KSCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: PackedJK, RIJ, RIJK
    mol = Fixtures.water()
    aux = build_basis(mol, "def2-universal-jkfit")
    # The RIJK fitting error bound of def2-universal-jkfit of step 04 (3.1e-4 Ha) holds for the
    # Kohn–Sham runs too; RI-J alone errs less.
    for (name, jk) in ((:pbe, RIJ(aux)), (:pbe0, RIJK(aux)))
        re = ks_run(mol, name, PackedJK())
        rr = ks_run(mol, name, jk)
        d = rr.energy - re.energy
        println("ks: ri $name $(typeof(jk).name.name), E_RI - E_exact = $d")
        @test abs(d) <= 3.1e-4
    end
end

@testitem "ks: float32" setup = [Fixtures, KSCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: KohnSham, PackedJK, RestrictedReference, run_scf, SCFOptions
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g", Float32)
    r = run_scf(RestrictedReference(), mol, bs, KohnSham(spec(:pbe, Float32), PackedJK()); options = SCFOptions{Float32}())
    @test r.energy isa Float32
    r64 = ks_run(mol, :pbe, PackedJK())
    # Measured E32 - E64 = 4.8e-5.
    println("ks: float32 water pbe, $(r.iterations) iterations, E32 - E64 = $(Float64(r.energy) - r64.energy)")
    @test abs(Float64(r.energy) - r64.energy) <= 2.0e-4
end

# Views and offset arrays of S and H give the run of the arrays.
@testitem "ks: generic inputs" setup = [Fixtures, KSCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: PackedJK, RestrictedReference, run_scf, KohnSham
    mol = Fixtures.water()
    bs, S, H = setup(mol)
    m = KohnSham(spec(:pbe), PackedJK())
    r = run_scf(RestrictedReference(), mol, bs, m; options = OPTIONS, S, H)
    rv = run_scf(RestrictedReference(), mol, bs, m; options = OPTIONS, S = view(S, :, :), H = view(H, :, :))
    @test rv.energy == r.energy
    @test rv.mo_coefficients == r.mo_coefficients
end

@testitem "ks: errors" setup = [Fixtures, KSCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.Errors: FunctionalUnavailable
    using QuantumEngine.SCF: KohnSham, PackedJK, RestrictedReference, fock_builder, fock!
    using QuantumEngine.SCF: SCF, HartreeFock
    using QuantumEngine.DFT: AtomicGridSpec, build_grid, grid_level_spec
    mol = Fixtures.water()
    bs, S, H = setup(mol)
    build(m; kw...) = fock_builder(m, RestrictedReference(), bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8, kw...)
    @test_throws "dft: the grid table has no entry for element 8" build(KohnSham(spec(:pbe), PackedJK(); grid = Dict(1 => AtomicGridSpec(50, 110))))
    @test_throws "scf: fock_builder needs nworkers ≥ 1" fock_builder(KohnSham(spec(:pbe), PackedJK()), RestrictedReference(), bs, mol, S, H; nworkers = 0, memory_limit_bytes = 10^8)
    # An error of the workspace propagates after the builder of J and K was closed.
    hf = fock_builder(HartreeFock(PackedJK()), RestrictedReference(), bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8)
    grid = build_grid(mol, bs, grid_level_spec(0))
    @test_throws "dft: nworkers must be at least 1, got 0" SCF._ks_xc(spec(:pbe), hf, grid, bs, 0)
    b = build(KohnSham(spec(:pbe), PackedJK()))
    n = bs.nao
    P = (zeros(n, n),)
    # F sharing memory with the potential buffer.
    @test_throws "scf: fock! needs F that shares no memory" fock!((b.xc.V[1],), b, P, (zeros(n, 0),), (zeros(0),))
    close(b)
end

# Four workers split into the pool of the exchange-correlation term and the pool of J and K.
@testitem "ks: threads" setup = [Fixtures] begin
    child = joinpath(pkgdir(QuantumEngine), "test", "threads", "ks_child.jl")
    cmd = `$(Base.julia_cmd()) -t 4,0 --check-bounds=yes --project=$(Base.active_project()) $child`
    @test success(pipeline(cmd; stdout = stdout, stderr = stderr))
end

@testitem "ks: signatures at three workers" tags = [:checks] begin
    using QuantumEngine
    child = joinpath(pkgdir(QuantumEngine), "test", "threads", "ks_child.jl")
    cmd = `$(Base.julia_cmd()) -t 4,0 --check-bounds=yes --project=$(Base.active_project()) $child signatures`
    @test success(pipeline(cmd; stdout = stdout, stderr = stderr))
end

@testitem "ks: allocation-free" tags = [:checks] setup = [Fixtures, KSCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: KohnSham, PackedJK, DirectJK, RestrictedReference, UnrestrictedReference, fock_builder, fock!
    using StrictModeTest: @test_noalloc
    for T in (Float64, Float32), name in (:rhf, :pbe, :pbe0)
        mol = Fixtures.water()
        bs = build_basis(mol, "6-31g", T)
        n = bs.nao
        S = Matrix{T}(QuantumEngine.Integrals.overlap(bs))
        H = Matrix{T}(QuantumEngine.Integrals.core_hamiltonian(bs, mol))
        for (ref, N) in ((RestrictedReference(), 1), (UnrestrictedReference(), 2))
            b = fock_builder(KohnSham(spec(name, T), PackedJK()), ref, bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8)
            C = [sin(T(i * j)) / (i + j) for i in 1:n, j in 1:5]
            P = ntuple(_ -> T(2 / N) .* (C * C'), N)
            F = ntuple(_ -> zeros(T, n, n), N)
            Cs = ntuple(_ -> zeros(T, n, 0), N)
            occ = ntuple(_ -> zeros(T, 0), N)
            @test (@test_noalloc fock!(F, b, P, Cs, occ)).xc isa T
            close(b)
        end
    end
end

@testitem "ks: kernels hold the StrictMode policy" tags = [:checks] setup = [Fixtures, KSCheck] begin
    using QuantumEngine: build_basis, Molecule
    using QuantumEngine.SCF: SCF, KohnSham, KSBuilder, PackedJK, DirectJK, RestrictedReference, UnrestrictedReference, fock_builder, fock!,
        exact_exchange, on_iteration!, HartreeFock
    using QuantumEngine.DFT: DFT, AtomicGridSpec, build_grid, grid_level_spec
    using StrictModeTest: test_signatures
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    S, H = QuantumEngine.Integrals.overlap(bs), QuantumEngine.Integrals.core_hamiltonian(bs, mol)
    M = Matrix{Float64}
    V = Vector{Float64}
    T1, T2 = Tuple{M}, NTuple{2, M}
    sigs = Any[]
    # The builder with three workers is proved in `test/threads/ks_child.jl`.
    for (name, jk) in ((:pbe, PackedJK()), (:rhf, PackedJK()))
        m = KohnSham(spec(name), jk)
        b = fock_builder(m, RestrictedReference(), bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8)
        B, X, I = typeof(b), typeof(b.xc), typeof(b.hf)
        append!(
            sigs, Any[
                (fock!, (T1, B, T1, T1, Tuple{V})), (fock!, (T2, B, T2, T2, NTuple{2, V})),
                (SCF._fock!, (T1, I, T1, T1, Tuple{V}, Float64, X)), (SCF._fock!, (T2, I, T2, T2, NTuple{2, V}, Float64, X)),
                (SCF._xc!, (X, T2, Val{1})), (SCF._xc!, (X, T2, Val{2})), (SCF._add_xc!, (M, X, Int)),
                (SCF._xc_shares_memory, (M, X)), (SCF._close_xc, (X,)), (close, (B,)), (exact_exchange, (B,)),
                (on_iteration!, (B, M, M, Int)), (SCF._densities, (B,)), (SCF._ks_exchange, (Type{Float64}, typeof(m.spec))),
                (SCF._check_builder, (typeof(m), typeof(bs), Int, Int, Int)), (SCF._ks_builder, (I, X, Float64)),
            ]
        )
        close(b)
    end
    append!(
        sigs, Any[
            (SCF._ks_workers, (Int,)), (SCF._xc!, (Nothing, NTuple{2, M}, Val{1})), (SCF._add_xc!, (M, Nothing, Int)),
            (SCF._xc_shares_memory, (M, Nothing)), (SCF._close_xc, (Nothing,)),
            (SCF._jk!, (Tuple{M}, Tuple{M}, QuantumEngine.Integrals.PackedJKWorkspace{Float64}, Tuple{M}, Bool)),
            (SCF._jk!, (Tuple{M}, Tuple{M}, QuantumEngine.Integrals.PackedJKWorkspace{Float64}, Tuple{M})),
        ]
    )
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
    # A Hartree–Fock builder has no XC term, so no F can share memory with it. The call goes through a
    # `Ref` so that the method runs instead of being inlined away.
    @test !SCF._xc_shares_memory(zeros(2, 2), Ref{Any}(nothing)[])
end

# The method that holds the registry word as a value runs the energies of the typed `KohnSham` of the
# same word: the arithmetic is the typed kernel's, so the energy, the iteration count and the
# orbitals agree exactly, restricted and unrestricted, with the decorators and with RI.
@testitem "ks word: equals the typed method" setup = [Fixtures, KSCheck] begin
    using QuantumEngine: build_basis, SCF
    using QuantumEngine.System: Molecule
    using QuantumEngine.SCF: KohnSham, KohnShamWord, KOHN_SHAM_WORDS, run_scf, PackedJK, RIJK, WithField, WithHubbard
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference, RestrictedOpenReference, SCFOptions
    using StaticArrays: SVector
    water = Fixtures.water()
    cation = Molecule(water.atoms; charge = 1, multiplicity = 2)
    bs = build_basis(water, "sto-3g")
    bsc = build_basis(cation, "sto-3g")
    # One word of the LDA family and one hybrid GGA, restricted; then a decorated unrestricted run on RI.
    for name in (:lda, :b3lyp)
        i = findfirst(v -> SCF._val_symbol(v) === name, KOHN_SHAM_WORDS)
        typed = run_scf(RestrictedReference(), water, bs, KohnSham(spec(name), PackedJK()); options = OPTIONS)
        word = run_scf(RestrictedReference(), water, bs, KohnShamWord(i, PackedJK()); options = OPTIONS)
        @test word.energy == typed.energy
        @test word.iterations == typed.iterations
        @test word.mo_coefficients == typed.mo_coefficients
    end
    pbe = findfirst(v -> SCF._val_symbol(v) === :pbe, KOHN_SHAM_WORDS)
    aux = build_basis(cation, "def2-universal-jkfit")
    long = SCFOptions(energy_tol = 1.0e-10, max_iterations = 300)
    decorate(m) = WithField(WithHubbard(m, ["O" => 0.15]), SVector(0.0, 0.0, 0.01))
    typed = run_scf(UnrestrictedReference(), cation, bsc, decorate(KohnSham(spec(:pbe), RIJK(aux))); options = long)
    word = run_scf(UnrestrictedReference(), cation, bsc, decorate(KohnShamWord(pbe, RIJK(aux))); options = long)
    @test word.energy == typed.energy
    @test word.iterations == typed.iterations
    # A grid dictionary is held as one concrete type and gives the grid of the typed method.
    g = QuantumEngine.DFT.grid_level_spec(0)
    m = KohnShamWord(pbe, PackedJK(); grid = Dict(8 => g, 1 => g))
    @test m isa KohnShamWord{PackedJK} && m.grids == Dict(8 => g, 1 => g)
    @test_throws "grid dictionary with an entry for every element" KohnShamWord(pbe, PackedJK(); grid = Dict{Int, typeof(g)}())
    @test_throws "word index in 1:$(length(KOHN_SHAM_WORDS))" KohnShamWord(0, PackedJK())
    @test_throws "word index in 1:$(length(KOHN_SHAM_WORDS))" KohnShamWord(length(KOHN_SHAM_WORDS) + 1, PackedJK())
    b2plyp = findfirst(v -> SCF._val_symbol(v) === :b2plyp, KOHN_SHAM_WORDS)
    @test_throws "the functional b2plyp has a PT2 term" run_scf(RestrictedOpenReference(), cation, bsc, KohnShamWord(b2plyp, PackedJK()))
    # A word without a PT2 term runs the open-shell restricted reference, and the unrestricted run
    # under the oracle's stopping rule (`converge_all = false`) stops at the same iteration as the typed method.
    typed = run_scf(RestrictedOpenReference(), cation, bsc, KohnSham(spec(:pbe), PackedJK()); options = OPTIONS)
    word = run_scf(RestrictedOpenReference(), cation, bsc, KohnShamWord(pbe, PackedJK()); options = OPTIONS)
    @test word.energy ≈ typed.energy rtol = 1.0e-13
    @test word.iterations == typed.iterations
    oracle = SCFOptions(energy_tol = 1.0e-8, converge_all = false)
    typed = run_scf(UnrestrictedReference(), cation, bsc, KohnSham(spec(:pbe), PackedJK()); options = oracle)
    word = run_scf(UnrestrictedReference(), cation, bsc, KohnShamWord(pbe, PackedJK()); options = oracle)
    @test word.energy ≈ typed.energy rtol = 1.0e-13
    @test word.iterations == typed.iterations
    # Every registry word of the LDA and GGA families has a slot, and no other.
    families = Dict(w => spec(w).family for w in QuantumEngine.DFT.available_functionals())
    @test Set(SCF._val_symbol.(KOHN_SHAM_WORDS)) == Set(w for (w, f) in families if f in (:lda, :gga))
end

@testitem "ks word: signatures" tags = [:checks] setup = [Fixtures, KSCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: KohnShamWord, KOHN_SHAM_WORDS, PackedJK, RestrictedReference, fock_builder, fock!, exact_exchange
    using QuantumEngine.Integrals: overlap, core_hamiltonian
    using StrictMode, StrictModeTest
    using StrictModeTest: @test_noalloc
    StrictMode.assert_enabled()
    SCFm = QuantumEngine.SCF
    mol = Fixtures.water()
    bs = build_basis(mol, "sto-3g")
    S, H = overlap(bs), core_hamiltonian(bs, mol)
    M = Matrix{Float64}
    T1, T2 = Tuple{M}, NTuple{2, M}
    m = KohnShamWord(2, PackedJK())
    b = fock_builder(m, RestrictedReference(), bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8)
    B, X, I = typeof(b), typeof(b.xc), typeof(b.hf)
    W = typeof(KOHN_SHAM_WORDS)
    G = QuantumEngine.DFT.MolecularGrid{Float64}
    sigs = Any[
        (fock!, (T1, B, T1, T1, Tuple{Vector{Float64}})), (fock!, (T2, B, T2, T2, NTuple{2, Vector{Float64}})),
        (SCFm._xc!, (X, T2, Val{1})), (SCFm._xc!, (X, T2, Val{2})), (SCFm._add_xc!, (M, X, Int)),
        (SCFm._xc_shares_memory, (M, X)), (SCFm._close_xc, (X,)), (SCFm._park_xc, (X,)), (SCFm._unpark_xc, (X,)),
        (SCFm._xc_slot!, (typeof(b.xc.slots), Int, Int, T2, T2, Val{1})), (SCFm._xc_slot!, (typeof(b.xc.slots), Int, Int, T2, T2, Val{2})),
        (SCFm._check_builder, (typeof(m), typeof(bs), Int, Int, Int)), (SCFm._ks_builder, (I, X, Float64)),
        (SCFm._ks_sum_term, (I, G, typeof(bs), Int, Int)),
        (SCFm._word_slots, (W, Int, Int, G, typeof(bs), Int, Type{Float64})),
        (SCFm._word_exchange, (Type{Float64}, W, Int, Int)), (SCFm._word_pt2, (W, Int, Int)), (SCFm._word_name, (W, Int, Int)),
        (SCFm._word_index, (W, Symbol, Int)),
        (Core.kwcall, (NamedTuple{(:nworkers, :memory_limit_bytes), Tuple{Int, Int}}, typeof(fock_builder), typeof(m), RestrictedReference, typeof(bs), typeof(mol), M, M)),
        (SCFm._check_reference_method, (QuantumEngine.SCF.RestrictedOpenReference, typeof(m))),
    ]
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
    # The slot evaluation and the builder's `fock!` allocate nothing.
    noalloc = Any[
        (SCFm._xc_slot!, (typeof(b.xc.slots), Int, Int, T2, T2, Val{1})), (SCFm._xc_slot!, (typeof(b.xc.slots), Int, Int, T2, T2, Val{2})),
        (fock!, (T1, B, T1, T1, Tuple{Vector{Float64}})), (fock!, (T2, B, T2, T2, NTuple{2, Vector{Float64}})),
    ]
    @test all(f -> f.status === :pass, test_signatures(noalloc; guarantees = (:typestable, :noboxing, :noalloc)))
    n = bs.nao
    C = [sin(i * j) / (i + j) for i in 1:n, j in 1:5]
    F, P = (zeros(n, n),), (2 .* (C * C'),)
    @test (@test_noalloc fock!(F, b, P, (zeros(n, 0),), (zeros(0),))).xc isa Float64
    close(b)
end
