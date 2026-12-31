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
    using QuantumEngine.SCF: KSBuilder, AbstractFockBuilder, fock_builder, KohnSham, PackedJK, RestrictedReference, UnrestrictedReference, on_iteration!
    using TypeContracts
    mol = Fixtures.water()
    bs, S, H = setup(mol)
    for ref in (RestrictedReference(), UnrestrictedReference()), name in (:pbe, :rhf)
        b = fock_builder(KohnSham(spec(name), PackedJK()), ref, bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8)
        B = typeof(b)
        @test B <: KSBuilder{Float64}
        @test B <: AbstractFockBuilder{Float64}
        @test implements(B, AbstractFockBuilder)
        @test isnothing(on_iteration!(b, zeros(0, 0), zeros(0, 0), 1))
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
    @test_throws "dft: nworkers must be at least 1, got 0" SCF._ks_xc(spec(:pbe), hf, grid, bs, 0, nothing, 2^31)
    b = build(KohnSham(spec(:pbe), PackedJK()))
    n = bs.nao
    P = (zeros(n, n),)
    # F sharing memory with the potential buffer.
    @test_throws "scf: fock! needs F that shares no memory" fock!((b.xc.V[1],), b, P, (zeros(n, 0),), (zeros(0),))
    close(b)
end

# Four workers split into the pool of the exchange-correlation term and the pool of J and K.
@testitem "ks: threads" setup = [ThreadSections] begin
    @test ThreadSections.passed("ks: threads")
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
    # The d shell of O carries the U.
    bsd = build_basis(cation, "6-31g*")
    decorate(m) = WithField(WithHubbard(m, ["O" => 0.15]), SVector(0.0, 0.0, 0.01))
    typed = run_scf(UnrestrictedReference(), cation, bsd, decorate(KohnSham(spec(:pbe), RIJK(aux))); options = long)
    word = run_scf(UnrestrictedReference(), cation, bsd, decorate(KohnShamWord(pbe, RIJK(aux))); options = long)
    @test word.energy == typed.energy
    @test !iszero(word.energy_components.hubbard)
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
    # Every registry word of the LDA, GGA and meta-GGA families has a slot, and no other.
    families = Dict(w => spec(w).family for w in QuantumEngine.DFT.available_functionals())
    @test Set(SCF._val_symbol.(KOHN_SHAM_WORDS)) == Set(w for (w, f) in families if f in (:lda, :gga, :mgga))
end

# A double hybrid as a registry word on H2/STO-3G: the word's PT2 fractions are the typed functional's, the
# restricted and unrestricted references add the density-fitted PT2 energy, and an open-shell restricted
# reference refuses the PT2 term.
@testitem "ks word: double hybrid on h2" setup = [Fixtures, KSCheck] begin
    using QuantumEngine: build_basis, SCF
    using QuantumEngine.System: Molecule, Atom
    using QuantumEngine.Errors: NotImplemented
    using QuantumEngine.DFT: pt2
    using QuantumEngine.SCF: KohnShamWord, KOHN_SHAM_WORDS, run_scf, PackedJK, correlation_energy
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference, RestrictedOpenReference
    mol = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 1.4])])
    bs = build_basis(mol, "sto-3g")
    aux = build_basis(mol, "def2-universal-jkfit")
    i = findfirst(v -> SCF._val_symbol(v) === :b2plyp, KOHN_SHAM_WORDS)
    c = SCF._word_pt2(KOHN_SHAM_WORDS, i, 1)
    @test c == map(Float64, pt2(KSCheck.spec(:b2plyp)))
    for ref in (RestrictedReference(), UnrestrictedReference())
        r = run_scf(ref, mol, bs, KohnShamWord(i, PackedJK()); options = KSCheck.OPTIONS)
        @test r.iterations > 0
        @test correlation_energy(r, c, mol, bs, aux, 1) < 0
    end
    @test_throws NotImplemented run_scf(RestrictedOpenReference(), mol, bs, KohnShamWord(i, PackedJK()); options = KSCheck.OPTIONS)
end

@testitem "ks: constructors hold the StrictMode policy" tags = [:checks] begin
    using QuantumEngine.SCF: KohnSham, KohnShamWord, PackedJK
    using QuantumEngine.DFT: AtomicGridSpec, resolve_functional
    using StrictModeTest: test_signatures
    sigs = Any[(KohnShamWord, (Int, PackedJK))]
    for G in (AtomicGridSpec, Dict{Int, AtomicGridSpec})
        push!(sigs, (Core.kwcall, (NamedTuple{(:grid,), Tuple{G}}, Type{KohnShamWord}, Int, PackedJK)))
    end
    for name in (:pbe, :b3lyp, :tpss)
        S = typeof(resolve_functional(Val(name), Float64))
        push!(sigs, (KohnSham, (S, PackedJK)))
        for G in (AtomicGridSpec, Dict{Int, AtomicGridSpec})
            push!(sigs, (Core.kwcall, (NamedTuple{(:grid,), Tuple{G}}, Type{KohnSham}, S, PackedJK)))
        end
    end
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
end

@testitem "ks word: signatures" tags = [:checks] setup = [Fixtures, KSCheck, HostDevices] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: DFT, XCWorkspace, build_grid, grid_level_spec, resolve_functional, xc_energy_potential!
    using QuantumEngine.SCF: SCF, HartreeFock, KohnShamWord, KOHN_SHAM_WORDS, PackedJK, DirectJK, RIJ, RIJK, RIK, RestrictedReference, fock_builder, fock!
    using QuantumEngine.Integrals: Integrals, MDEngine, JKWorkspace, RIContext, boys!, overlap, core_hamiltonian, coulomb!, exchange!, ri_coulomb!, ri_exchange!
    using LinearAlgebra: Symmetric, eigen
    using StrictMode, StrictModeTest
    StrictMode.assert_enabled()
    mol = Fixtures.water()
    bs, aux = build_basis(mol, "sto-3g"), build_basis(mol, "def2-universal-jkfit")
    S, H = overlap(bs), core_hamiltonian(bs, mol)
    M, V = Matrix{Float64}, Vector{Float64}
    T1, T2 = Tuple{M}, NTuple{2, M}
    m = KohnShamWord(2, PackedJK())
    builder(method; nworkers = 1, kw...) = fock_builder(method, RestrictedReference(), bs, mol, S, H; nworkers, memory_limit_bytes = 10^8, kw...)
    b, h = builder(m), builder(HartreeFock(PackedJK()))
    KS, HF, X = typeof(b), typeof(h), typeof(b.xc)
    @test typeof(b.hf) === HF
    # The two-density `fock!` of the Kohn-Sham builder is the representative of its class in the StrictMode scan (`strict/check.jl`), which proves it.
    whole = Any[(fock!, (T, B, T, T, NTuple{N, V})) for (B, N, T) in ((KS, 1, T1), (HF, 1, T1), (HF, 2, T2))]
    built = (Core.kwcall, (NamedTuple{(:nworkers, :memory_limit_bytes), Tuple{Int, Int}}, typeof(fock_builder), typeof(m), RestrictedReference, typeof(bs), typeof(mol), M, M))
    @test all(f -> f.status === :pass, test_signatures([whole; built]; guarantees = (:typestable, :noboxing)))
    close(b)
    close(h)

    # `:noalloc` in three parts. A builder may hold a device, and the wait for one runs Julia's event loop, whose callbacks may
    # allocate, so AllocCheck cannot prove a function that has the branch to it. It proves every other `!` function that these call,
    # and the scan and the counted bytes below judge the functions with the branch.
    branch = (:fock!, :_xc!, :_fock!, :_two_electron!, :_fitted_two_electron!, :_coulomb!, :_exchange!, :_fitted_exchange!)
    E = MDEngine{Float64, typeof(boys!)}
    proven = Any[
        (SCF._add_xc!, (M, X, Int)), (SCF._add_xc!, (M, Nothing, Int)), (SCF._mirror_lower!, (M,)),
        (SCF._exact_jk!, (HF, T1, T1, T1, Bool)), (SCF._exact_jk!, (HF, T2, T2, T2, Bool)),
        (SCF._density_sum!, (HF, Val{1})), (SCF._density_sum!, (HF, Val{2})), (SCF._occupied_columns!, (M, M, V, Int, Int)),
        (ri_coulomb!, (M, RIContext{Float64, E}, M)), (ri_exchange!, (M, RIContext{Float64, E}, typeof(view(zeros(1, 1), :, 1:1)))),
        (coulomb!, (M, JKWorkspace{Float64, E}, E, M)), (exchange!, (M, JKWorkspace{Float64, E}, E, M)),
    ]
    @test all(f -> f.status === :pass, test_signatures(proven; guarantees = (:noalloc,)))
    # The two lists are the `!` functions that the source of those with the branch calls.
    named(ex) = ex isa Expr && ex.head === :call && ex.args[1] isa Symbol ? ex.args[1] : nothing
    function calls!(found, ex)
        ex isa Expr || return found
        name = named(ex)
        name in (nothing, :!) || endswith(string(name), "!") && push!(found, name)
        foreach(a -> calls!(found, a), ex.args)
        return found
    end
    signature(ex) = ex isa Expr && ex.head in (:where, :(::)) ? signature(ex.args[1]) : ex
    called = Set{Symbol}()
    for file in ("fock.jl", "kohn_sham.jl"), ex in Meta.parseall(read(joinpath(pkgdir(QuantumEngine), "src", "scf", file), String)).args
        ex isa Expr && ex.head === :macrocall && (ex = last(ex.args))
        ex isa Expr && ex.head === :function && named(signature(ex.args[1])) in branch && calls!(called, ex.args[2])
    end
    @test setdiff(called, branch) == Set(nameof(first(s)) for s in proven)

    # The same for the exchange-correlation potential, whose workspace may hold a device too.
    grid = build_grid(mol, bs, grid_level_spec(0))
    workspace(nworkers) = XCWorkspace(resolve_functional(Val(:pbe), Float64), grid, bs; nworkers)
    ws = workspace(1)
    W, J = typeof(ws.job.workers), typeof(ws.job)
    branch_xc = (:xc_energy_potential!, :_evaluate!, :_run_job!)
    proven_xc = Any[
        (DFT._copy_through_axes!, (M, M)), (DFT.chunk!, (J, Int, Int)), (DFT._run_workers!, (Integrals.ChunkWorkers{J}, J, Int)),
        (DFT._reduce_potential!, (M, W, Val{:V})), (DFT._reduce_potential!, (M, W, Val{:Vβ})),
    ]
    @test all(f -> f.status === :pass, test_signatures(proven_xc; guarantees = (:noalloc,)))
    called_xc = Set{Symbol}()
    for ex in Meta.parseall(read(joinpath(pkgdir(QuantumEngine), "src", "dft", "xc.jl"), String)).args
        ex isa Expr && ex.head === :macrocall && (ex = last(ex.args))
        ex isa Expr && ex.head === :function && named(signature(ex.args[1])) in branch_xc && calls!(called_xc, ex.args[2])
    end
    @test setdiff(called_xc, branch_xc) == Set([(nameof(first(s)) for s in proven_xc)..., :_claim!, :_release!, :_run_claimed!])
    # One closed-shell and one spin-polarized evaluation, without a device and with one on the host.
    Pw = fill(0.1, bs.nao, bs.nao)
    potential!(ws, Vs, Ps) = xc_energy_potential!(Vs..., ws, Ps...)
    xc_bytes(f!::G, ws, Vs, Ps) where {G} = minimum(_ -> (@allocated f!(ws, Vs, Ps)), 1:5)
    both(f!, ws) = [(f!(ws, x...); xc_bytes(f!, ws, x...)) for x in (((zero(Pw),), (Pw,)), ((zero(Pw), zero(Pw)), (Pw, Pw)))]
    for w in (ws, workspace(2))
        @test both(potential!, w) == [0, 0]
        close(w)
    end
    ws = add_device!(workspace(2), grid, bs)
    both(potential!, ws)
    xjob, xhost = XCHostDevice(grid, bs, Int[], :density), only(ws.job.device).channel.host
    xwork(phase) = (Integrals.device_work(xjob, xhost, phase); minimum(_ -> (@allocated Integrals.device_work(xjob, xhost, phase)), 1:5))
    spent = [xwork(DFT.XC_DENSITY) + xwork(DFT.XC_POTENTIAL), xwork(DFT.XC_DENSITY_SPIN) + xwork(DFT.XC_POTENTIAL_SPIN)]
    @test both(potential!, ws) == spent
    leaky_potential!(ws, Vs, Ps) = potential!(ws, Vs, map(copy, Ps))
    @test all(>(0), both(leaky_potential!, ws) .- spent)
    close(ws)
    judged = audit(DFT; sweep = true, guarantees = (:typestable, :noboxing, :noalloc), only = Regex("^(" * join(branch_xc, "|") * ")\$"), dispatch_suggest = false)
    @test all(f -> f.status === :pass, judged)
    @test Set(branch_xc) ⊆ Set(Symbol(f.func) for f in judged if f.guarantee === :noalloc)

    C = eigen(Symmetric(H), Symmetric(S)).vectors
    P = 2 .* C[:, 1:5] * C[:, 1:5]'
    full = [k <= 5 ? 2.0 : 0.0 for k in axes(C, 2)]
    one = ((zero(P),), (P,), (C,), (full,))
    two = ((zero(P), zero(P)), (P ./ 2, P ./ 2), (C, C), (full ./ 2, full ./ 2))
    bytes(f!::G, F, b, P, C, occ) where {G} = minimum(_ -> (@allocated f!(F, b, P, C, occ)), 1:5)
    counted(f!, b) = (f!(one[1], b, one[2:4]...); [bytes(f!, x[1], b, x[2:4]...) for x in (one, two)])
    for method in (HartreeFock.((PackedJK(), DirectJK(), RIJ(aux), RIJK(aux), RIK(aux)))..., m, KohnShamWord(2, RIJK(aux))), nworkers in (1, 2)
        b = builder(method; nworkers)
        @test counted(fock!, b) == [0, 0]
        close(b)
    end
    # With a device task on the host, the bytes are those of its work.
    d = builder(HartreeFock(RIJK(aux)); backend = HostBackend())
    counted(fock!, d)
    job, host = FittedHostDevice(d.ctx[1]), only(d.device).channel.host
    work(phase) = (Integrals.device_work(job, host, phase); minimum(_ -> (@allocated Integrals.device_work(job, host, phase)), 1:5))
    J, K = work(Integrals._RI_COULOMB), work(Integrals._RI_COULOMB + 5)
    @test counted(fock!, d) == [J + K, J + 2 * K]

    # One allocation in the caller's own body is seen.
    leaky_fock!(F, b, P, C, occ) = fock!(F, b, map(copy, P), C, occ)
    @test all(>(0), counted(leaky_fock!, d) .- [J + K, J + 2 * K])
    close(d)

    findings = audit(SCF; sweep = true, guarantees = (:typestable, :noboxing, :noalloc), only = Regex("^(" * join(branch, "|") * ")\$"), dispatch_suggest = false)
    @test all(f -> f.status === :pass, findings)
    @test Set(branch) ⊆ Set(Symbol(f.func) for f in findings if f.guarantee === :noalloc)
end

# A word number past the end of the registry is refused with the same message by every lookup.
@testitem "ks word: an unknown word is refused" begin
    using QuantumEngine.SCF: _word_name, _word_pt2
    @test_throws "scf: no Kohn–Sham word 3" _word_name((), 3, 1)
    @test_throws "scf: no Kohn–Sham word 3" _word_pt2((), 3, 1)
end
