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

# Level-1 grids against the oracle's captures, converged to 1e-10 (the oracle's captures to 1e-12).
# The oracle's Lebedev tables are exact to rounding, so no table split applies. The LDA runs agree to
# rounding; the gradient-corrected runs differ by the measured residuals below. Each bound is twice
# its measured |E_QE - E_oracle| (water: lda 2.0e-13, pbe 1.53e-6, blyp 8.8e-7, b3lyp 6.0e-7, pbe0
# 1.50e-6; o2 triplet: pbe 1.47e-5, b3lyp 2.92e-5; H atom pbe 1.25e-9), and 1e-11 for lda.
@testitem "ks: oracle captures" setup = [Fixtures, KSCheck, OracleHarness] begin
    using QuantumEngine: build_basis, Molecule, Atom
    using QuantumEngine.SCF: PackedJK
    h = Molecule([Atom("H", [0.0, 0.0, 0.0])]; multiplicity = 2)
    for (mol, name, case, bound) in (
            (Fixtures.water(), :lda, "water_lda_631g_1e12", 1.0e-11), (Fixtures.water(), :pbe, "water_pbe_631g_1e12", 3.1e-6),
            (Fixtures.water(), :blyp, "water_blyp_631g_1e12", 1.8e-6), (Fixtures.water(), :b3lyp, "water_b3lyp_631g_1e12", 1.3e-6),
            (Fixtures.water(), :pbe0, "water_pbe0_631g_1e12", 3.0e-6), (Fixtures.o2_triplet(), :pbe, "o2_pbe_631g_1e10", 3.0e-5),
            (Fixtures.o2_triplet(), :b3lyp, "o2_b3lyp_631g_1e10", 5.9e-5), (h, :pbe, "h_pbe_631g_1e10", 2.6e-9),
        )
        r = ks_run(mol, name, PackedJK())
        d = r.energy - OracleHarness.reference(case, "total_energy")
        println("ks: $case, $(r.iterations) iterations, E_QE - E_oracle = $d")
        @test abs(d) <= bound
    end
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
    @test_throws "scf: the exchange-correlation potential supports the families lda and gga, not mgga (method tpss)" build(KohnSham(spec(:tpss), PackedJK()))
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
    for (name, jk, w) in ((:pbe, PackedJK(), 1), (:pbe, DirectJK(), 3), (:rhf, PackedJK(), 1))
        m = KohnSham(spec(name), jk)
        b = fock_builder(m, RestrictedReference(), bs, mol, S, H; nworkers = w, memory_limit_bytes = 10^8)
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
            (SCF._jk!, (Tuple{M}, Tuple{M}, QuantumEngine.Integrals.PackedERI{Float64}, Tuple{M}, Bool)),
        ]
    )
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
end
