# The conversion of the methods of an input file: density functionals through the registry and the
# grid levels, functionals named by Libxc IDs, and the correlated methods.

@testitem "dft input: Kohn-Sham methods run" setup = [Fixtures, InputRef] begin
    using QuantumEngine.Input: MethodSpec, AutoReference, LDA, PBE, BLYP, PBE0, B3LYP
    using QuantumEngine.DFT: resolve_functional, grid_level_spec
    using QuantumEngine.SCF: KohnSham, PackedJK, run_scf, RestrictedReference
    # Every word of the input maps to its registry slot; water with pbe runs and equals the API run.
    SCFm = QuantumEngine.SCF
    for m in (LDA, PBE, BLYP, PBE0, B3LYP)
        word = Symbol(lowercase(String(Symbol(m))))
        i = SCFm._word_index(SCFm.KOHN_SHAM_WORDS, word, 1)
        @test SCFm._val_symbol(SCFm.KOHN_SHAM_WORDS[i]) === word
    end
    for (m, mol) in ((PBE, Fixtures.water()),)
        word = Symbol(lowercase(String(Symbol(m))))
        inp = mk(mol; basis = "sto-3g", method = MethodSpec(m, AutoReference, (0, 0), 0.0))
        s, _, _ = run_input(inp)
        mol = molecule(inp)
        bs = build_basis(mol, inp.basis)
        opt = QuantumEngine.SCF._input_options(Float64, inp, bs.nao, 1, 512_000_000, false)
        ks = KohnSham(resolve_functional(Val(word), Float64), PackedJK(); grid = grid_level_spec(1))
        direct = run_scf(RestrictedReference(), mol, bs, ks; options = opt)
        @test s.energy == direct.energy
    end
end

@testitem "dft input: meta-GGA is not built" setup = [Fixtures, InputRef] begin
    using QuantumEngine.Input: MethodSpec, AutoReference, TPSS
    inp = mk(Fixtures.h2(); basis = "sto-3g", method = MethodSpec(TPSS, AutoReference, (0, 0), 0.0))
    expect_section(() -> run_input(inp), "05-dft §meta-GGA")
    @test_throws "method tpss needs the meta-GGA path" run_input(inp)
end

# The double hybrids through the input: the summary's energy is the Kohn–Sham energy plus the PT2
# term of the Julia API on the same run, term for term (`==`: the arithmetic and the orbitals are
# those of the API's), and `correlation_energy` is that term.
@testitem "dft input: double hybrids run" setup = [Fixtures, InputRef] begin
    using QuantumEngine.Input: MethodSpec, AutoReference, B2PLYP, MPW2PLYP, DSD_PBEP86, Unrestricted
    using QuantumEngine.SCF: SCFResult, RestrictedReference
    using QuantumEngine.Correlation: frozen_core, ri_mo_integrals, double_hybrid_energy
    using QuantumEngine.Integrals: RIContext
    using QuantumEngine.DFT: resolve_functional
    water = Fixtures.water()
    for (m, ref, mol) in (
            (B2PLYP, AutoReference, water), (MPW2PLYP, AutoReference, water), (DSD_PBEP86, AutoReference, water),
            (B2PLYP, Unrestricted, Molecule(water.atoms; charge = 1, multiplicity = 2)),
        )
        word = Symbol(lowercase(String(Symbol(m))))
        s, r, log = run_input(mk(mol; basis = "sto-3g", method = MethodSpec(m, ref, (0, 0), 0.0)))
        bs = build_basis(mol, "sto-3g")
        ctx = RIContext(bs, build_basis(mol, "def2-universal-jkfit"))
        fc = frozen_core(mol)
        mo = if r isa SCFResult{RestrictedReference}
            ri_mo_integrals(ctx, r.mo_coefficients[1], r.n_alpha, bs.nao - r.n_alpha; frozen = fc)
        else
            (
                ri_mo_integrals(ctx, r.mo_coefficients[1], r.n_alpha, bs.nao - r.n_alpha; frozen = fc),
                ri_mo_integrals(ctx, r.mo_coefficients[2], r.n_beta, bs.nao - r.n_beta; frozen = fc),
            )
        end
        d = double_hybrid_energy(r, resolve_functional(Val(word)), mo; frozen = fc)
        @test s.correlation_energy == d.E_pt2
        @test s.energy == r.energy + d.E_pt2
        @test s.correlation_energy < 0
        @test occursin("aux_basis is not given", log)
    end
end

@testitem "dft input: MP2 runs on Hartree-Fock" setup = [Fixtures, InputRef] begin
    using QuantumEngine.Input: MethodSpec, AutoReference, Unrestricted, MP2, HF
    using QuantumEngine.SCF: SCFResult, RestrictedReference
    using QuantumEngine.Correlation: frozen_core, ri_mo_integrals, mp2
    using QuantumEngine.Integrals: RIContext
    water = Fixtures.water()
    for (mol, ref) in ((water, AutoReference), (Molecule(water.atoms; charge = 1, multiplicity = 2), Unrestricted))
        s, r, _ = run_input(mk(mol; basis = "sto-3g", method = MethodSpec(MP2, ref, (0, 0), 0.0), aux_basis = "def2-universal-jkfit"))
        h, hr, _ = run_input(mk(mol; basis = "sto-3g", method = MethodSpec(HF, ref, (0, 0), 0.0)))
        # MP2 runs the Hartree–Fock iteration of the HF input.
        @test r.energy == hr.energy
        bs = build_basis(mol, "sto-3g")
        ctx = RIContext(bs, build_basis(mol, "def2-universal-jkfit"))
        fc = frozen_core(mol)
        mo = if r isa SCFResult{RestrictedReference}
            ri_mo_integrals(ctx, r.mo_coefficients[1], r.n_alpha, bs.nao - r.n_alpha; frozen = fc)
        else
            (
                ri_mo_integrals(ctx, r.mo_coefficients[1], r.n_alpha, bs.nao - r.n_alpha; frozen = fc),
                ri_mo_integrals(ctx, r.mo_coefficients[2], r.n_beta, bs.nao - r.n_beta; frozen = fc),
            )
        end
        e = mp2(r, mo; frozen = fc)
        @test s.correlation_energy == e.E_os + e.E_ss
        @test s.correlation_energy ≈ e.E_corr rtol = 1.0e-14
        @test s.energy == r.energy + s.correlation_energy
        @test iszero(h.correlation_energy)
        @test h.energy == hr.energy
    end
end

@testitem "dft input: correlated methods refuse what they are not" setup = [Fixtures, InputRef] begin
    using QuantumEngine.Input: MethodSpec, AutoReference, RestrictedOpen, MP2, B2PLYP, HubbardU
    using StaticArrays: SVector
    water = Fixtures.water()
    cation = Molecule(water.atoms; charge = 1, multiplicity = 2)
    for m in (MP2, B2PLYP)
        word = lowercase(String(Symbol(m)))
        @test_throws "scf: method $(word) has a correlation energy, which needs a restricted or unrestricted reference" run_input(
            mk(cation; basis = "sto-3g", method = MethodSpec(m, RestrictedOpen, (0, 0), 0.0))
        )
        @test_throws "not defined with a Hubbard U or an electric field" run_input(
            mk(water; basis = "sto-3g", method = MethodSpec(m, AutoReference, (0, 0), 0.0), hubbard = [HubbardU("O", 4.0)])
        )
        @test_throws "not defined with a Hubbard U or an electric field" run_input(
            mk(water; basis = "sto-3g", method = MethodSpec(m, AutoReference, (0, 0), 0.0), electric_field = SVector(0.0, 0.0, 0.01))
        )
    end
end

@testitem "dft input: unavailable functionals" setup = [Fixtures, InputRef] begin
    using QuantumEngine: FunctionalUnavailable
    using QuantumEngine.Input: MethodSpec, AutoReference, SCAN, M06L, M062X, B97X_D, WB97M_V, PBE_VDW, B88_VDW,
        LIBXC_GGA, LIBXC_MGGA, LIBXC_HGGA, LIBXC_HMGGA
    messages = (
        (SCAN, "dft: method scan needs a registry entry (not scheduled in step 05)"),
        (M06L, "dft: method m06l needs a registry entry (not scheduled in step 05)"),
        (M062X, "dft: method m062x needs a registry entry (not scheduled in step 05)"),
        (B97X_D, "dft: method b97x_d needs range-separated exact exchange"),
        (WB97M_V, "dft: method wb97m_v needs range-separated exact exchange, the VV10 nonlocal term (not scheduled in step 05)"),
        (PBE_VDW, "dft: method pbe_vdw needs the vdW-DF nonlocal term"),
        (B88_VDW, "dft: method b88_vdw needs the vdW-DF nonlocal term"),
        (LIBXC_GGA, "dft: method libxc_gga needs a functional lookup by Libxc ID (not scheduled in step 05)"),
        (LIBXC_MGGA, "dft: method libxc_mgga needs a functional lookup by Libxc ID"),
        (LIBXC_HGGA, "dft: method libxc_hgga needs a functional lookup by Libxc ID"),
        (LIBXC_HMGGA, "dft: method libxc_hmgga needs a functional lookup by Libxc ID"),
    )
    for (m, msg) in messages
        inp = mk(Fixtures.h2(); basis = "sto-3g", method = MethodSpec(m, AutoReference, (1, 130), 0.25))
        @test_throws FunctionalUnavailable run_input(inp)
        @test_throws msg run_input(inp)
    end
end

@testitem "dft input: grid level" setup = [Fixtures, InputRef] begin
    using QuantumEngine.Input: MethodSpec, AutoReference, PBE
    pbe = MethodSpec(PBE, AutoReference, (0, 0), 0.0)
    for level in 0:2
        s, _, _ = run_input(mk(Fixtures.h2(); basis = "sto-3g", method = pbe, grid_level = level))
        @test s isa QuantumEngine.SCF.SCFSummary{Float64}
    end
    # Levels 3 and 4 are checked through the table, not run.
    @test all(l -> QuantumEngine.DFT.grid_level_spec(l) isa QuantumEngine.DFT.AtomicGridSpec, 0:4)
    for level in (-1, 5)
        @test_throws ArgumentError("dft: grid level $(level) is not defined; the levels are 0, 1, 2, 3 and 4") run_input(
            mk(Fixtures.h2(); basis = "sto-3g", method = pbe, grid_level = level)
        )
    end
    # Hartree–Fock has no grid: its grid level is not read.
    s, _, _ = run_input(mk(Fixtures.h2(); basis = "sto-3g", grid_level = 5))
    @test s isa QuantumEngine.SCF.SCFSummary{Float64}
end

@testitem "dft input: correlated methods" setup = [Fixtures, InputRef] begin
    using QuantumEngine.Input: MethodSpec, AutoReference, MP2_F12, BWS2, DLPNO_MP2, CCSD, CCSD_T, CCSD_F12,
        CCSD_T_F12, RPA, EOM_CCSD, CASSCF, PWDFT
    run(m) = run_input(mk(Fixtures.h2(); basis = "sto-3g", method = MethodSpec(m, AutoReference, (0, 0), 0.0)))
    for m in (MP2_F12, BWS2, DLPNO_MP2, CCSD, CCSD_T, CCSD_F12, CCSD_T_F12, RPA, EOM_CCSD, CASSCF)
        expect_section(() -> run(m), "09-post-hf")
        @test_throws "method $(lowercase(String(Symbol(m)))) is requested" run(m)
    end
    expect_section(() -> run(PWDFT), "15-planewaves")
end

@testitem "dft input: signatures" begin
    using QuantumEngine.Input: InputFile, MethodKind
    using StrictMode, StrictModeTest
    StrictMode.assert_enabled()
    SCFm = QuantumEngine.SCF
    sigs = [
        (SCFm._check_method_built, (InputFile,)),
        (SCFm._check_input_built, (InputFile,)),
        (SCFm._method_word, (MethodKind,)),
        (SCFm._run_family, (QuantumEngine.DFT.XCSpec{Nothing},)),
        (SCFm._run_family, (typeof(QuantumEngine.DFT.resolve_functional(Val(:pbe))),)),
        (SCFm._pt2_fractions, (InputFile,)),
        (SCFm._check_correlated, (InputFile, Symbol)),
    ]
    Mol = QuantumEngine.System.Molecule{Float64, Vector{QuantumEngine.System.Atom{Float64}}}
    BS(T) = QuantumEngine.Basis.BasisSet{T}
    R(T) = SCFm.SCFResult{SCFm.RestrictedReference, 1, T}
    U(T) = SCFm.SCFResult{SCFm.UnrestrictedReference, 2, T}
    push!(sigs, (SCFm.correlation_energy, (R(Float64), NTuple{2, Float64}, Mol, BS(Float64), BS(Float64), Int)))
    push!(sigs, (SCFm.correlation_energy, (U(Float64), NTuple{2, Float64}, Mol, BS(Float64), BS(Float64), Int)))
    push!(sigs, (SCFm.correlation_energy, (R(Float32), NTuple{2, Float64}, Mol, BS(Float32), BS(Float32), Int)))
    Lg = typeof(QuantumEngine.IO.Logger(devnull, devnull; verbosity = QuantumEngine.IO.Silent))
    Cancel = Base.Threads.Atomic{Bool}
    f = _ -> nothing
    F = typeof(f)
    SG(N, T) = SCFm.StartGuess{N, T}
    push!(sigs, (SCFm._word_index, (typeof(SCFm.KOHN_SHAM_WORDS), Symbol, Int)))
    push!(sigs, (SCFm._input_hubbard, (InputFile, Mol, BS(Float64), Lg)), (SCFm._input_field, (InputFile, Lg)))
    for Rf in (SCFm.RestrictedReference, SCFm.UnrestrictedReference, SCFm.RestrictedOpenReference)
        push!(sigs, (SCFm._input_guess, (InputFile, Rf, Mol, BS(Float64), Lg, Bool)))
    end
    push!(sigs, (SCFm._input_plan, (InputFile, Mol, BS(Float64), Lg, Bool)))
    push!(sigs, (SCFm._pt2_term, (U(Float64), NTuple{2, Float64}, Mol, BS(Float64), BS(Float64), Int)))
    # `_stage_reference` reaches every stage below it; the path, leaf and run are listed for one reference.
    Opt = SCFm.SCFOptions{Float64}
    push!(sigs, (SCFm._stage_reference, (F, SCFm._InputPlan{Float64}, InputFile, Mol, BS(Float64), Lg, Opt, Cancel)))
    push!(sigs, (SCFm._stage_path, (F, SCFm.UnrestrictedReference, SG(2, Float64), SCFm._InputPlan{Float64}, InputFile, Mol, BS(Float64), Lg, Opt, Cancel)))
    push!(sigs, (SCFm._stage_leaf, (F, SCFm.UnrestrictedReference, SCFm.PackedJK, SG(2, Float64), SCFm._InputPlan{Float64}, Mol, BS(Float64), Lg, Opt, Cancel)))
    decorated = typeof(SCFm.WithField(SCFm.WithHubbard(SCFm.HartreeFock(SCFm.PackedJK()), Pair{String, Float64}[]), zero(SCFm.SVector{3, Float64})))
    push!(sigs, (SCFm._stage_run, (F, SCFm.RestrictedReference, decorated, SG(1, Float64), Mol, BS(Float64), Lg, Opt, Cancel)))
    @test all(r -> r.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
end
