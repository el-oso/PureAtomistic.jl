# The conversion of the methods of an input file: density functionals through the registry and the
# grid levels, functionals named by Libxc IDs, and the correlated methods.

@testitem "dft input: methods resolve in the registry" setup = [Fixtures, InputRef] begin
    using QuantumEngine.Input: MethodSpec, AutoReference, LDA, PBE, BLYP, TPSS, PBE0, B3LYP, B2PLYP, MPW2PLYP, DSD_PBEP86
    using QuantumEngine.DFT: available_functionals
    for m in (LDA, PBE, BLYP, TPSS, PBE0, B3LYP, B2PLYP, MPW2PLYP, DSD_PBEP86)
        word = Symbol(lowercase(String(Symbol(m))))
        @test word in available_functionals()
        inp = mk(Fixtures.h2(); basis = "sto-3g", method = MethodSpec(m, AutoReference, (0, 0), 0.0))
        expect_section(() -> run_input(inp), "05-dft")
        @test_throws "method $(word) needs the Kohn–Sham builder" run_input(inp)
    end
end

@testitem "dft input: unavailable functionals" setup = [Fixtures, InputRef] begin
    using QuantumEngine: FunctionalUnavailable
    using QuantumEngine.Input: MethodSpec, AutoReference, SCAN, M06L, M062X, B97X_D, WB97M_V, PBE_VDW, B88_VDW,
        LIBXC_GGA, LIBXC_MGGA, LIBXC_HGGA, LIBXC_HMGGA
    messages = (
        (SCAN, "dft: method scan needs the meta-GGA path"),
        (M06L, "dft: method m06l needs the meta-GGA path"),
        (M062X, "dft: method m062x needs the meta-GGA path"),
        (B97X_D, "dft: method b97x_d needs range-separated exact exchange"),
        (WB97M_V, "dft: method wb97m_v needs the meta-GGA path"),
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
    for level in 0:4
        expect_section(() -> run_input(mk(Fixtures.h2(); basis = "sto-3g", method = pbe, grid_level = level)), "05-dft")
    end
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
    using QuantumEngine.Input: MethodSpec, AutoReference, MP2, MP2_F12, BWS2, DLPNO_MP2, CCSD, CCSD_T, CCSD_F12,
        CCSD_T_F12, RPA, EOM_CCSD, CASSCF, PWDFT
    run(m) = run_input(mk(Fixtures.h2(); basis = "sto-3g", method = MethodSpec(m, AutoReference, (0, 0), 0.0)))
    expect_section(() -> run(MP2), "05-dft")
    @test_throws "method mp2 needs RI-MP2" run(MP2)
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
        (SCFm._no_spec, (QuantumEngine.DFT.XCSpec{Nothing},)),
    ]
    @test (test_signatures(sigs; guarantees = (:typestable, :noboxing)); true)
end
