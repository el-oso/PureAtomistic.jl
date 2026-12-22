# The parity harness against the stored oracle outputs in `captured/` and the stored values in
# `references.toml`. These items need no oracle binary.

# `==`: the printed decimal is parsed, and capture.jl stored the same parse.
@testitem "harness: parses the stored water PBE log" setup = [OracleHarness] begin
    using .OracleHarness: captured, total_energy, reference
    @test total_energy(read(captured("water_pbe_631g.log"), String)) == reference("water_pbe_631g", "total_energy")
    @test occursin(r"^[0-9a-f]{40}$", OracleHarness.references()["meta"]["oracle_commit"])
end

# The literals are the oracle's printed 12-decimal total energies of these cases, as its logs in
# `captured/` show them, written out by hand so that a change to a stored log or to the parser
# fails; both sides parse the same decimal, so `==`.
@testitem "harness: captured energies equal the oracle's printed values" setup = [OracleHarness] begin
    using .OracleHarness: captured, total_energy
    energy(case) = total_energy(read(captured(case * ".log"), String))
    @test energy("water_pbe_631g") == -76.298104171112  # water PBE/6-31G
    @test energy("water_rhf_631g") == -75.983974465724  # water RHF/6-31G
    @test energy("o2_uhf_631g") == -149.545553663739   # O2 triplet UHF/6-31G
end

@testitem "harness: the other reference energies" setup = [OracleHarness] begin
    using .OracleHarness: captured, total_energy, reference
    for case in ("water_rhf_631g", "o2_uhf_631g")
        @test total_energy(read(captured(case * ".log"), String)) == reference(case, "total_energy")
    end
end

@testitem "harness: case inputs parse strictly" setup = [OracleHarness] begin
    using QuantumEngine
    using QuantumEngine.Input
    names = OracleHarness.case_names()
    @test names == sort(
        [
            "water_pbe_631g", "water_rhf_631g", "water_mp2", "water_ccsd", "h2_opt", "water_optfreq",
            "o2_uhf_631g", "h2_qtaim", "fallback_self_check",
            "h2_rhf_sto3g_1e10", "h2_rhf_sto3g_1e12", "o2_uhf_631g_1e10", "o2_uhf_631g_1e12",
            "water_rhf_sto3g_1e10", "water_rhf_sto3g_1e12", "water_rhf_631g_1e12", "water_rhf_631g_charges_1e10",
            "water_rij_631g_universal_1e10", "water_rij_631g_universal_1e12",
            "water_rij_631g_svpjkfit_1e10", "water_rij_631g_svpjkfit_1e12",
            "water_rhf_631g_1e8", "water_rij_631g_universal_1e8", "water_rij_631g_svpjkfit_1e8",
            "water_rijk_631g_universal_1e10", "water_rijk_631g_universal_1e12",
            "water_rhf_631g_field_1e10", "water_rhf_631g_field_1e12",
            "benzene_rhf_631g", "benzene_rhf_631g_1e10",
            "o2_uhf_631gs_hubbard_1e10", "o2_uhf_631gs_hubbard_1e12",
            "water_rhf_631gs_hubbard_1e10", "water_rhf_631gs_hubbard_1e12",
            "benzene_b3lyp_631g_1e10", "benzene_b3lyp_631g_1e12", "benzene_pbe_631g_1e10",
            "benzene_pbe_631g_1e12", "h_pbe_631g_1e10", "h_pbe_631g_1e12",
            "o2_b3lyp_631g_1e10", "o2_b3lyp_631g_1e8", "o2_pbe_631g_1e10",
            "o2_pbe_631g_1e8", "o2_ump2_631g", "water_b2plyp_631g_1e10",
            "water_b2plyp_631g_1e12", "water_b3lyp_631g_1e10", "water_b3lyp_631g_1e12",
            "water_blyp_631g_1e10", "water_blyp_631g_1e12", "water_dsdpbep86_631g_1e10",
            "water_dsdpbep86_631g_1e12", "water_lda_631g_1e10", "water_lda_631g_1e12",
            "water_mp2_631g", "water_mpw2plyp_631g_1e10", "water_mpw2plyp_631g_1e12",
            "water_pbe0_631g_1e10", "water_pbe0_631g_1e12", "water_pbe_631g_1e12",
            "water_pbe_631g_g0_1e10", "water_pbe_631g_g0_1e12", "water_pbe_631g_g2_1e10",
            "water_pbe_631g_g2_1e12", "water_pbe_631g_g3_1e10", "water_pbe_631g_g3_1e12",
            "water_pbe_631g_g4_1e10", "water_pbe_631g_g4_1e12", "water_tpss_631g_1e10",
            "water_tpss_631g_1e12", "water_pbe_631g_opt_1e10",
            "h2_freeze_atom_opt", "h2_freeze_bond_opt", "water_freeze_angle_opt", "h3_neb_sto3g", "h3_ts_sto3g", "h3_irc_sto3g",
            "h2_rhf_sto3g_freq", "water_rhf_sto3g_freq", "water_rhf_sto3g_spectroscopy",
            "water_rhf_631g_pcm_1e10", "water_rhf_631g_pcm302_1e10", "oh_uhf_631g_pcm_1e10", "water_pbe_631g_pcm_1e10",
            "water_rhf_631g_smd_1e10", "water_rhf_sto3g_pcm_freq", "water_rhf_631g_aimqb", "benzene_rhf_sto3g_aimqb",
            "water_dimer_rhf_sto3g_aimqb", "water_dimer_rhf_sto3g_bsse_1e10", "water_rhf_631g_cube",
            "water_rpa_631g", "water_ccsd_1e10", "water_bws2_631g", "o2_bws2_631g", "h2_mp2_631g_opt", "water_tda_lda_sto3g",
            "water_tda_pbe0_631g", "water_rpa_lda_sto3g", "o2_sf_631g", "water_pbe_631g_spectroscopy",
        ]
    )
    @testset "$case" for case in names
        t = OracleHarness.case_table(case)
        p = parse_inp(OracleHarness.case_input(case); source = case * ".inp")
        @test p isa ParsedInput && isempty(p.warnings)
        @test t["source"] isa String && !isempty(t["source"])
        # Every compared quantity's extractor is listed.
        @test all(OracleHarness.quantity_extractor(k) in t["extract"] for k in OracleHarness.captured_quantities(case))
    end
    # The derived inputs carry what their source line says.
    method(case) = parse_inp(OracleHarness.case_input(case)).input.method
    @test method("water_pbe_631g").kind == PBE
    @test parse_inp(OracleHarness.case_input("water_pbe_631g")).input.export_molden
    @test method("water_rhf_631g") == MethodSpec(HF, Restricted, (0, 0), 0.0)
    @test method("o2_uhf_631g") == MethodSpec(HF, Unrestricted, (0, 0), 0.0)
    @test parse_inp(OracleHarness.case_input("o2_uhf_631g")).input.basis == "6-31g"
    @test parse_inp(OracleHarness.case_input("h2_qtaim")).input.run_mode == QTAIM
    @test method("fallback_self_check") == MethodSpec(HF, Restricted, (0, 0), 0.0)
    @test parse_inp(OracleHarness.case_input("fallback_self_check")).input.basis == "6-31g*"
    @test OracleHarness.case_table("fallback_self_check")["fallback"] === true
    # A fallback case also stores the energy of its run without basis files.
    @test OracleHarness.captured_quantities("fallback_self_check") == ["fallback_total_energy", "total_energy"]
    @test OracleHarness.quantity_extractor("fallback_total_energy") == "total_energy"
    # The density analyses come from the `aimext` and `aimqb` commands; every other case is a `run`.
    @test [OracleHarness.case_command(c) for c in names] == [c == "h2_qtaim" ? "aimext" : endswith(c, "_aimqb") ? "aimqb" : "run" for c in names]
    @test OracleHarness.case_args("water_rhf_631g_aimqb") == ["--resolution", "0.15"] && isempty(OracleHarness.case_args("h2_qtaim"))
    @test !any(OracleHarness.writes_log, ("aimext", "aimint", "aimqb")) && OracleHarness.writes_log("run")
end

@testitem "harness: references.toml is in the writer's form" setup = [OracleHarness] begin
    text = read(OracleHarness.REFERENCES, String)
    @test sprint(OracleHarness.write_references, OracleHarness.references()) == text
end

@testitem "harness: extractors" setup = [OracleHarness, Fixtures] begin
    using QuantumEngine.IO: fmt_fixed
    using .OracleHarness: captured, reference, reference_vector
    log(case) = read(captured(case * ".log"), String)
    steps = OracleHarness.opt_steps(log("h2_opt"))
    @test !isempty(steps)
    # The steps are numbered consecutively, and the last energy is the one printed
    # (`io/writer.rs:56`, `{:17.10}`).
    @test [s.step for s in steps] == first(steps).step .+ (0:(length(steps) - 1))
    @test last(steps).energy == reference("h2_opt", "opt_energy")
    # captured/h2_opt.log ends with `✓ Optimization converged in 5 steps` (line 61); its last
    # step line (line 59) is `[OPT] Step   5: E =     -1.1175058828 |grad| = 7.405e-5`.
    @test length(steps) == 5 && last(steps).step == 5
    @test last(steps).energy == -1.1175058828
    @test occursin("E = " * fmt_fixed(last(steps).energy, 17, 10) * " |grad|", log("h2_opt"))
    mp2 = OracleHarness.mp2_correlation(read(captured("water_mp2.stdout"), String))
    @test mp2 < 0 && mp2 == reference("water_mp2", "mp2_correlation")
    # Water has 3N - 6 = 3 vibrations, at a minimum all real.
    ν = OracleHarness.frequencies(log("water_optfreq"))
    @test length(ν) == 3 && all(≥(0), ν)
    @test ν == reference_vector("water_optfreq", "frequencies")
    # captured/water_rhf_sto3g_freq.log, lines 55-60 and 79-91: the three vibrations with their
    # mass-weighted eigenvalues, and the thermochemistry rows as printed.
    w = log("water_rhf_sto3g_freq")
    @test OracleHarness.frequencies(w) == [2175.9902, 4141.0987, 4391.0278] == reference_vector("water_rhf_sto3g_freq", "frequencies")
    @test OracleHarness.eigenvalues(w) == [0.179187, 0.648967, 0.729666]
    @test OracleHarness.thermo(w, "zpe") == 0.024395
    @test OracleHarness.thermo(w, "gibbs") == -74.957901
    @test OracleHarness.thermo(w, "s_rot") == 28.6713
    @test OracleHarness.thermo(w, "s_total") == 173.478
    # H2 is linear: one vibration, no vibrational entropy at 298.15 K to the printed digit.
    h2 = log("h2_rhf_sto3g_freq")
    @test OracleHarness.frequencies(h2) == [5479.9718]
    @test iszero(OracleHarness.thermo(h2, "s_vib"))
    # captured/water_rhf_sto3g_spectroscopy.log, lines 158-160: the IR intensities (km/mol) of the
    # three vibrations, in the order of the frequency table (the Raman table follows it).
    spec = log("water_rhf_sto3g_spectroscopy")
    @test OracleHarness.ir_intensities(spec) == [7.2885, 44.2265, 29.963]
    # The other tables of the same log and the iterations of the CCSD capture, stored without a new run.
    for key in ("raman_activities", "polarizability", "tda_energies", "oscillator_strengths")
        @test OracleHarness.quantity("water_rhf_sto3g_spectroscopy", key, spec, "", "") == reference_vector("water_rhf_sto3g_spectroscopy", key)
    end
    cc = read(captured("water_ccsd.stdout"), String)
    @test OracleHarness.ccsd_iterations(cc) == reference_vector("water_ccsd", "ccsd_iterations")
    @test last(OracleHarness.ccsd_iterations(cc)) == reference("water_ccsd", "ccsd_correlation")
    @test OracleHarness.ccsd_triples(cc) == reference("water_ccsd", "ccsd_triples")
    ext = OracleHarness.ext_report(captured("h2_qtaim.ext"))
    # One nuclear attractor per nucleus, and the report's Poincaré–Hopf sum is 1.
    @test ext["n_nacp"] == reference("h2_qtaim", "ext_report.n_nacp") == 2
    @test occursin("N_NACP - N_BCP + N_RCP - N_CCP = 1 [SATISFIED (= 1)]", read(captured("h2_qtaim.ext"), String))
    @test OracleHarness.captured_quantities("h2_qtaim") == sort!(collect(keys(OracleHarness.case_table("h2_qtaim")["tolerance"])))
    @test ext["n_bcp"] == reference("h2_qtaim", "ext_report.n_bcp")
end

# The oracle prints no nuclear repulsion, and its restricted `SCF converged … E =` line includes it
# (`scf/scf_cycle.rs:600-601`), so the line equals the `Total Energy:` line in every restricted
# capture that prints one (an optimization prints a converged line per step and no `Total Energy:`).
# QuantumEngine's nuclear repulsion of the water/6-31G capture's molecule is checked against
# Σ Z_A Z_B / R_AB in 256-bit BigFloat from the capture's own geometry lines (Å, converted with
# 0.529177210903 Å per bohr, the oracle's and `Units`' constant). Class (b): three pair terms, each
# a few roundings of eps relative, so 1e-12 relative is far above the rounding.
@testitem "harness: nuclear repulsion and the converged line" setup = [OracleHarness] begin
    using QuantumEngine
    using QuantumEngine.Input: parse_inp, molecule
    using .OracleHarness: captured, total_energy, case_names, case_table
    for case in case_names()
        isfile(captured(case * ".log")) || continue
        log = read(captured(case * ".log"), String)
        m = collect(eachmatch(r"^SCF converged in \d+ iterations  E = (\S+)$"m, log))
        isempty(m) && continue
        occursin(r"^  Total Energy:"m, log) || continue
        # The SMD run adds its surface term to the total only: the printed term, to half its last digit.
        cds = match(r"^  Non-electrostatic Energy \(G_CDS\):\s+(\S+) Hartree"m, log)
        if isnothing(cds)
            @test parse(Float64, last(m)[1]) == total_energy(log)
        else
            @test abs(total_energy(log) - parse(Float64, last(m)[1]) - parse(Float64, cds[1])) <= 5.1e-9
        end
    end
    input = case_table("water_pbe_631g")["input"]
    Z = Dict("O" => 8, "H" => 1)
    atoms = [
        (Z[m[1]], parse.(BigFloat, (m[2], m[3], m[4])) ./ big"0.529177210903")
            for m in eachmatch(r"^\s*([A-Z][a-z]?)\s+(\S+)\s+(\S+)\s+(\S+)\s*$"m, input)
    ]
    @test length(atoms) == 3
    vnn = sum(za * zb / sqrt(sum(abs2, ra .- rb)) for (i, (za, ra)) in enumerate(atoms) for (zb, rb) in atoms[(i + 1):end])
    e = nuclear_repulsion(molecule(parse_inp(input; source = "water_pbe_631g.inp").input))
    println("harness: water nuclear repulsion, QuantumEngine − BigFloat = $(Float64(e - vnn))")
    @test abs(e - vnn) <= 1.0e-12 * vnn
end

@testitem "harness: captured files match their SHA-256" setup = [OracleHarness] begin
    using .OracleHarness: captured, file_sha256
    @testset "$case" for case in OracleHarness.case_names()
        hashes = OracleHarness.case_table(case)["sha256"]
        logs = OracleHarness.writes_log(OracleHarness.case_command(case)) ? ["log"] : String[]
        @test sort(collect(keys(hashes))) == sort([logs; "stdout"; OracleHarness.case_table(case)["exports"]])
        for (ext, h) in hashes
            @test file_sha256(captured(case * "." * ext)) == h
        end
    end
    for (rel, _) in OracleHarness.FIXTURE_FILES
        @test file_sha256(OracleHarness.fixture_stdout(rel)) == OracleHarness.references()["fixture"][rel]["sha256"]
    end
end

# A cache entry with made-up frames, in the form `oracle_gate.jl` writes: `capture_md!` finds the entry by the
# table's settings and stores its frames.
@testitem "harness: dynamics frames from the cache" setup = [OracleHarness] begin
    module MDCapture
    include(joinpath(@__DIR__, "capture_gradients.jl"))
    end
    commit = "8"^40
    entry(threads, thermostat, e) = """
    {"key":{"oracle_commit":"$commit","build":"release","case":"h2","threads":$threads,"kernel":"md_total","basis":"sto-3g","scf_convergence":1.0E-10,"md_thermostat":"$thermostat","md_steps":2,"md_temperature":0.0,"md_tau":20.0,"md_dt":0.5},
     "lines":[{"arm":"oracle","nao":2},{"kernel":"md_total","count":2,"energies":[$e, -1.5],"temperatures":[0e0, 1.25e1],"positions":[0,0,-1,0,0,1,0,0,-1.5,0,0,1.5],"velocities":[0,0,0,0,0,0,0,0,-1e-3,0,0,1e-3],"masses":[1.007825, 1.007825]}]}
    """
    cache = mktempdir()
    write(joinpath(cache, "a.json"), entry(1, "nve", -1.25))
    write(joinpath(cache, "b.json"), entry(4, "nve", -2.25))
    write(joinpath(cache, "c.json"), entry(1, "nhc", -3.25))
    t = Dict{String, Any}("xyz" => "h2", "basis" => "sto-3g", "thermostat" => "nve", "steps" => 2, "temperature" => 0.0, "tau" => 20.0, "dt" => 0.5, "scf_convergence" => 1.0e-10)
    refs = Dict{String, Any}("md" => Dict{String, Any}("x" => t))
    MDCapture.capture_md!(refs, "x", commit; cache)
    @test t["energies"] == [-1.25, -1.5] && t["temperatures"] == [0.0, 12.5]
    @test t["positions"][7:12] == [0, 0, -1.5, 0, 0, 1.5] && t["velocities"][9] == -1.0e-3 && t["masses"] == [1.007825, 1.007825]
    @test occursin("[md.x]\nbasis = \"sto-3g\"\ndt = 0.5\n", sprint(OracleHarness.write_references, refs))
    t["dt"] = 0.25
    @test_throws "0 cache entries of md_total match md.x" MDCapture.capture_md!(refs, "x", commit; cache)
end

@testitem "harness: missing tolerance" setup = [OracleHarness] begin
    using .OracleHarness: tolerance
    # The gradient-corrected energies carry the oracle's AO-screening defect, so they are no parity reference.
    @test_throws "oracle: water_pbe_631g.total_energy is a known oracle defect, not a parity reference: the oracle screens an AO by value" tolerance(
        "water_pbe_631g", "total_energy"
    )
    @test_throws "oracle: no tolerance row (no map entry) for water_pbe_631g.mp2_correlation" tolerance(
        "water_pbe_631g", "mp2_correlation"
    )
    @test_throws "oracle: no case nosuch in references.toml" tolerance("nosuch", "total_energy")
    # A known oracle defect is never compared, even with a tolerance row.
    drefs = Dict(
        "case" => Dict(
            "d" => Dict(
                "tolerance" => Dict("total_energy" => "hf.energy"), "defects" => Dict("total_energy" => "wrong because"),
            )
        )
    )
    @test_throws "oracle: d.total_energy is a known oracle defect, not a parity reference: wrong because" tolerance(
        "d", "total_energy", drefs
    )
    @test tolerance("water_rhf_631g", "total_energy") == 1.0e-9
    @test tolerance("h2_rhf_sto3g_1e10", "total_energy") == 1.0e-9
    @test tolerance("water_mp2", "mp2_correlation") == 1.0e-9
    @test tolerance("o2_uhf_631g", "total_energy") == 1.0e-7
    @test tolerance("water_optfreq", "frequencies") == 1.0
    # A map entry that names a class table rather than a row, or that is not a string, is a
    # missing row too.
    refs = Dict("case" => Dict("c" => Dict("tolerance" => Dict("class" => "hf", "number" => 1))))
    tols = Dict("hf" => Dict("energy" => Dict("value" => 1.0e-9, "basis" => "")))
    @test_throws "oracle: no tolerance row hf for c.class" tolerance("c", "class", refs, tols)
    @test_throws "oracle: no tolerance row 1 for c.number" tolerance("c", "number", refs, tols)
    @test_throws "oracle: case c has no command" OracleHarness.case_command("c", refs)
end

@testitem "harness: locating the oracle" setup = [OracleHarness] begin
    withenv("QUANTUM_ENGINE_ORACLE" => "quantum_engine", "QUANTUM_ENGINE_ORACLE_BASIS" => nothing) do
        @test OracleHarness.oracle_binary() == "quantum_engine"
        @test_throws "oracle: QUANTUM_ENGINE_ORACLE is set but QUANTUM_ENGINE_ORACLE_BASIS (the oracle's basis_sets directory) is not" OracleHarness.oracle_basis_dir()
    end
    withenv("QUANTUM_ENGINE_ORACLE" => "", "QUANTUM_ENGINE_ORACLE_BASIS" => nothing) do
        @test OracleHarness.oracle_binary() === nothing
        @test_throws "oracle: QUANTUM_ENGINE_ORACLE_BASIS (the oracle's basis_sets directory) is not set" OracleHarness.oracle_basis_dir()
        @test_throws "oracle: QUANTUM_ENGINE_ORACLE (the oracle binary) is not set" OracleHarness.run_oracle("h2_opt")
        @test_throws "oracle: QUANTUM_ENGINE_ORACLE (the oracle binary) is not set" OracleHarness.run_oracle("h2_qtaim")
        @test_throws "oracle: unknown command `qtaim`; expected one of run, aimext, aimint, aimqb" OracleHarness.run_oracle_file("h2.inp", ""; command = "qtaim")
    end
    withenv("QUANTUM_ENGINE_ORACLE_BASIS" => joinpath(mktempdir(), "absent")) do
        @test_throws "oracle: QUANTUM_ENGINE_ORACLE_BASIS is not a directory" OracleHarness.oracle_basis_dir()
    end
end

# Lines written from the oracle's format strings (each cited in the extractor's docstring), not
# oracle output: they check the patterns and the missing-line errors without a capture.
@testitem "harness: extractors read the oracle's line formats" setup = [OracleHarness] begin
    using QuantumEngine.IO: fmt_fixed, fmt_exp
    H = OracleHarness
    # runners/context.rs:29 and scf/scf_cycle.rs:586.
    log = join(
        [
            "SCF iter   1  E = " * fmt_fixed(-75.5, 16, 12) * "  ΔE = " * fmt_exp(1.0e-2, 3; width = 8),
            "SCF converged in 9 iterations  E = -85.123456789012",
            "  Total Energy:  " * fmt_fixed(-76.0, 20, 12) * " Hartree",
            "  Total Energy:  " * fmt_fixed(-76.25, 20, 12) * " Hartree",
        ], '\n'
    )
    @test H.total_energy(log) == -76.25
    @test H.scf_iterations(log) == [-75.5]
    @test H.scf_iterations("UHF iter   2  E = " * fmt_fixed(-1.5, 18, 12) * "  ΔE = 1.000e-3") == [-1.5]
    @test H.converged_energy(log) == -85.123456789012
    # runners/context.rs:49 and :37-38: the C-PCM line, and of an SMD report the electrostatic line.
    @test H.solvation_energy("  Solv Energy:   " * fmt_fixed(-0.0123456789012, 20, 12) * " Hartree") == -0.012345678901
    smd = "  Electrostatic Energy (ΔG_ENP):     " * fmt_fixed(-0.0125, 14, 8) * " Hartree (" * fmt_fixed(-7.8439, 10, 4) * " kcal/mol)\n" *
        "  Non-electrostatic Energy (G_CDS):  " * fmt_fixed(0.002, 14, 8) * " Hartree (" * fmt_fixed(1.255, 10, 4) * " kcal/mol)"
    @test H.solvation_energy(smd) == -0.0125
    @test_throws "oracle log: no `Solv Energy:` line" H.solvation_energy(log)
    # io/cube.rs:45-80: the header is kept, then values 1, 98, … of the 5 × 5 × 5 grid.
    data = [fmt_exp(i / 7, 5; width = 13) for i in 1:125]
    head = [
        "Generated by Quantum Engine", "Electron Density", "    1     0.000000     0.000000     0.000000",
        "    5     1.000000     0.000000     0.000000", "    5     0.000000     1.000000     0.000000", "    5     0.000000     0.000000     1.000000",
        "    8     8.000000     0.000000     0.000000     0.000000",
    ]
    cube = join([head; [join(run, " ") * " " for run in Iterators.partition(data, 5)]], '\n') * "\n"
    @test split(chomp(H.thin_cube(cube)), '\n') == [head; strip.(data[[1, 98]])]
    @test_throws "oracle cube: 120 values, the header gives 125" H.thin_cube(join([head; data[1:120]], '\n'))
    # io/writer.rs:56.
    opt = "[OPT] Step   0: E = " * fmt_fixed(-1.1, 17, 10) * " |grad| = 2.500e-4\n" *
        "[OPT] Step   1: E = " * fmt_fixed(-1.2, 17, 10) * " |grad| = 1.000e-5"
    @test H.opt_steps(opt) == [(step = 0, energy = -1.1, gnorm = 2.5e-4), (step = 1, energy = -1.2, gnorm = 1.0e-5)]
    # runners/context.rs:65-66 and io/writer.rs:102-110: the Å columns of the last table.
    coord_row(i, s, b, a) = "  " * lpad(i, 2) * " " * rpad(s, 4) * join("   " * fmt_fixed(x, 12, 8) for x in (b..., a...))
    coord_table(a) = join(
        [
            "Final Coordinates (Bohr/Angstrom)", "---------------------------------", "",
            "  Atom         X [Bohr]       Y [Bohr]       Z [Bohr]      X [Ang]        Y [Ang]        Z [Ang]",
            "  " * "─"^95, coord_row(1, "O", (0.0, 0.0, 0.2), (0.0, 0.0, a)), coord_row(2, "H", (0.0, -1.5, -0.9), (0.0, -0.75, -0.45)), "",
            "ORBITAL ENERGIES", "  1 H   1.0   2.0   3.0   4.0   5.0   6.0",
        ], '\n'
    )
    @test H.final_geometry(coord_table(0.1) * "\n" * coord_table(0.125)) == [0.0, 0.0, 0.125, 0.0, -0.75, -0.45]
    @test H.final_geometry(read(OracleHarness.captured("h2_opt.log"), String)) == [0.0, 0.0, -0.35613911, 0.0, 0.0, 0.35613911]
    @test_throws "oracle log: no `Final Coordinates (Bohr/Angstrom)` line" H.final_geometry(opt)
    # scf/mp2.rs:63 and scf/ccsd.rs:309.
    @test H.mp2_correlation("  Total MP2 Correlation: -0.1280755678 Hartree") == -0.1280755678
    @test H.ccsd_correlation("  FINAL CCSD CORRELATION:  " * fmt_fixed(-0.2, 18, 10) * " Hartree") == -0.2
    # vibrations/mod.rs:147-171: the T/R rows are left out.
    row(i, ν, type, λ) = "║ " * lpad(i, 4) * " │ " * fmt_fixed(ν, 16, 4) * " │ " * rpad(type, 8) * " │ " * fmt_fixed(λ, 13, 6) * " ║"
    table = join(
        [
            "║            VIBRATIONAL FREQUENCIES                 ║",
            "║ Mode │ Frequency (cm^-1) │  Type    │  Eigenvalue   ║",
            row(1, 12.5, "T/R   ", 0.0), row(2, -120.0, "Im    ", -0.001), row(3, 1650.25, "Vib   ", 0.2),
            "╚══════╧══════════════════╧══════════╧═══════════════╝",
        ], '\n'
    )
    @test H.frequencies(table) == [-120.0, 1650.25]
    # runners/single_point.rs: the RPA line and the BWs2 report; spectroscopy/uv.rs:102-143: the spin-flip table.
    @test H.rpa_correlation("  RPA Correlation:       " * fmt_fixed(-0.25, 18, 10) * " Hartree") == -0.25
    bw = "  Standard MP2 Energy:   " * fmt_fixed(-0.125, 18, 10) * " Hartree\n  Standard BW2 Energy:   " * fmt_fixed(-0.12, 18, 10) *
        " Hartree\n  Modified BWs2 Corr:    " * fmt_fixed(-0.121, 18, 10) * " Hartree\n  Max Pair Regulariz.:   " * fmt_fixed(0.01, 18, 10) * " Hartree"
    @test [H.bws2(bw, k) for k in ("bws2_mp2", "bws2_bw2", "bws2_correlation", "bws2_max_shift")] == [-0.125, -0.12, -0.121, 0.01]
    @test_throws "oracle log: no `RPA Correlation:` line" H.rpa_correlation(bw)
    sf = "║      SPIN-FLIP TD-DFT (SF-TDDFT) STATES & BIRADICALS      ║\n║ State ║ Exc. E (eV)    ║ Rel. E (eV) ║ <S²>         ║ Multiplicity   ║ Assignment                ║\n" *
        "║ " * lpad(1, 5) * " ║ " * fmt_fixed(-1.5, 14, 4) * " ║ " * fmt_fixed(0.0, 11, 4) * " ║ " * fmt_fixed(2.0, 12, 4) * " ║ " * fmt_fixed(3.0, 14, 2) * " ║ " * rpad("Triplet (T1)", 25) * " ║\n╚═══╝"
    @test H.spin_flip_energies(sf) == [-1.5] && H.spin_flip_s2(sf) == [2.0]
    # analysis/aim.rs:229-232 and 256-259.
    ext = joinpath(mktempdir(), "h2.ext")
    write(
        ext, """
         Number of Nuclear Attractors (3,-3) [NACP]:      2
         Number of Bond Critical Points (3,-1) [BCP]:      1
         Number of Ring Critical Points (3,+1) [RCP]:      0
         Number of Cage Critical Points (3,+3) [CCP]:      0
         1     H1 - H2           1.40000      1.40000      0.00000      0.265000    -1.050000     0.00000
         1     H1 - H2          0.010000    -0.300000    -0.290000    3.0000    -1.0943   -100.000   Shared (Covalent)
        """
    )
    d = H.ext_report(ext)
    @test d == Dict(
        "n_nacp" => 2, "n_bcp" => 1, "n_rcp" => 0, "n_ccp" => 0, "bcp1.r_e" => 1.4, "bcp1.r_b" => 1.4,
        "bcp1.delta_r" => 0.0, "bcp1.rho" => 0.265, "bcp1.laplacian" => -1.05, "bcp1.ellipticity" => 0.0,
    )
    # runners/mod.rs:352-362 and runners/single_point.rs:25.
    out = join(
        [
            "Title: t", "║  CALCULATION SUMMARY  ║", "Title:        Water", "Method:       RHF", "Basis Set:    6-31g",
            "Electrons:    10", "Multiplicity: 1", "Charge:       0", "Convergence:  1.0e-6", "  Atoms:        3",
        ], '\n'
    )
    @test H.echoed_settings(out) == Dict(
        "title" => "Water", "method" => "RHF", "basis" => "6-31g", "multiplicity" => 1, "charge" => 0,
        "convergence" => "1.0e-6", "atoms" => 3,
    )
    @test_throws "oracle stdout: no `charge` line in the Calculation Summary" H.echoed_settings(
        "║  CALCULATION SUMMARY  ║\nTitle: a\nMethod: RHF\nBasis Set: b\nMultiplicity: 1\nConvergence:  1.0e-6"
    )
    @test_throws "oracle stdout: no `Calculation Summary` heading" H.echoed_settings("Title: a")
    # The missing-line errors.
    @test_throws "oracle log: no `Total Energy:` line" H.total_energy("SCF converged in 9 iterations  E = -1.0")
    @test_throws "oracle log: no `SCF iter` or `UHF iter` line" H.scf_iterations("")
    @test_throws "oracle log: no `[OPT] Step` line" H.opt_steps("")
    @test_throws "oracle stdout: no `Total MP2 Correlation:` line" H.mp2_correlation("")
    @test_throws "oracle stdout: no `FINAL CCSD CORRELATION:` line" H.ccsd_correlation("")
    @test_throws "oracle log: no `VIBRATIONAL FREQUENCIES` line" H.frequencies("")
    @test_throws "oracle log: the `VIBRATIONAL FREQUENCIES` table has no closing line" H.frequencies(
        "║            VIBRATIONAL FREQUENCIES                 ║"
    )
    empty = joinpath(mktempdir(), "e.ext")
    write(empty, "")
    @test_throws "oracle ext: no critical-point counts in e.ext" H.ext_report(empty)
    # The scrubbed lines: local paths rewritten, timing lines dropped, leftover paths rejected.
    dir = mktempdir()
    raw = "Reading input: $dir/w.inp\nTitle: w\nLogging to: $dir/w.log\n\n║ QTAIM topological elapsed: 1.234 s\nIQA completed in 12.30ms\nCalculation completed successfully.\n"
    @test H.scrub(raw, "w.inp", dir) == "Reading input: w.inp\nTitle: w\nLogging to: w.log\n\nCalculation completed successfully.\n"
    @test_throws "oracle: the output of w.inp names the run directory" H.scrub("✓ Exported Molden to: $dir/w.molden", "w.inp", dir)
    @test_throws "oracle: the output of w.inp names the home directory" H.scrub(homedir() * "/x", "w.inp", dir)
end

# The oracle's stems, read from `reader.rs:54-160`.
@testitem "harness: oracle basis stems" setup = [OracleHarness] begin
    using QuantumEngine.Basis: candidate_stems
    using .OracleHarness: ORACLE_NORMALIZATION, oracle_candidate_stems
    @test oracle_candidate_stems("6-31G**") == ["6-31g_dp"]
    @test oracle_candidate_stems("def2-SVP-JKFIT") == ["def2-svp-jkfit"]
    @test oracle_candidate_stems("6-311++G(2d,2p)") == ["6-311++g_2d2p", "6-311plusplusg_2d2p"]
    # A name outside the table resolves as in Julia.
    @test oracle_candidate_stems(" 631-G ") == candidate_stems(" 631-G ") == ["6-31g"]
    # The table holds only the rows in which the two programs differ.
    @test length(ORACLE_NORMALIZATION) == 13
    @testset "$k" for k in sort!(collect(keys(ORACLE_NORMALIZATION)))
        @test oracle_candidate_stems(k) != candidate_stems(k)
    end
end

@testitem "harness: oracle basis resolution" setup = [OracleHarness] begin
    using .OracleHarness: oracle_search_dirs, oracle_basis_file
    x = mktempdir()
    exe = joinpath(x, "target", "release", "quantum_engine")
    mkpath(dirname(exe))
    write(exe, "")
    basis = joinpath(x, "basis_sets")
    mkpath(basis)
    write(joinpath(basis, "6-31g_star.gbs"), "")
    run = joinpath(mktempdir(), "a", "b", "run")
    mkpath(run)
    @test oracle_search_dirs(run, exe) == [
        joinpath(run, "basis_sets"), joinpath(run, "..", "basis_sets"), joinpath(run, "..", "..", "basis_sets"),
        joinpath(dirname(exe), "basis_sets"), joinpath(dirname(exe), "..", "basis_sets"),
        joinpath(dirname(exe), "..", "..", "basis_sets"),
    ]
    withenv("QUANTUM_ENGINE_ORACLE_BASIS" => basis) do
        # Reached only through the executable's `../../basis_sets`.
        @test oracle_basis_file("6-31G*", run, exe) == realpath(joinpath(basis, "6-31g_star.gbs"))
        @test_throws "oracle: no file for basis \"sto-3g\"" oracle_basis_file("sto-3g", run, exe)
    end
    elsewhere = mktempdir()
    withenv("QUANTUM_ENGINE_ORACLE_BASIS" => elsewhere) do
        @test_throws "oracle: basis \"6-31G*\" resolves to $(realpath(joinpath(basis, "6-31g_star.gbs"))), outside QUANTUM_ENGINE_ORACLE_BASIS" oracle_basis_file("6-31G*", run, exe)
    end
    # The working directory's `basis_sets` comes first.
    mkpath(joinpath(run, "basis_sets"))
    write(joinpath(run, "basis_sets", "6-31g_star.gbs"), "")
    withenv("QUANTUM_ENGINE_ORACLE_BASIS" => joinpath(run, "basis_sets")) do
        @test oracle_basis_file("6-31g*", run, exe) == realpath(joinpath(run, "basis_sets", "6-31g_star.gbs"))
    end
end

@testitem "harness: case basis names" setup = [OracleHarness] begin
    using .OracleHarness: input_basis_names, case_basis_names, case_elements, check_basis_elements
    geometry = "geometry angstrom\nO 0.0 0.0 0.1173\nH 0.0 0.7572 -0.4692\nH 0.0 -0.7572 -0.4692\nend\n"
    @test input_basis_names(geometry * "basis 6-31g*\nmethod rhf\n", "w") == ("6-31g*", nothing)
    @test input_basis_names(geometry * "basis 6-31g*\nmethod rhf\nri_j true\n", "w") == ("6-31g*", "def2-SVP-JKFIT")
    @test input_basis_names(geometry * "basis 6-31g*\nmethod rhf\nri_k true\n", "w") == ("6-31g*", "def2-SVP-JKFIT")
    @test input_basis_names(geometry * "basis 6-31g*\nmethod rhf\nri_j true\naux_basis def2-universal-jkfit\n", "w") ==
        ("6-31g*", "def2-universal-jkfit")
    @test input_basis_names(geometry * "basis 6-31g*\nmethod rhf\naux_basis def2-universal-jkfit\n", "w") ==
        ("6-31g*", "def2-universal-jkfit")
    @test_throws "oracle: case w sets admm; the harness does not resolve its basis" input_basis_names(
        geometry * "basis 6-31g*\nmethod rhf\nadmm true\n", "w"
    )
    @test case_basis_names("fallback_self_check") == ("6-31g*", nothing)
    @test case_elements("fallback_self_check") == ["H", "O"]
    # A resolved file must hold every element of the case.
    file = joinpath(@__DIR__, "basis", "oracle-def2-svp-jkfit.gbs")
    @test check_basis_elements(file, ["H", "O"], "x") === nothing
    @test_throws "oracle: basis \"x\" resolves to $file, which has no element S" check_basis_elements(file, ["H", "S"], "x")
end

# The oracle's fallback for 6-31G* holds C, O and H (`reader.rs:46-48`), so the water run in
# fallback mode reads no file. Each energy is compared with its stored value within the case's
# HF row; the expected size of their difference is not known.
@testitem "oracle: fallback self-check" tags = [:oracle] setup = [OracleHarness] begin
    using .OracleHarness: run_oracle, reference, tolerance, case_table
    case = "fallback_self_check"
    normal = run_oracle(case)
    fallback = run_oracle(case; fallback = true)
    @test normal.exitcode == 0 && fallback.exitcode == 0
    @test normal.basis_file == case_table(case)["basis_file"]
    @test fallback.basis_file === nothing
    e = OracleHarness.total_energy(normal.log)
    e_fallback = OracleHarness.total_energy(fallback.log)
    @test e != e_fallback
    tol = tolerance(case, "total_energy")
    @test abs(e - reference(case, "total_energy")) ≤ tol
    @test abs(e_fallback - reference(case, "fallback_total_energy")) ≤ tol
end

@testitem "placeholder aux basis parses" setup = [Fixtures] begin
    using QuantumEngine.Basis: parse_gbs
    dir = joinpath(pkgdir(QuantumEngine), "test", "oracle", "basis")
    file = joinpath(dir, "oracle-def2-svp-jkfit.gbs")
    data = open(io -> parse_gbs(io; source = file), file)
    @test sort!(collect(keys(data))) == ["C", "H", "N", "O"]
    bs = build_basis(Fixtures.water(), "oracle-def2-svp-jkfit"; paths = [dir])
    @test bs isa BasisSet{Float64}
end

@testitem "oracle harness: double-hybrid and unrestricted MP2 lines" setup = [OracleHarness] begin
    using .OracleHarness: captured, reference, total_energy, mp2_correlation, dh_full_mp2, dh_scaled_pt2, dh_total_energy
    for (case, c) in (("water_b2plyp_631g_1e10", 0.27), ("water_mpw2plyp_631g_1e10", 0.25), ("water_dsdpbep86_631g_1e10", 0.46))
        log = read(captured(case * ".log"), String)
        @test dh_full_mp2(log) == reference(case, "dh_full_mp2")
        @test dh_scaled_pt2(log) == reference(case, "dh_scaled_pt2")
        @test dh_total_energy(log) == reference(case, "dh_total_energy")
        # The printed lines carry ten decimals: the scaled term is c times the full one and the total
        # is the SCF energy plus the scaled term, each to a rounding of the printed digits.
        @test isapprox(dh_scaled_pt2(log), c * dh_full_mp2(log); atol = 1.1e-10)
        @test isapprox(dh_total_energy(log), total_energy(log) + dh_scaled_pt2(log); atol = 1.1e-10)
    end
    out = read(captured("o2_ump2_631g.stdout"), String)
    @test mp2_correlation(out) == reference("o2_ump2_631g", "mp2_correlation")
    @test mp2_correlation(out) < 0
end
