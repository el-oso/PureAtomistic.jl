# The counterpoise and ONIOM energies against the oracle's captures.

# The five energies of a counterpoise run of the water dimer RHF/STO-3G, in the oracle's order: the complex, then every fragment in the
# basis set of the complex and in its own. Class (a): the HF parity tolerance, 1e-9 Ha (hf.energy). Measured: 4.7e-13 Ha.
@testitem "counterpoise oracle: fixture" tags = [:checks] setup = [OracleHarness] begin
    using QuantumEngine.Embedding: counterpoise
    using QuantumEngine.Input: parse_inp
    case = "water_dimer_rhf_sto3g_bsse_1e10"
    inp = parse_inp(OracleHarness.case_input(case); source = case * ".inp").input
    res = counterpoise(inp, inp.fragments)
    E = [res.complex, res.ghosted[1], res.isolated[1], res.ghosted[2], res.isolated[2]]
    reference = OracleHarness.case_table(case)["bsse_energies"]
    println("counterpoise oracle: energies − capture = $(E .- reference), corrected $(res.corrected) Ha")
    @test all(abs.(E .- reference) .<= OracleHarness.tolerance(case, "bsse_energies"))
    # The summary of the oracle prints the interaction energies of the same runs, converged to 1e-6 Ha, with 8 decimals.
    fixture = read(OracleHarness.captured(joinpath("fixtures", "h2o_dimer_bsse.stdout")), String)
    printed(label) = parse(Float64, match(Regex(label * ":\\s+(\\S+) Hartree"), fixture)[1])
    @test abs(res.raw - printed("Raw Binding Energy")) <= 3.0e-6
    @test abs(res.corrected - printed("Corrected Binding Energy")) <= 3.0e-6
    @test OracleHarness.bsse_energies(fixture) ≈ reference atol = 1.0e-6
    @test_throws "a counterpoise run has 2n + 1" OracleHarness.bsse_energies("Starting SCF Cycle...\nSCF iter   1  E = -1.0\n")
end

# Methanol, B3LYP:RHF/6-31G with O and its H as the model system. The B3LYP energy of the model system holds the oracle's screening of the
# AO gradients ("ks: oracle screening"), so the capture is compared with the ONIOM energy whose E_xc has the same screening: the bound of that
# item, 1e-7 Ha, and the HF parity tolerance for each of the two Hartree–Fock energies. The gap without the screening exceeds the lower bound of that
# item. The bound of the gradient is the sum of the pins of its parts in "hf gradient: oracle" (1e-7, twice) and "ks gradient: oracle"
# (B3LYP, 7e-5 Ha/bohr). Measured: −4.0e-5 Ha without the screening and −3.5e-8 Ha with it, and 4.8e-5 Ha/bohr.
@testitem "oniom oracle: methanol" tags = [:checks] setup = [OracleHarness, Screen] begin
    using QuantumEngine.Embedding: ONIOMPartition, ONIOMEvaluator, model_molecule
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.SCF: HartreeFock, KohnSham, PackedJK, SCFOptions
    using QuantumEngine.DFT: resolve_functional, grid_level_spec
    t = OracleHarness.references()["oniom"]["methanol_b3lyp_rhf_631g"]
    mol = Molecule(only(open(read_xyz, joinpath(pkgdir(QuantumEngine), "bench", "oracle_cases", t["xyz"] * ".xyz"))).atoms)
    options = SCFOptions(energy_tol = t["scf_convergence"])
    low() = Evaluator(HartreeFock(PackedJK()), t["basis"]; scf_options = options)
    high = Evaluator(KohnSham(resolve_functional(Val(:b3lyp), Float64), PackedJK(); grid = grid_level_spec(t["grid_level"])), t["basis"]; scf_options = options)
    model = [parse(Int, i) + 1 for i in split(t["model"], ',')]
    p = ONIOMPartition(mol, model)
    E, G = ONIOMEvaluator(high, low(), low(), p)(mol)
    small = model_molecule(p, mol)
    r = Screen.run_ks(small, :b3lyp)
    screened = E + Screen.emulated_total(small, :b3lyp, r) - r.energy
    worst = maximum(abs, vec(G) .- t["gradient"])
    println("oniom oracle: energy − capture = $(E - t["energy"]) Ha, with the oracle's screening $(screened - t["energy"]) Ha, largest gradient difference $(worst) Ha/bohr")
    @test abs(E - t["energy"]) >= 5.0e-7
    @test abs(screened - t["energy"]) <= 1.0e-7 + 2.0e-9
    @test worst <= 7.0e-5 + 2 * 1.0e-7
end
