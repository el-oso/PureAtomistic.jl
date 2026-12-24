# The frequency input path and the oracle's tables: the writers against the captured logs, the run of an input
# file against the captured frequencies and thermochemistry, its errors, and `optfreq`.

@testmodule FreqTables begin
    using QuantumEngine
    using QuantumEngine.Vibrations: VibrationalAnalysis, Thermochemistry
    using LinearAlgebra: Symmetric
    using TOML

    export log_lines, section, analysis_of, thermo_of

    const ORACLE = joinpath(pkgdir(QuantumEngine), "test", "oracle")
    const REFS = TOML.parsefile(joinpath(ORACLE, "references.toml"))["case"]
    reference(case, key) = REFS[case][key]::Float64
    reference_vector(case, key) = Vector{Float64}(REFS[case][key])
    log_lines(case) = split(read(joinpath(ORACLE, "captured", case * ".log"), String), '\n')

    # The lines of `lines` from the one `skip` lines above the first that contains `title` to the first line
    # after it that starts with a character of `stop`.
    function section(lines, title, skip, stop)
        i = findfirst(l -> occursin(title, l), lines)
        j = findnext(l -> !isempty(l) && first(l) in stop, lines, i + 1)
        return lines[(i - skip):j]
    end

    # The analysis whose table is the captured one: the captured frequencies, and as many rigid-motion
    # eigenvalues as complete `3N` rows, of which only the layout is captured.
    function analysis_of(case, natom)
        ν = reference_vector(case, "frequencies")
        n = 3natom
        tr = fill(-1.0e-20, n - length(ν))
        tr[end] = 1.0e-20
        return VibrationalAnalysis{Float64}(ν, zeros(n, length(ν)), ones(length(ν)), ones(natom), false, tr, Symmetric(zeros(n, n)))
    end

    # The Hartree value that prints as the captured Hartree column and, times 627.509, as the captured
    # kcal/mol column: the extracted values are rounded to 6 decimals, which leaves the kcal/mol digit of
    # two water rows open.
    function consistent(case, key, kcal)
        h = reference(case, key)
        lo = max(h - 5.0e-7, (kcal - 5.0e-4) / 627.509)
        hi = min(h + 5.0e-7, (kcal + 5.0e-4) / 627.509)
        lo <= hi || error("no value prints as both columns of $key of $case")
        return (lo + hi) / 2
    end

    function thermo_of(case)
        rows = Dict{String, Float64}()
        for l in log_lines(case), (k, p) in ("zpe" => "║ Zero-Point", "internal_energy" => "║ Internal", "enthalpy" => "║ Enthalpy", "gibbs" => "║ Gibbs")
            startswith(l, p) && (rows[k] = parse(Float64, split(l)[end - 1]))
        end
        h(k) = consistent(case, k, rows[k])
        S = (trans = reference(case, "s_trans"), rot = reference(case, "s_rot"), vib = reference(case, "s_vib"), elec = reference(case, "s_elec"), total = reference(case, "s_total"))
        return Thermochemistry{Float64}(298.15, 101325.0, h("zpe"), h("internal_energy"), h("enthalpy"), h("gibbs"), S)
    end
end

@testitem "tables: oracle bytes" setup = [OracleHarness, FreqTables] begin
    using QuantumEngine.Vibrations: VibrationalAnalysis, write_frequency_table, write_thermo_report, write_ir_table
    using LinearAlgebra: Symmetric
    rigid = r"^║ +\d+ │ +-?\d+\.\d{4} │ T/R      │ +-?\d+\.\d{6} ║$"
    for (case, natom) in (("h2_rhf_sto3g_freq", 2), ("water_rhf_sto3g_freq", 3))
        lines = FreqTables.log_lines(case)
        va = FreqTables.analysis_of(case, natom)
        # The frequency table, its header, footer and verdict, and the vibrational rows byte for byte; the rows of the
        # rigid motions are numerical noise, so only their layout is compared.
        want = FreqTables.section(lines, "VIBRATIONAL FREQUENCIES", 2, "✓⚠")
        got = split(sprint(write_frequency_table, va), '\n')[1:(end - 1)]
        @test length(got) == length(want)
        for (g, w) in zip(got, want)
            occursin("T/R", w) ? (@test occursin(rigid, g) && occursin(rigid, w)) : (@test g == w)
        end
        # The thermochemistry report.
        want = FreqTables.section(lines, "THERMOCHEMICAL ANALYSIS", 2, "╚")
        @test split(sprint(write_thermo_report, FreqTables.thermo_of(case)), '\n')[1:(end - 1)] == want
    end
    # The intensity table lists the vibrations by their row in the frequency table.
    va = FreqTables.analysis_of("water_rhf_sto3g_freq", 3)
    ir = split(sprint(write_ir_table, va, [30.5, 1.25, 120.0]), '\n')
    @test ir[2:5] == [
        "╔════════════════════════════════════════════════════╗", "║          INFRARED (IR) INTENSITIES                 ║",
        "╠══════╤══════════════════╤═════════════╤════════════╣", "║ Mode │ Frequency (cm^-1) │  Type       │  Intensity ║",
    ]
    @test ir[7:9] == [
        "║    7 │        2175.9902 │ Vibrational │    30.5000 ║", "║    8 │        4141.0987 │ Vibrational │     1.2500 ║",
        "║    9 │        4391.0278 │ Vibrational │   120.0000 ║",
    ]
    @test ir[10] == "╚══════╧══════════════════╧═════════════╧════════════╝" && length(ir) == 11
    @test_throws "vibrations: 2 intensities for 3 modes" write_ir_table(devnull, va, [1.0, 2.0])
    # An imaginary mode, a mode below 50 cm⁻¹ and several imaginary modes.
    sad = VibrationalAnalysis{Float64}([-1200.0, 30.0, 1500.0], zeros(9, 3), ones(3), ones(3), false, zeros(6), Symmetric(zeros(9, 9)))
    tab = sprint(write_frequency_table, sad)
    @test occursin("│ Im    ", tab) && occursin("✓ Transition State verified (exactly one imaginary frequency).", tab)
    @test occursin("│ Vib   ", tab) && count("│ T/R   ", tab) == 7
    two = VibrationalAnalysis{Float64}([-1200.0, -300.0, 1500.0], zeros(9, 3), ones(3), ones(3), false, zeros(6), Symmetric(zeros(9, 9)))
    @test occursin("⚠ Warning: Higher-order saddle point found (2 imaginary frequencies).", sprint(write_frequency_table, two))
    @test split(sprint(write_ir_table, sad, [1.0, 2.0, 3.0]), '\n')[7] == "║    9 │        1500.0000 │ Vibrational │     3.0000 ║"
end

@testitem "freq from input: h2" setup = [OracleHarness, FreqTables] begin
    using QuantumEngine.Vibrations: freq_from_input, Thermochemistry, VibrationalAnalysis, HessianResult
    using .OracleHarness: case_input, reference, reference_vector, tolerance, frequencies
    case = "h2_rhf_sto3g_freq"
    mktempdir() do dir
        path = joinpath(dir, "h2.inp")
        write(path, case_input(case))
        r = freq_from_input(path)
        @test r.hessian isa HessianResult{Float64} && r.analysis isa VibrationalAnalysis{Float64} && r.thermo isa Thermochemistry{Float64}
        @test sort(readdir(dir)) == ["h2.inp", "h2.log"]
        log = read(joinpath(dir, "h2.log"), String)
        # The frequencies of the returned analysis and of the written file against the capture.
        ref = reference_vector(case, "frequencies")
        tol = tolerance(case, "frequencies")
        @test length(r.analysis.frequencies_cm) == 1 && abs(r.analysis.frequencies_cm[1] - ref[1]) <= tol
        # The SCF of the Hessian runs at the oracle's 1e-10, and the masses are the average atomic weights.
        @test QuantumEngine.Vibrations._frequency_options(QuantumEngine.SCF.SCFOptions(), nothing).energy_tol == 1.0e-10
        @test all(isapprox.(r.analysis.masses, QuantumEngine.Vibrations.masses(QuantumEngine.Input.molecule(QuantumEngine.Input.parse_input(path).input); average = true); rtol = 8eps()))
        written = frequencies(log)
        @test length(written) == 1 && abs(written[1] - ref[1]) <= tol && occursin("\nRun Mode:     Frequency\n", log)
        @test count("│ T/R ", log) == 5 && count("│ Vib ", log) == 1
        # The conditions of the thermochemistry section are the captured ones, the values its report.
        lines = split(log, '\n')
        want = FreqTables.section(FreqTables.log_lines(case), "THERMOCHEMISTRY (RRHO)", 1, "M")
        i = findfirst(==(want[1]), lines)
        @test !isnothing(i) && lines[i:(i + length(want) - 1)] == want
        th = r.thermo
        @test abs(th.zpe - reference(case, "zpe")) <= tolerance(case, "zpe")
        @test abs(th.U - reference(case, "internal_energy")) <= tolerance(case, "internal_energy")
        @test abs(th.H - reference(case, "enthalpy")) <= tolerance(case, "enthalpy")
        @test abs(th.G - reference(case, "gibbs")) <= tolerance(case, "gibbs")
        for k in (:trans, :rot, :vib, :elec, :total)
            @test abs(th.S[k] - reference(case, "s_" * String(k))) <= tolerance(case, "s_" * String(k))
        end
        # The IR table has the one vibration of H2, which does not change the dipole.
        @test occursin("║    6 │", split(log, "INFRARED (IR) INTENSITIES")[2]) && length(r.ir) == 1
        # Measured 1.6e-28 km/mol.
        @test abs(r.ir[1]) <= 1.0e-12
        # `output` names the log.
        freq_from_input(path; output = joinpath(dir, "run.out"))
        @test read(joinpath(dir, "run.out"), String) == log
    end
end

@testitem "freq from input: errors" setup = [OracleHarness] begin
    using QuantumEngine: NotImplemented, OptimizationFailed
    using QuantumEngine.Vibrations: freq_from_input
    using .OracleHarness: case_input
    text = case_input("h2_rhf_sto3g_freq")
    mktempdir() do dir
        path = joinpath(dir, "h2.inp")
        write(path, text)
        write(path, replace(text, "run_mode freq" => "run_mode single_point"))
        @test_throws "vibrations: freq_from_input runs the modes freq and optfreq, the input asks for SinglePoint" freq_from_input(path)
        write(path, text)
        @test_throws "would overwrite the input file" freq_from_input(path; output = path)
        @test read(path, String) == text && readdir(dir) == ["h2.inp"]
        # An input that is named like its default log is not overwritten either, and is left as written.
        same = joinpath(dir, "same.log")
        write(same, text)
        @test_throws "would overwrite the input file" freq_from_input(same)
        @test read(same, String) == text
        @test_throws "geometry: nworkers must be at least 1" freq_from_input(path; nworkers = 0)
        # Inputs whose gradient or Hessian is not built throw before the log is written.
        for change in (
                "method rhf" => "method mp2" => "only the gradient and the geometry optimization take method mp2",
                "method rhf" => "method b2plyp" => "only the gradient and the geometry optimization take method b2plyp",
            )
            write(path, replace(text, change.first => change.second.first))
            @test_throws NotImplemented freq_from_input(path; output = joinpath(dir, "x.log"))
            @test_throws change.second.second freq_from_input(path; output = joinpath(dir, "x.log"))
            @test !isfile(joinpath(dir, "x.log"))
        end
        # `optfreq` refuses smeared occupations before the optimization opens the log.
        write(path, replace(text, "method rhf" => "method rhf\nsmearing 1000", "run_mode freq" => "run_mode optfreq"))
        @test_throws "the Hessian needs whole occupations" freq_from_input(path; output = joinpath(dir, "x.log"))
        @test !isfile(joinpath(dir, "x.log"))
    end
end

@testitem "freq from input: optfreq water" tags = [:checks] setup = [OracleHarness] begin
    using QuantumEngine.Vibrations: freq_from_input
    using .OracleHarness: reference_vector
    text = """
    charge 0
    multiplicity 1
    run_mode optfreq
    geometry angstrom
    O  0.0  0.0  0.0
    H  0.0  0.7  0.7
    H  0.0 -0.7  0.7
    end
    basis sto-3g
    method rhf
    scf_convergence 1e-8
    max_iterations 100
    symmetry_number 2
    """
    mktempdir() do dir
        path = joinpath(dir, "water.inp")
        write(path, text)
        r = freq_from_input(path)
        log = read(joinpath(dir, "water.log"), String)
        steps = count(startswith("[OPT] Step"), split(log, '\n'))
        @test steps >= 3 && occursin("✓ Local Minimum verified", log) && occursin("THERMOCHEMICAL ANALYSIS", log)
        ref = reference_vector("water_rhf_sto3g_freq", "frequencies")
        @test !r.analysis.linear && length(r.analysis.frequencies_cm) == 3 && all(r.ir .> 0)
        # The optimization stops at a gradient of 5e-4, so its frequencies differ from those at the tight minimum
        # by up to 5.33 cm⁻¹ (measured).
        @test all(abs.(r.analysis.frequencies_cm .- ref) .<= 6.0)
    end
end

# The optimization of optfreq compiles the optimizer, which the per-push items do not need.
@testitem "freq from input: optfreq h2" tags = [:checks] setup = [OracleHarness] begin
    using QuantumEngine.Vibrations: freq_from_input
    using .OracleHarness: case_input, reference_vector
    case = "h2_rhf_sto3g_freq"
    ref = reference_vector(case, "frequencies")
    mktempdir() do dir
        path = joinpath(dir, "h2.inp")
        # `optfreq` from a stretched H2: the optimization's steps are logged before the tables, and the frequency
        # is that of the geometry it stops at, which is within its gradient threshold of the minimum.
        stretched = replace(case_input(case), "run_mode freq" => "run_mode optfreq", "-0.67300538" => "-0.8", "0.67300538" => "0.8")
        write(path, stretched)
        r2 = freq_from_input(path; output = joinpath(dir, "opt.log"))
        opt = read(joinpath(dir, "opt.log"), String)
        @test occursin("\nRun Mode:     OptFreq\n", opt) && count("CALCULATION SUMMARY", opt) == 1 && occursin("\n[OPT] Step   1:", opt) && occursin("VIBRATIONAL FREQUENCIES", opt) && occursin("THERMOCHEMICAL ANALYSIS", opt)
        # Measured 0.024 cm⁻¹.
        @test abs(r2.analysis.frequencies_cm[1] - ref[1]) <= 0.05
        # An optimization that runs out of steps stops the run after its log.
        write(path, replace(case_input(case), "run_mode freq" => "run_mode optfreq", "max_iterations 100" => "max_iterations 3", "-0.67300538" => "-0.9", "0.67300538" => "0.9"))
        @test_throws "geometry: the optimization of optfreq did not converge in" freq_from_input(path)
        log = read(joinpath(dir, "h2.log"), String)
        @test occursin("\n[OPT] Step   1:", log) && !occursin("VIBRATIONAL", log)
    end
end
