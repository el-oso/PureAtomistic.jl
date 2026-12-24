# The molecular-dynamics settings of an input file: the keywords of the `.inp` format, the `bomd` map of
# structured input, their errors and their defaults.

@testmodule MDInput begin
    using QuantumEngine
    const WATER = "geometry\nO 0 0 0\nH 0 0 0.96\nH 0.93 0 -0.24\nend\n"
    inp(text; lenient = false) = QuantumEngine.Input.parse_inp(text * WATER; source = "t.inp", lenient).input
    json(bomd; lenient = false) = QuantumEngine.Input.parse_json(
        "{\"mode\": \"md\", \"geometry\": [{\"symbol\": \"He\", \"position\": [0, 0, 0]}], \"bomd\": $bomd}"; source = "t.json", lenient
    ).input
    fields(md) = Tuple(getfield(md, f) for f in fieldnames(typeof(md)))
end

@testitem "md input: defaults" setup = [MDInput] begin
    using QuantumEngine.Dynamics: MDOptions
    using QuantumEngine.Input: InputFile, MolecularDynamics, MDSpec
    md, o = InputFile().md, MDOptions()
    @test (md.time_step, md.max_steps, md.thermostat, md.thermostat_chain_length, md.thermostat_tau, md.remove_drift, md.md_seed, md.trajectory_file) ==
        (o.dt_fs, o.nsteps, o.thermostat, o.nhc_length, o.tau_fs, o.remove_drift, o.seed, o.trajectory_path)
    @test InputFile().temperature == o.temperature_K
    for word in ("md", "bomd", "BOMD")
        r = MDInput.inp("run $word\n")
        @test r.run_mode === MolecularDynamics
        @test r.md == MDSpec()
    end
end

@testitem "md input: keywords" setup = [MDInput] begin
    text = """
    run md
    time_step 0.25
    max_steps 40
    temperature 350
    thermostat CSVR
    thermostat_chain_length 5
    thermostat_tau 30
    remove_drift false
    md_seed 17
    trajectory_file path/Traj.xyz
    """
    want = (0.25, 40, :csvr, 5, 30.0, false, UInt64(17), "path/Traj.xyz")
    r = MDInput.inp(text)
    @test MDInput.fields(r.md) == want && r.temperature == 350
    bomd = """{"time_step": 0.25, "max_steps": 40, "temperature": 350, "thermostat": "CSVR", "thermostat_chain_length": 5,
    "thermostat_tau": 30, "remove_drift": false, "md_seed": 17, "trajectory_file": "path/Traj.xyz"}"""
    r = MDInput.json(bomd)
    @test MDInput.fields(r.md) == want && r.temperature == 350
    # The name of the coupling time in the oracle's manual for the structured form.
    @test MDInput.json("{\"relaxation_time\": 12}").md.thermostat_tau == 12
    # Each keyword changes its own field only.
    default = MDInput.fields(QuantumEngine.Input.MDSpec())
    for (k, line) in enumerate(split(replace(text, "run md\n" => "", "temperature 350\n" => ""), '\n'; keepempty = false))
        got = MDInput.fields(MDInput.inp(line * "\n").md)
        @test got[k] == want[k]
        @test all(j -> j == k || got[j] == default[j], eachindex(got))
    end
end

@testitem "md input: errors" setup = [MDInput] begin
    # The oracle's parser has none of these keywords, so there is no lenient reading.
    for lenient in (false, true)
        inp(t) = MDInput.inp(t; lenient)
        @test_throws "input: t.inp:1: unknown value `andersen` for `thermostat`; accepted: nve, berendsen, nose_hoover, nhc, nose_hoover_chain, csvr" inp("thermostat andersen\n")
        @test_throws "input: t.inp:1: `time_step`: expected a number, got \"half\"" inp("time_step half\n")
        @test_throws "input: t.inp:1: `max_steps`: expected a non-negative integer, got \"-3\"" inp("max_steps -3\n")
        @test_throws "input: t.inp:1: `thermostat_chain_length`: expected an integer, got \"3.5\"" inp("thermostat_chain_length 3.5\n")
        @test_throws "input: t.inp:1: `thermostat_tau`: expected a number, got \"x\"" inp("thermostat_tau x\n")
        @test_throws "input: t.inp:1: `remove_drift`: expected true or false, got \"yes\"" inp("remove_drift yes\n")
        @test_throws "input: t.inp:1: `md_seed`: expected an integer, got \"a\"" inp("md_seed a\n")
        @test_throws "input: t.inp:1: `trajectory_file` takes 1 value, got 0" inp("trajectory_file\n")
        @test_throws "bomd.thermostat" MDInput.json("{\"thermostat\": \"andersen\"}"; lenient)
        @test_throws "bomd.max_steps: expected a non-negative integer, got -1" MDInput.json("{\"max_steps\": -1}"; lenient)
    end
    @test_throws "keyword `time_step` given twice (lines 1 and 2)" MDInput.inp("time_step 1\ntime_step 1\n")
    @test_throws "input: t.inp:1: `time_step`: expected a finite number" MDInput.inp("time_step nan\n")
    @test isnan(MDInput.inp("time_step nan\n"; lenient = true).md.time_step)
    @test_throws "bomd.time_step" MDInput.json("{\"time_step\": \"x\"}")
    @test_throws "bomd.steps: unknown key" MDInput.json("{\"steps\": 1}")
    @test_throws "`bomd.thermostat_tau` and `bomd.relaxation_time` are both given" MDInput.json("{\"thermostat_tau\": 1, \"relaxation_time\": 1}")
end

@testitem "md input: run" setup = [MDInput] begin
    using QuantumEngine.Dynamics: MDOptions, md_from_input, run_md
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.Input: molecule, parse_input
    using QuantumEngine.SCF: HartreeFock, PackedJK, SCFOptions
    using QuantumEngine.Vibrations: masses
    using PureAtomistic.Analysis: vacf!, velocity_spectrum!
    using PureAtomistic.IO: read_extxyz
    settings = "run md\ntime_step 0.2\nmax_steps 5\ntemperature 400\nthermostat csvr\nthermostat_tau 10\nmd_seed 3\n"
    # `max_iterations 1` stops an SCF of H2 before it converges; a run allows at least 100.
    text = settings * "scf_convergence 1e-9\nmax_iterations 1\nbasis sto-3g\nmethod rhf\ngeometry bohr\nH 0 0 0\nH 0 0 1.5\nend\n"
    mktempdir() do dir
        path = joinpath(dir, "h2.inp")
        write(path, text)
        r = md_from_input(path)
        ev = Evaluator(HartreeFock(PackedJK()), "sto-3g"; scf_options = SCFOptions(; energy_tol = 1.0e-9, max_iterations = 100))
        o = MDOptions(; dt_fs = 0.2, nsteps = 5, temperature_K = 400, thermostat = :csvr, tau_fs = 10, seed = 3)
        s = run_md(ev, molecule(parse_input(path).input); options = o)
        @test length(r.frames) == 6 && r.dof == s.dof == 1
        @test all(k -> r.frames[k].positions == s.frames[k].positions && r.frames[k].energy == s.frames[k].energy, eachindex(s.frames))
        @test r.temperature == s.temperature
        @test sort(readdir(dir)) == ["h2.csv", "h2.inp", "h2.log", "h2.vdos.csv", "h2.xyz"]
        @test count(startswith("MD step"), eachline(joinpath(dir, "h2.log"))) == 6
        @test length(read_extxyz(joinpath(dir, "h2.xyz"))) == 6
        # The final results: the energy of the last frame in hartree and the files.
        log = read(joinpath(dir, "h2.log"), String)
        @test occursin("\nRun Mode:     MolecularDynamics\n", log)
        @test abs(parse(Float64, match(r"^  Total Energy: +(\S+) Hartree$"m, log)[1]) - last(r.frames).energy / QuantumEngine.Units.HARTREE_TO_EV) <= 1.0e-10
        @test endswith(log, "  Worker threads: 1\n" * join("✓ Wrote $(joinpath(dir, name))\n" for name in ("h2.xyz", "h2.csv", "h2.vdos.csv")))
        rows = readlines(joinpath(dir, "h2.vdos.csv"))
        @test rows[1] == "wavenumber,intensity" && length(rows) == 802
        @test startswith(rows[2], "0.0,") && startswith(rows[end], "4000.0,")
        # Every setting reaches the run, and the spectrum is that of its frames. The masses of LiH differ.
        lih = replace(text, "H 0 0 0\n" => "Li 0 0 0\n", "H 0 0 1.5" => "H 0 0 3.0", "max_steps 5" => "max_steps 7", "thermostat csvr\n" => "")
        for (more, kw) in (
                "thermostat nhc\nthermostat_chain_length 2\n" => (; thermostat = :nhc, nhc_length = 2),
                "thermostat nhc\nthermostat_chain_length 4\n" => (; thermostat = :nhc, nhc_length = 4),
                "thermostat nve\nremove_drift false\n" => (; thermostat = :nve, remove_drift = false),
            )
            write(path, more * lih)
            r = md_from_input(path)
            ev = Evaluator(HartreeFock(PackedJK()), "sto-3g"; scf_options = SCFOptions(; energy_tol = 1.0e-9, max_iterations = 100))
            mol = molecule(parse_input(path).input)
            s = run_md(ev, mol; options = MDOptions(; dt_fs = 0.2, nsteps = 7, temperature_K = 400, tau_fs = 10, seed = 3, kw...))
            @test r.dof == s.dof
            @test r.frames[end].positions == s.frames[end].positions && r.conserved == s.conserved
            # 8 frames give 4 lags.
            lags, c, x = zeros(4), zeros(4), zeros(801)
            vacf!(lags, c, zeros(20_000), s.frames; masses = masses(mol))
            velocity_spectrum!(x, 0.0:5.0:4000.0, lags, c)
            rows = [parse.(Float64, split(l, ',')) for l in readlines(joinpath(dir, "h2.vdos.csv"))[2:end]]
            @test first.(rows) == 0.0:5.0:4000.0 && maximum(abs, last.(rows) .- x) <= 1.0e-12 * maximum(abs, x)
        end
        # A method without a gradient is refused before the log is opened.
        write(path, replace(text, "method rhf" => "method mp2"))
        @test_throws NotImplemented md_from_input(path; output = joinpath(dir, "mp2.log"))
        @test !isfile(joinpath(dir, "mp2.log"))
        # The names of the files.
        write(path, replace(text, "max_steps 5" => "max_steps 1") * "trajectory_file $(joinpath(dir, "t.xyz"))\n")
        md_from_input(path; output = joinpath(dir, "other.log"))
        @test isfile(joinpath(dir, "t.xyz")) && isfile(joinpath(dir, "t.csv")) && isfile(joinpath(dir, "other.log"))
        @test readlines(joinpath(dir, "other.vdos.csv")) == ["wavenumber,intensity"] && !isfile(joinpath(dir, "other.xyz"))
    end
end

@testitem "md input: spectrum" begin
    using QuantumEngine.Dynamics: _write_spectrum
    using PureAtomistic.Analysis: vacf!, velocity_spectrum!
    using PureAtomistic.IO: Frame
    m = [7.0, 1.0]
    frame(t) = Frame(["Li", "H"], zeros(3, 2); velocities = [cos(0.3t) 2cos(0.7t); 0 sin(0.2t); 0.1 0], time = 0.5t)
    mktempdir() do dir
        file = joinpath(dir, "s.csv")
        for (n, nlags) in ((3, 3), (7, 4), (12, 6))
            frames = frame.(0:(n - 1))
            _write_spectrum(file, frames, m)
            lags, c, x = zeros(nlags), zeros(nlags), zeros(801)
            vacf!(lags, c, zeros(20_000), frames; masses = m)
            velocity_spectrum!(x, 0.0:5.0:4000.0, lags, c)
            lines = readlines(file)
            @test lines[1] == "wavenumber,intensity"
            rows = [parse.(Float64, split(l, ',')) for l in lines[2:end]]
            @test first.(rows) == 0.0:5.0:4000.0 && maximum(abs, last.(rows) .- x) <= 1.0e-12 * maximum(abs, x)
        end
        # Too few frames, and atoms at rest: no rows, and none of the file before.
        rest = [Frame(["Li", "H"], zeros(3, 2); velocities = zeros(3, 2), time = 0.5t) for t in 0:4]
        for frames in (frame.(0:1), rest)
            _write_spectrum(file, frames, m)
            @test readlines(file) == ["wavenumber,intensity"]
        end
    end
end

@testitem "md input: refused runs" setup = [MDInput] begin
    using QuantumEngine.Dynamics: _run_settings, md_from_input
    using QuantumEngine.Input: parse_input
    settings(path; output = nothing) = _run_settings(path, parse_input(path).input, output)
    mktempdir() do dir
        path = joinpath(dir, "a.inp")
        h2 = "geometry bohr\nH 0 0 0\nH 0 0 1.5\nend\nbasis sto-3g\n"
        write(path, "run md\nmethod hf\nthermostat nose_hoover\n" * h2)
        @test_throws "use the chain, thermostat = :nhc" settings(path)
        # Nothing is written before the checks.
        @test readdir(dir) == ["a.inp"]
        # A molecule file is an input too, and its trajectory would replace it.
        xyz = joinpath(dir, "m.xyz")
        write(xyz, "2\nh2\nH 0 0 0\nH 0 0 0.8\n")
        @test_throws "would overwrite the input file" settings(xyz)
        @test read(xyz, String) == "2\nh2\nH 0 0 0\nH 0 0 0.8\n"
        write(path, "run md\nmethod hf\n" * h2)
        @test_throws "would overwrite the input file" settings(path; output = path)
        @test_throws "would overwrite the input file" md_from_input(path; output = path)
        @test_throws "two outputs of the run have the name" settings(path; output = joinpath(dir, "b.xyz"))
        @test sort(readdir(dir)) == ["a.inp", "m.xyz"]
    end
end

@testitem "TrimCheck: molecular dynamics from an input file" tags = [:checks] begin
    using TrimCheck
    @validate(
        init = begin
            using QuantumEngine
            include(joinpath(pkgdir(QuantumEngine), "test", "trim_patches.jl"))
            using QuantumEngine.Dynamics: md_from_input
            run_input(path, output) = md_from_input(path; output)
        end,
        run_input(String, Nothing),
        run_input(String, String),
    )
end
