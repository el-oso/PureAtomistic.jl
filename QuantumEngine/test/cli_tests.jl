@testmodule CommandLine begin
    using QuantumEngine.CLI: run_command
    # The line before the log of a run on standard output.
    banner(file) = "quantum_engine $(pkgversion(parentmodule(run_command))): $file, $(Threads.nthreads()) threads\n"
    # The exit code of a command line with what it writes to standard output and standard error.
    function command(args::String...)
        return mktempdir() do dir
            out, err = joinpath(dir, "out"), joinpath(dir, "err")
            code = open(out, "w") do o
                open(err, "w") do e
                    redirect_stdio(() -> run_command(collect(String, args)); stdout = o, stderr = e)
                end
            end
            (code, read(out, String), read(err, String))
        end
    end
end

@testitem "cli: arguments" tags = [:checks] begin
    using QuantumEngine: Input, NotImplemented
    using QuantumEngine.CLI: Arguments, apply_overrides, parse_arguments
    read_words(words...) = parse_arguments(collect(String, words))
    value(name, a) = getfield(a, Symbol(replace(name, '-' => '_')))
    # Every option with a value in its spellings: name, letter, word and the value it stands for.
    cases = [
        ("method", "m", "PBE0", Input.MethodSpec(Input.PBE0, Input.AutoReference, (0, 0), 0.0)),
        ("method", "m", "libxc_gga 101 130", Input.MethodSpec(Input.LIBXC_GGA, Input.AutoReference, (101, 130), 0.0)),
        ("basis", "b", "6-31g*", "6-31g*"), ("aux-basis", "", "def2-jk", "def2-jk"), ("mode", "M", "optfreq", Input.OptFreq),
        ("mode", "M", "singlepoint", Input.SinglePoint), ("mode", "M", "Transition_State", Input.TransitionState), ("mode", "M", "uv", Input.TDDFT),
        ("max-iter", "", "7", 7), ("convergence", "c", "0.5", 0.5), ("vdw-kernel", "", "d3bj", Input.D3BJ),
        ("hubbard", "", "Fe:5.0, O:-2", [Input.HubbardU("Fe", 5.0), Input.HubbardU("O", -2.0)]), ("field", "", "-0.25 0 0.5", [-0.25, 0.0, 0.5]),
        ("tddft-states", "", "3", 3), ("compute-mode", "", "hybrid", Input.Hybrid), ("verbosity", "v", "0", 0), ("memory-limit", "", "2", 2_000_000),
    ]
    for (name, letter, word, x) in cases
        for a in (read_words("run", "a.inp", "--$name", word), read_words("--$name=$word", "a.inp"), (isempty(letter) ? () : (read_words("-$letter", word, "a.inp"),))...)
            @test (a.command, a.file, a.given) == (:run, "a.inp", [name])
            @test isequal(value(name, a), x)
            # No other field changes.
            @test all(f -> f in (:file, :given, Symbol(replace(name, '-' => '_'))) || isequal(getfield(a, f), getfield(Arguments(), f)), fieldnames(Arguments))
        end
    end
    a = read_words("run", "--dispersion", "--gpu", "--analytical-hessian", "--lenient", "a.inp")
    @test (a.dispersion, a.compute_mode, a.lenient) == (true, Input.GPU, true)
    a = read_words("aimext", "a.inp", "-r", "0.25", "-o", "b.ext")
    @test (a.command, a.resolution, a.output) == (:aimext, 0.25, "b.ext")
    @test read_words("aimqb", "--sumviz", "a.inp").command === :aimqb
    @test read_words("md", "a.inp").command === :md
    # The words given are not changed, and a value may start with a dash or hold an equals sign.
    words = ["--basis=a=b", "a.inp"]
    @test parse_arguments(words).basis == "a=b" && words == ["--basis=a=b", "a.inp"]
    # An option replaces the setting of the input in a copy.
    inp = Input.parse_inp("basis sto-3g\ngeometry angstrom\nH 0 0 0\nH 0 0 0.74\nend\n").input
    @test apply_overrides(read_words("a.inp", "-b", "3-21g"), inp).basis == "3-21g" && inp.basis == "sto-3g"
    # Help and version.
    @test (read_words("--help").command, read_words("-h").topic) == (:help, :none)
    @test read_words("aimint", "a.inp", "-h").topic === :aimint
    @test read_words("run", "-h").topic === :run
    @test all(w -> read_words(w).command === :version, ("version", "--version", "-V"))
    # Errors.
    for (words, message) in [
            ([], "cli: no input file"), (["run"], "cli: no input file"), (["a.inp", "b.inp"], "cli: two input files"),
            (["a.inp", "--foo"], "cli: unknown option --foo"), (["a.inp", "-x"], "cli: unknown option -x"), (["a.inp", "--foo=1"], "cli: unknown option --foo;"),
            (["a.inp", "-m"], "cli: -m needs a value NAME"), (["a.inp", "--dispersion=1"], "cli: --dispersion takes no value"),
            (["a.inp", "-v", "1", "--verbosity=1"], "cli: --verbosity is given twice"), (["a.inp", "-r", "1"], "cli: -r is not an option of `run`, only of aimext, aimint, aimqb"),
            (["aimqb", "a.inp", "-o", "b"], "cli: -o is not an option of `aimqb`"), (["md", "a.inp", "-M", "sp"], "cli: -M is not an option of `md`"),
            (["a.inp", "-v", "-1"], "cli: --verbosity takes an integer of at least 0"), (["a.inp", "--max-iter", "1.5"], "cli: --max-iter takes an integer"),
            (["a.inp", "-c", "x"], "cli: --convergence takes finite numbers"), (["a.inp", "-c", "0"], "cli: --convergence takes a positive number"),
            (["a.inp", "-c", "Inf"], "cli: --convergence takes finite numbers"), (["a.inp", "--memory-limit", "0"], "cli: --memory-limit takes a positive number"),
            (["a.inp", "-m", "foo"], "cli: unknown value `foo` of --method; accepted: rhf, uhf"), (["a.inp", "-M", "foo"], "of --mode; accepted: sp, "),
            (["a.inp", "--vdw-kernel", "foo"], "of --vdw-kernel; accepted: d2"), (["a.inp", "--compute-mode", "foo"], "accepted: cpu, gpu, hybrid"),
            (["a.inp", "--gpu", "--compute-mode", "cpu"], "cli: --gpu and --compute-mode are both given"), (["a.inp", "--field", "1 2"], "cli: --field takes three numbers"),
            (["a.inp", "--hubbard", "Fe"], "cli: --hubbard takes a list"), (["a.inp", "--hubbard", "Fe:x"], "cli: --hubbard takes finite numbers"),
            (["a.inp", "--hubbard", "Fe:1,fe:2"], "cli: --hubbard gives Fe twice"), (["a.inp", "--hubbard", "Xx:1"], "Xx"), (["version", "a.inp"], "cli: `version` takes no words"),
        ]
        @test_throws message parse_arguments(collect(String, words))
        @test_throws ArgumentError parse_arguments(collect(String, words))
    end
    for (words, message) in [
            (["gui"], "the command `gui`"), (["plot"], "the command `plot`"), (["a.inp", "--kgrid", "2 2 2"], "--kgrid: plane waves"), (["a.inp", "--kpath=G X"], "--kpath: plane waves"),
            (["a.inp", "--forward-hessian"], "--forward-hessian"), (["aimext", "a.inp", "--no-rcp"], "--no-rcp"), (["aimext", "a.inp", "--no-ccp"], "--no-ccp"),
            (["aimint", "a.inp", "--no-deloc"], "--no-deloc"),
        ]
        @test_throws message parse_arguments(words)
        @test_throws NotImplemented parse_arguments(words)
    end
end

@testitem "cli: overrides" tags = [:checks] begin
    using QuantumEngine: Input, InputError
    using QuantumEngine.CLI: apply_overrides, parse_arguments
    h2 = "geometry angstrom\nH 0 0 0\nH 0 0 0.74\nend\n"
    body = "basis sto-3g\nmethod hf\nverbosity 2\ntddft_states 5\nhubbard\nfe 5.0\nO 4.0\nend\n" * h2
    inp = Input.parse_inp(body).input
    override(words...) = apply_overrides(parse_arguments(["a.inp", words...]), inp)
    # The fields that an option changes, with their new values; every other field keeps the value of the file.
    changed(words...) = (new = override(words...); Dict(f => getfield(new, f) for f in fieldnames(Input.InputFile) if !isequal(getfield(new, f), getfield(inp, f))))
    @test override("--memory-limit", "5", "--lenient", "--analytical-hessian") === inp
    for (words, fields) in [
            (["-m", "pbe"], Dict(:method => Input.method_word(["pbe"]))), (["-b", "3-21G"], Dict(:basis => "3-21g")),
            (["--aux-basis", "def2-jk"], Dict(:aux_basis => "def2-jk", :use_ri_j => true)), (["-M", "opt"], Dict(:run_mode => Input.Optimization)),
            (["--max-iter", "7"], Dict(:max_iterations => 7)), (["-c", "1e-8"], Dict(:scf_convergence => 1.0e-8)), (["--dispersion"], Dict(:dispersion => true)),
            (["--vdw-kernel", "d3bj"], Dict(:vdw_kernel => Input.D3BJ)), (["--field", "0 0 0.01"], Dict(:electric_field => [0, 0, 0.01])),
            (["--tddft-states", "3"], Dict(:tddft_states => 3)), (["-v", "0"], Dict(:verbosity => 0)), (["--gpu"], Dict(:compute_mode => Input.GPU)),
            (["--compute-mode", "hybrid"], Dict(:compute_mode => Input.Hybrid)),
            (["--hubbard", "O:2.0,H:1"], Dict(:hubbard => [Input.HubbardU("fe", 5.0), Input.HubbardU("O", 2.0), Input.HubbardU("H", 1.0)])),
            (["--hubbard", "Fe:1"], Dict(:hubbard => [Input.HubbardU("O", 4.0), Input.HubbardU("Fe", 1.0)])),
        ]
        @test changed(words...) == fields
    end
    triplet = Input.parse_inp("multiplicity 3\n" * h2).input
    @test_throws "input: a.inp: method `rhf` requests a restricted reference" apply_overrides(parse_arguments(["a.inp", "-m", "rhf"]), triplet)
end

# The command line gives the workers of the exchange-correlation potential one BLAS thread when OpenBLAS serves the products and the user has
# set no number of threads. The number comes back after the workers, also after an error, and without the command line it stays as it is.
@testitem "cli: one BLAS thread" tags = [:checks] begin
    using LinearAlgebra: BLAS
    using QuantumEngine: CLI, DFT, Integrals
    using StrictModeTest: test_signatures
    struct Probe
        seen::Vector{Int}
        fails::Bool
    end
    function Integrals.chunk!(job::Probe, ::Int, c::Int)
        job.seen[c] = BLAS.get_num_threads()
        job.fails && c == 2 && error("probe")
        return nothing
    end
    names = ("OPENBLAS_NUM_THREADS", "GOTO_NUM_THREADS", "OMP_NUM_THREADS")
    unset = [name => nothing for name in names]
    openblas = occursin("openblas", BLAS.lbt_find_backing_library("dgemm_", :ilp64).libname)
    @test withenv(CLI._one_blas_thread, unset...) == openblas
    @test !any(name -> withenv(CLI._one_blas_thread, unset..., name => "3"), names)
    # Another function behind `dgemm_`, with OpenBLAS still loaded, counts as another library.
    forward = BLAS.lbt_get_forward("dgemm_", :ilp64)
    try
        BLAS.lbt_set_forward("dgemm_", BLAS.lbt_get_forward("sgemm_", :ilp64), :ilp64)
        @test !withenv(CLI._one_blas_thread, unset...)
    finally
        BLAS.lbt_set_forward("dgemm_", forward, :ilp64)
    end
    @test !DFT.ONE_BLAS_THREAD[]
    before = BLAS.get_num_threads()
    pool = Integrals.ChunkWorkers{Probe}(2)
    try
        BLAS.set_num_threads(2)
        for (one, seen) in ((false, [2, 2]), (true, [1, 1]))
            DFT.ONE_BLAS_THREAD[] = one
            job = Probe([0, 0], false)
            DFT._run_workers!(pool, job, 2)
            @test job.seen == seen && BLAS.get_num_threads() == 2
        end
        @test_throws "probe" DFT._run_workers!(pool, Probe([0, 0], true), 2)
        @test BLAS.get_num_threads() == 2
    finally
        DFT.ONE_BLAS_THREAD[] = false
        BLAS.set_num_threads(before)
        close(pool)
    end
    # `version` runs nothing; the entry sets the value before it reads the words.
    try
        @test withenv(() -> redirect_stdio(() -> CLI.main(["version"]); stdout = devnull), unset...) == 0
        @test DFT.ONE_BLAS_THREAD[] == openblas
    finally
        DFT.ONE_BLAS_THREAD[] = false
    end
    signatures = [(CLI._one_blas_thread, ()), (CLI._openblas_serves, ()), (DFT._run_workers!, (Integrals.ChunkWorkers{Probe}, Probe, Int))]
    @test all(f -> f.status === :pass, test_signatures(signatures; guarantees = (:typestable, :noboxing)))
end

@testitem "cli: usage" tags = [:checks] begin
    using QuantumEngine.CLI: CLI, parse_arguments, usage
    using QuantumEngine: NotImplemented
    # The help text of a command names exactly the options its reader accepts.
    for command in (:run, :md, :aimext, :aimint, :aimqb)
        text = usage(command)
        for o in CLI._OPTIONS
            listed = occursin(Regex("--" * o.name * "( |\$)", "m"), text)
            words = [String(command), "a.inp", "--" * o.name]
            isempty(o.value) || push!(words, "1")
            known = try
                parse_arguments(words)
                true
            catch e
                !(e isa NotImplemented) && !occursin("is not an option", sprint(showerror, e))
            end
            @test listed == known
        end
    end
    @test all(c -> occursin("\n  $c ", usage(:none)), (:run, :md, :aimext, :aimint, :aimqb, :version))
    @test startswith(usage(:version), "usage: quantum_engine version\n")
end

@testitem "cli: exit codes" tags = [:checks] begin
    using QuantumEngine
    using QuantumEngine.CLI: CLI, exit_code
    using QuantumEngine.Dynamics: MDStepError
    using QuantumEngine.Errors: JSONSyntaxError
    using QuantumEngine.Geometry: OptimizationStepError
    cases = [
        (InputError("a.inp", 3, "x"), 1, "input: a.inp:3: x"), (BasisError("x"), 1, "basis: x"), (JSONSyntaxError(4, "x"), 1, "json: invalid JSON at byte position 4: x"),
        (ArgumentError("cli: x"), 1, "cli: x"), (SystemError("opening file \"a\"", 2), 1, "io: opening file \"a\": $(Libc.strerror(2))"), (Base.IOError("write: x", -5), 1, "io: write: x"),
        (SCFNotConverged("x"), 2, "scf: x"), (SCFCancelled("x"), 2, "scf: x"), (OptimizationFailed("x"), 2, "optimization: x"), (NumericalError("x"), 2, "numerical: x"),
        (NotImplemented("7", "x"), 3, "not implemented (7): x"), (FunctionalUnavailable(:scan, ["a"], "7"), 3, "dft: method scan needs a (7)"),
    ]
    failure = OptimizationFailed("failed at step 2")
    for (e, code, text) in cases
        @test exit_code(e) == code
        @test CLI._error_text(e) == text
        # The error of a step has the code and the text of its cause.
        @test exit_code(MDStepError(5, e)) == code && exit_code(OptimizationStepError(failure, e)) == code
        @test CLI._error_text(MDStepError(5, e)) == "dynamics: step 5 failed: " * text
        @test CLI._error_text(OptimizationStepError(failure, e)) == "optimization: failed at step 2: " * text
    end
    # The package throws none of these: they are defects and have no one-line message.
    for e in (BoundsError([1], 2), DomainError(-1.0), ArgumentError(lazy"x"))
        @test exit_code(e) == 1
        @test all(isempty, map(CLI._error_text, (e, MDStepError(5, e), OptimizationStepError(failure, e))))
    end
end

@testitem "cli: refusals" tags = [:checks] setup = [CommandLine] begin
    using .CommandLine: banner, command
    using QuantumEngine.CLI: usage
    cd(mktempdir()) do
        h2 = "basis sto-3g\nmethod hf\ngeometry angstrom\nH 0 0 0\nH 0 0 0.74\nend\n"
        foreach(m -> write("$m.inp", "run $m\n" * h2), ("nmr", "nbo", "bands", "dos"))
        write("spectroscopy.inp", "run spectroscopy\ntddft_triplets true\n" * h2)
        write("h2.inp", h2)
        write("bad.inp", "foo 1\n" * h2)
        write("wfx.inp", "export_wfx true\n" * h2)
        write("opt.inp", "run opt\nexport_molden true\n" * h2)
        write("neb.inp", "run neb\nexport_molden true\n" * h2 * "product_geometry angstrom\nH 0 0 0\nH 0 0 0.8\nend\n")
        write("a.yaml", "")
        files = readdir()
        for (words, code, message) in [
                (["gui"], 3, "not implemented (17-cli-build): the command `gui`"), (["plot"], 3, "not implemented"), (["h2.inp", "--kgrid", "2 2 2"], 3, "not implemented (15-planewaves): --kgrid"),
                (["h2.inp", "--forward-hessian"], 3, "not implemented"), (["none.inp"], 1, "io: opening file \"none.inp\""), (["a.yaml"], 1, "input: a.yaml: YAML input"),
                (["bad.inp"], 1, "input: bad.inp:1: "), (["run", "nmr.inp"], 3, "not implemented (24"), (["wfx.inp"], 3, "not implemented (17-cli-build): export_wfx"), (["md", "wfx.inp"], 3, "not implemented (17-cli-build): export_wfx"), (["nbo.inp"], 3, "not implemented (13"), (["bands.inp"], 3, "not implemented (15"),
                (["dos.inp"], 3, "not implemented (15"), (["spectroscopy.inp"], 1, "response: run_mode spectroscopy gives the singlets"), (["h2.inp", "--foo"], 1, "cli: unknown option --foo"),
                (["neb.inp"], 3, "not implemented (17-cli-build): export_molden"), (["opt.inp", "-b", "none"], 1, "basis: "),
                (["aimext", "h2.inp", "-o", "h2.txt"], 1, "cli: the report of `aimext`"), (["aimint", "h2.inp", "-o", ".int"], 1, "cli: the report of `aimint`"),
                (["h2.inp", "--gpu"], 1, "scf: compute_mode gpu needs a backend: "), (["h2.inp", "-m", "ccsd-f12"], 3, "not implemented (22"), (["h2.inp", "-M", "nmr"], 3, "not implemented (24"),
            ]
            c, out, err = command(words...)
            @test c === Cint(code)
            @test (isempty(out) || out == banner(only(filter(endswith(".inp"), words)))) && startswith(err, message) && count('\n', err) == 1
        end
        # Nothing is written before a refusal.
        @test readdir() == files
    end
    # Lenient reading takes the unknown keyword with a warning; the run mode is refused after it.
    cd(mktempdir()) do
        write("bad.inp", "foo 1\nrun nmr\nbasis sto-3g\ngeometry angstrom\nH 0 0 0\nH 0 0 0.74\nend\n")
        c, out, err = command("bad.inp", "--lenient")
        @test c == 3 && out == banner("bad.inp") && occursin(r"^warning: input: bad.inp:1: .*foo.*\nnot implemented \(24"s, err)
        # An override checks the input again: the warning of the file for the atom index is written once, that for the new method is added.
        write("index.inp", "run nmr\nmultiplicity 3\nfragments 0;9\nbasis sto-3g\ngeometry angstrom\nH 0 0 0\nH 0 0 0.74\nend\n")
        c, out, err = command("index.inp", "--lenient", "-m", "rhf")
        @test c == 3 && count("`fragments`", err) == 1 && count("requests a restricted reference", err) == 1 && count("warning: ", err) == 2
    end
    @test command() == (1, "", usage(:none))
    c, out, err = command("--version")
    @test (c, out, err) == (0, "quantum_engine $(pkgversion(QuantumEngine))\n", "")
    c, out, err = command("run", "-h")
    @test c == 0 && startswith(out, "usage: quantum_engine run") && isempty(err)
end

# Whole runs in this process: the function of the run mode is called, with its files beside the input and its log on standard output after one line, and the exit
# codes 0 and 2.
@testitem "cli: runs" tags = [:checks] setup = [CommandLine] begin
    using .CommandLine: banner, command
    using QuantumEngine.IO: read_molden
    h2(mode, settings = "") = "run $mode\nbasis sto-3g\nmethod hf\n$(settings)geometry angstrom\nH 0 0 0\nH 0 0 0.74\nend\n"
    cd(mktempdir()) do
        write("sp.inp", h2("sp"))
        write("hard.inp", h2("sp", "max_iterations 1\n"))
        @test command("run", "sp.inp", "--memory-limit", "100") == (0, banner("sp.inp") * read("sp.log", String), "")
        @test occursin("Total Energy", read("sp.log", String))
        c, out, err = command("hard.inp")
        @test c == 2 && out == banner("hard.inp") * read("hard.log", String) && startswith(err, "scf: ") && count('\n', err) == 1
        c, out, err = command("hard.inp", "-v", "3")
        @test c == 2 && occursin(r"^scf: .*\nbacktrace:\n\S+ at .*:\d+", err) && occursin("\nrun_command at ", err)
        # No line but those of the level Low without verbosity.
        @test command("sp.inp", "-v", "0") == (0, read("sp.log", String), "") && !occursin("Total Energy", read("sp.log", String))
        last_lines(file, n) = last(readlines(file), n)
        threads = "  Worker threads: $(Threads.nthreads())"
        @test command("sp.inp", "-M", "opt") == (0, banner("sp.inp") * read("sp.log", String), "")
        @test occursin("Run Mode:     Optimization\n", read("sp.log", String)) && occursin("\n[OPT] Step   1:", read("sp.log", String)) && isfile("sp.xyz")
        @test occursin("\n  Total Energy: ", read("sp.log", String)) && last_lines("sp.log", 2) == [threads, "✓ Wrote sp.xyz"]
        @test command("sp.inp", "-M", "freq") == (0, banner("sp.inp") * read("sp.log", String), "")
        @test occursin("THERMOCHEMI", read("sp.log", String)) && last_lines("sp.log", 1) == [threads]
        @test command("aimext", "sp.inp", "-r", "0.4", "-o", "report.ext") == (0, banner("sp.inp") * read("report.log", String), "")
        @test isfile("report.ext") && !isfile("report.int")
        # The exports of an optimization are those of its final geometry, and the single point that writes them continues the log.
        write("opt.inp", h2("opt", "export_molden true\nexport_cube true\n"))
        @test command("opt.inp") == (0, banner("opt.inp") * read("opt.log", String), "")
        log = read("opt.log", String)
        @test occursin("\n[OPT] Step   1:", log) && occursin("SINGLE POINT AT THE FINAL GEOMETRY", log)
        # The summary and the tables stand in it once, the tables above the single point.
        @test count("CALCULATION SUMMARY", log) == count("\nORBITAL ENERGIES\n", log) == count("\nDIPOLE MOMENT\n", log) == 1
        @test findfirst("ORBITAL ENERGIES", log) < findfirst("SINGLE POINT", log)
        @test last_lines("opt.log", 2) == ["✓ Wrote opt.cube", "✓ Wrote opt.molden"]
        distance(atoms) = abs(atoms[1].position[3] - atoms[2].position[3])
        frame = [parse(Float64, split(l)[4]) for l in last_lines("opt.xyz", 2)]
        @test distance(open(read_molden, "opt.molden").atoms) / QuantumEngine.Units.ANGSTROM_TO_BOHR ≈ abs(frame[1] - frame[2]) atol = 1.0e-6
        energies = [parse(Float64, m[1]) for m in eachmatch(r"  Total Energy:\s+(\S+) Hartree", log)]
        @test length(energies) == 2
        @test energies[1] ≈ energies[2] atol = 1.0e-8
        # A reaction path that ends at its largest number of points gives a warning and the code 0. Linear water is a saddle of its bend.
        write("path.inp", "run irc\nirc_points 1\nirc_direction forward\nbasis sto-3g\nmethod hf\ngeometry angstrom\nO 0 0 0\nH 0 0 0.94\nH 0 0 -0.94\nend\n")
        @test command("path.inp") == (0, banner("path.inp") * read("path.log", String), "warning: a branch of the path ends at its last point, not at a minimum\n")
        @test occursin(r"\nIRC forward    1: s =   0\.1000 E = +-7\d\.\d{10}\n", read("path.log", String))
        @test last_lines("path.log", 2) == ["✓ Wrote path_irc_path.xyz", "✓ Wrote path_irc_profile.csv"] && isfile("path_irc_path.xyz")
    end
end

# The run modes that "cli: runs" leaves to their own functions, each on the smallest input that runs it: a band, a saddle point search, the excited
# states and the spectra, a counterpoise run and an ONIOM point and optimization. Each ends with the code 0 and a log of its mode.
@testitem "cli: runs of the other modes" tags = [:checks] setup = [CommandLine] begin
    using .CommandLine: command
    h2 = "basis sto-3g\nmethod rhf\ngeometry bohr\nH 0 0 -0.75\nH 0 0 0.75\nend\n"
    h2_6 = replace(h2, "sto-3g" => "6-31g")
    pair = "basis sto-3g\nmethod rhf\ngeometry bohr\nH 0.0 0.0 -0.7\nH 0.0 0.0 0.7\nH 3.58 0.0 -0.56\nH 4.42 0.0 0.56\nend\n"
    saddle = "charge 0\nmultiplicity 2\nbasis sto-3g\nmethod uhf\ngeometry angstrom\nH 0.0 0.0 0.514879\nH 0.0 0.0 1.42877847\nH 0.0 0.0 2.34267794\nend\n"
    oniom = "oniom\nhigh hf\nlow hf\nmodel_atoms 1 2\nend\n"
    water = "basis sto-3g\nmethod rhf\ngeometry angstrom\nO 0.0 0.0 0.0\nH 0.96 0.0 0.0\nH -0.24 0.93 0.0\nend\n"
    cases = (
        ("neb", "run neb\nneb_images 3\n" * h2 * "product_geometry bohr\nH 0 0 -0.8\nH 0 0 0.8\nend\n", "NudgedElasticBand"),
        ("ts", "run ts\n" * saddle, "TransitionStateSearch"),
        ("tddft", "run tddft\nnum_tddft_states 1\n" * h2_6, "TDDFT"),
        ("spectroscopy", "run spectroscopy\nnum_tddft_states 1\n" * h2_6, "Spectroscopy"),
        ("bsse", "run bsse\nfragments 0,1;2,3\n" * pair, "BSSE"),
        ("oniom", oniom * pair, "SinglePoint"),
        ("oniom_opt", "run opt\n" * oniom * water, "Optimization"),
    )
    cd(mktempdir()) do
        for (name, text, mode) in cases
            write("$name.inp", text)
            c, out, err = command("$name.inp")
            @test c == 0 && (isempty(err) || startswith(err, "warning: the band is not converged"))
            @test occursin("Run Mode:     $mode\n", read("$name.log", String))
        end
    end
end

# The runner prints its progress lines (QE_PROGRESS=1) from a task of its own; a command that redirects the streams of the process, as `command`
# does, must not capture them as its standard error.
@testitem "cli: a redirect of the streams does not capture the progress lines" tags = [:checks] begin
    captured = mktemp() do path, io
        redirect_stdio(; stdout = devnull, stderr = io) do
            wait(Threads.@spawn Main.progress_line("RUNNING cli: a progress line during a redirect"))
        end
        flush(io)
        read(path, String)
    end
    @test isempty(captured)
end

# The oracle's example gives its stored energy, read from standard output by the extractor of the oracle's outputs.
@testitem "cli: energy line" tags = [:checks] setup = [CommandLine, OracleHarness] begin
    using .CommandLine: command
    cd(mktempdir()) do
        cp(joinpath(OracleHarness.ORACLE_DIR, "inputs", "examples", "h2.inp"), "h2.inp")
        c, out, err = command("run", "h2.inp")
        case = "h2_rhf_sto3g_1e10"
        @test c == 0 && isempty(err)
        @test OracleHarness.total_energy(out) ≈ OracleHarness.reference(case, "total_energy") atol = OracleHarness.tolerance(case, "total_energy")
    end
end

# The program's standard output and reports, read by the extractors of the oracle's outputs, give the stored values of the oracle within their tolerance rows. The
# program optimizes further than the oracle, whose last energy still holds the part g²/2k of its remaining gradient g along the bond, with the force constant k of its
# own frequency run in the same method and basis set: that part is taken off the stored energy, and the gradient norm may only be smaller. The norm is that of both
# atoms, whose gradients are opposite, so g² is half its square, and k is the mass-weighted eigenvalue times the reduced mass, half the mass of one atom.
@testitem "cli: oracle outputs" tags = [:checks] setup = [CommandLine, OracleHarness] begin
    using .CommandLine: command
    using .OracleHarness: captured, captured_quantities, case_command, case_input, case_table, eigenvalues, opt_steps, quantity, tolerance, total_energy
    using QuantumEngine.Units: element
    settings(case) = (inp = QuantumEngine.Input.parse_inp(case_input(case)).input; (inp.method, inp.basis))
    @test isequal(settings("h2_opt"), settings("h2_rhf_sto3g_freq"))
    k = only(eigenvalues(read(captured("h2_rhf_sto3g_freq.log"), String))) * element(1).mass_average / 2
    remainder = last(opt_steps(read(captured("h2_opt.log"), String))).gnorm^2 / 2 / 2k
    cd(mktempdir()) do
        for case in ("h2_rhf_sto3g_1e10", "h2_opt", "h2_rhf_sto3g_freq", "h2_qtaim")
            write("$case.inp", case_input(case))
            c, out, err = command(case_command(case), "$case.inp")
            @test c == 0 && isempty(err)
            for key in captured_quantities(case)
                ours, stored, tol = quantity(case, key, out, out, "."), case_table(case)[key], tolerance(case, key)
                println("cli: $case $key: $ours against $stored, tolerance $tol")
                if key == "opt_gnorm"
                    @test ours <= stored + tol
                else
                    expected = key == "opt_energy" ? stored - remainder : stored
                    @test length(ours) == length(expected) && all(abs.(ours .- expected) .<= tol)
                    # The final results hold the energy of the last step, whose line has 10 decimals.
                    key == "opt_energy" && @test abs(total_energy(out) - ours) <= 1.0e-10
                end
            end
        end
    end
end

# The first cells of a table of the manual name every option, every word of a run mode and every setting of an input file, and nothing else.
@testitem "cli: manual tables" tags = [:checks] begin
    using QuantumEngine: Input
    using QuantumEngine.CLI: CLI
    lines = readlines(joinpath(pkgdir(QuantumEngine), "docs", "src", "cli.md"))
    function table(head)
        i = findfirst(startswith("| $head |"), lines)
        return isnothing(i) ? SubString{String}[] : split.(collect(Iterators.takewhile(startswith('|'), lines[(i + 2):end])), '|')
    end
    words(rows) = sort!([String(m[1]) for r in rows for m in eachmatch(r"`([^`]+)`", r[2])])
    spellings(o) = isempty(o.letter) ? ["--" * o.name] : ["--" * o.name, "-" * o.letter]
    options = table("Option")
    refused(r) = occursin("refused", r[4])
    @test words(filter(!refused, options)) == sort!(["--help"; "-h"; reduce(vcat, [spellings(o) for o in CLI._OPTIONS if isempty(o.section)])])
    @test words(filter(refused, options)) == sort!(reduce(vcat, [spellings(o) for o in CLI._OPTIONS if !isempty(o.section)]))
    @test words(table("Run mode")) == sort(Input.accepted_run_modes())
    @test words(table("Setting")) == sort!(collect(String, map(string, fieldnames(Input.InputFile))))
end

# The program as a process: the module is started by the option `-m`, as in the app, and the exit code of `main` is that of the process. In the test environment,
# not in that of the app, StrictMode writes a block of lines to standard error when it is loaded; without it standard error holds the errors of the program alone.
@testitem "cli: process" tags = [:checks] begin
    using TOML
    cd(mktempdir()) do
        function process(words)
            local code, out, err # Three calls run side by side, and the block below has variables of the same names.
            cmd = `$(Base.julia_cmd()) --code-coverage=none --startup-file=no --project=$(Base.active_project()) -m QuantumEngine.CLI $words`
            cmd = addenv(cmd, "JULIA_LOAD_PATH" => join(LOAD_PATH, Sys.iswindows() ? ";" : ":"))
            out, err = IOBuffer(), IOBuffer()
            code = run(pipeline(ignorestatus(cmd); stdout = out, stderr = err)).exitcode
            return code, String(take!(out)), replace(String(take!(err)), r"^┌ StrictMode: checks ENABLED.*\n(│.*\n)*└.*\n"m => ""; count = 1)
        end
        # What the app adds to this start is written in the project file of the package.
        project = TOML.parsefile(joinpath(pkgdir(QuantumEngine), "Project.toml"))
        @test project["apps"] == Dict("quantum_engine" => Dict("submodule" => "CLI", "julia_flags" => ["--threads=auto"]))
        @test project["preferences"]["StrictMode"] == Dict("banner" => false)
        write("h2.inp", "basis sto-3g\nmethod hf\ngeometry angstrom\nH 0 0 0\nH 0 0 0.74\nend\n")
        version, missing_file, (code, out, err) = asyncmap(process, (["version"], ["run", "none.inp"], ["h2.inp"]))
        @test version == (0, "quantum_engine $(pkgversion(QuantumEngine))\n", "")
        @test missing_file == (1, "", "io: opening file \"none.inp\": $(Libc.strerror(Libc.ENOENT))\n")
        @test iszero(code) && startswith(out, "quantum_engine ") && endswith(out, read("h2.log", String))
        # On macOS a run advises to load AppleAccelerate.
        @test Sys.isapple() ? startswith(err, "┌ Info: QuantumEngine computes faster on a Mac with Accelerate.") : isempty(err)
    end
end

# On macOS a process whose first run finds AppleAccelerate not loaded advises it, once; loaded before that run, also after QuantumEngine, it
# serves the matrix products and there is no advice. Elsewhere there is none.
@testitem "advice to load AppleAccelerate" tags = [:checks] begin
    using QuantumEngine: SCF
    using StrictModeTest: test_signatures
    environment = mktempdir()
    sep = Sys.iswindows() ? ";" : ":"
    # Two energies after the line `load`: the number of advices, the library of the products and the energies.
    function process(load)
        script = """
        using QuantumEngine, LinearAlgebra
        using QuantumEngine.SCF: run_scf, HartreeFock, PackedJK
        $load
        mol = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 1.4])])
        run() = run_scf(RestrictedReference(), mol, build_basis(mol, "sto-3g"), HartreeFock(PackedJK())).energy
        println(basename(BLAS.lbt_find_backing_library("dgemm_", :ilp64).libname), " ", all(e -> abs(e + 1.116714) < 1.0e-6, (run(), run())))
        """
        cmd = `$(Base.julia_cmd()) --code-coverage=none --startup-file=no --project=$(Base.active_project()) -e $script`
        err = IOBuffer()
        out = read(pipeline(addenv(cmd, "JULIA_LOAD_PATH" => join([LOAD_PATH; environment], sep)); stderr = err), String)
        return count("Pkg.add(\"AppleAccelerate\")", String(take!(err))), split(out)
    end
    advices, (library, right) = process("")
    @test (advices, right) == (Sys.isapple() ? 1 : 0, "true") && startswith(library, "libopenblas")
    if Sys.isapple()
        @test all(f -> f.status === :pass, test_signatures(Any[(SCF._advise_accelerate, ())]; guarantees = (:typestable, :noboxing)))
        run(pipeline(`$(Base.julia_cmd()) --startup-file=no --project=$environment -e "using Pkg; Pkg.add(\"AppleAccelerate\")"`; stdout = devnull, stderr = devnull))
        @test process("using AppleAccelerate") == (0, ["Accelerate", "true"])
    else
        @test !isdefined(SCF, :_advise_accelerate)
    end
end

# The function that each command and run mode calls, in a child process in which the functions of the modes record their call instead of
# running: `run_command` compiles in seconds there, without the code below them.
@testmodule RunStubs begin
    using QuantumEngine.CLI: CLI
    # A program that replaces the run functions by ones that print their arguments, defines `calls` and `body`, and
    # is completed by the calls of an item.
    const STUBS = raw"""
    using QuantumEngine.CLI: CLI
    const CALLS = String[]
    for f in (:oniom, :oniom_optimize, :neb, :irc, :md, :bsse)
        @eval CLI $(Symbol(:_run_, f))(inp::InputFile, path::String, nworkers::Int, memory_limit_bytes::Int) = (push!($CALLS, string($(string(f)), " ", inp.basis, " ", nworkers, " ", memory_limit_bytes)); 0)
    end
    # The runs with a final geometry move the first atom, take no exports, and fail for a basis set of the name 3-21g.
    for f in (:optimize, :ts, :freq, :tddft, :spectroscopy)
        @eval CLI function $(Symbol(:_run_, f))(inp::InputFile, path::String, nworkers::Int, memory_limit_bytes::Int)
            push!($CALLS, string($(string(f)), inp.export_molden || inp.export_cube ? " exports " : " ", inp.basis, " ", nworkers, " ", memory_limit_bytes))
            X = [a.position[k] for k in 1:3, a in inp.atoms]
            X[1, 1] = 7
            return (inp.basis == "3-21g" ? 2 : 0, _moved_atoms(Input.molecule(inp), X))
        end
    end
    @eval CLI function _run_point(inp::InputFile, path::String, append::Bool, lenient::Bool, nworkers::Int, memory_limit_bytes::Int)
        push!($CALLS, string(append ? "final " : "", lenient ? "lenient " : "", "point ", inp.basis, " ", nworkers, " ", memory_limit_bytes, append ? " at $(inp.atoms[1].position[1]) molden $(inp.export_molden) cube $(inp.export_cube)" : ""))
        return 0
    end
    @eval CLI _run_reports(a::Arguments, inp::InputFile, nworkers::Int, memory_limit_bytes::Int) = (push!($CALLS, string(a.command, " ", _report_log(a, inp), " ", inp.basis, " ", nworkers, " ", memory_limit_bytes)); 0)
    body(mode, more = "") = "run $mode\nbasis sto-3g\nmethod hf\n$(more)geometry angstrom\nH 0 0 0\nH 0 0 0.74\nend\n"
    cd(mktempdir()) do
        function calls(words...)
            empty!(CALLS)
            code = CLI.main(collect(String, words))
            println(join(words, ' '), " => ", join(CALLS, ','), " => ", code)
        end
    """
    # The lines that the program with `script` as its calls prints, and its standard error. A run with coverage counts the lines of the command line only:
    # replacing the run functions compiles their callers again, and with counters in the whole package that takes ten times as long as the rest of the item.
    function child(script::String)
        lines = iszero(Base.JLOptions().code_coverage) ? "none" : "@" * joinpath(pkgdir(CLI), "src", "cli")
        cmd = `$(Base.julia_cmd()) --code-coverage=$lines --threads=1 --startup-file=no --project=$(Base.active_project()) -e $(STUBS * script * "\nend\n")`
        err = IOBuffer()
        out = withenv(() -> read(pipeline(cmd; stderr = err), String), "JULIA_LOAD_PATH" => join(LOAD_PATH, Sys.iswindows() ? ";" : ":"))
        return split(out, '\n'), String(take!(err))
    end
    # What the function `f` prints when it is called.
    run(f, limit = 512_000_000; basis = "sto-3g") = "$f $basis 1 $limit"
end

# With exports a run takes none itself, and a single point at its final geometry follows when it converged.
@testitem "cli: exports after a run" tags = [:checks] setup = [RunStubs] begin
    using .RunStubs: child, run
    lines, _ = child(
        raw"""
        for mode in ("opt", "ts", "freq", "optfreq", "tddft", "spectroscopy")
            write("$mode-molden.inp", body(mode, "export_molden true\n"))
            calls("$mode-molden.inp")
        end
        write("opt-cube.inp", body("opt", "export_cube true\n"))
        foreach(w -> calls(w...), (("opt-cube.inp",), ("opt-molden.inp", "-b", "3-21g"), ("opt-molden.inp", "-b", "none")))
        """
    )
    final(f, molden, cube) = run(f) * "," * run("final point") * " at 7.0 molden $molden cube $cube"
    for (words, call, code) in (
            ("opt-molden.inp", final("optimize", true, false), 0), ("ts-molden.inp", final("ts", true, false), 0), ("freq-molden.inp", final("freq", true, false), 0),
            ("optfreq-molden.inp", final("freq", true, false), 0), ("tddft-molden.inp", final("tddft", true, false), 0), ("spectroscopy-molden.inp", final("spectroscopy", true, false), 0),
            ("opt-cube.inp", final("optimize", false, true), 0), ("opt-molden.inp -b 3-21g", run("optimize"; basis = "3-21g"), 2), ("opt-molden.inp -b none", "", 1),
        )
        @test "$words => $call => $code" in lines
    end
end

@testitem "cli: run modes" tags = [:checks] setup = [RunStubs] begin
    using .RunStubs: child, run
    lines, message = child(
        raw"""
        for mode in ("sp", "opt", "ts", "neb", "irc", "freq", "optfreq", "md", "tddft", "spectroscopy", "bsse", "qtaim", "nmr", "nbo", "bands", "dos")
            write("$mode.inp", body(mode))
            calls("$mode.inp")
        end
        foreach(w -> calls(w...), (("sp.inp", "--lenient"), ("md", "sp.inp"), ("aimext", "sp.inp"), ("aimint", "sp.inp", "-o", "r.int"), ("aimext", "sp.inp", "-o", "r.int"), ("sp.inp", "--memory-limit", "7"), ("sp.inp", "-M", "opt", "-b", "3-21G"), ("none.inp",), ("nmr.inp", "-v", "3"), ("--version",), ("--help",), ()))
        """
    )
    for (words, call, code) in (
            ("", "", 1), ("sp.inp", run("point"), 0), ("opt.inp", run("optimize"), 0), ("ts.inp", run("ts"), 0), ("neb.inp", run("neb"), 0), ("irc.inp", run("irc"), 0),
            ("freq.inp", run("freq"), 0), ("optfreq.inp", run("freq"), 0), ("md.inp", run("md"), 0), ("tddft.inp", run("tddft"), 0),
            ("spectroscopy.inp", run("spectroscopy"), 0), ("bsse.inp", run("bsse"), 0), ("qtaim.inp", run("aimqb qtaim.log"), 0), ("nmr.inp", "", 3), ("nbo.inp", "", 3),
            ("bands.inp", "", 3), ("dos.inp", "", 3), ("sp.inp --lenient", run("lenient point"), 0), ("md sp.inp", run("md"), 0), ("aimext sp.inp", run("aimext sp.log"), 0), ("aimint sp.inp -o r.int", run("aimint r.log"), 0), ("aimext sp.inp -o r.int", "", 1),
            ("sp.inp --memory-limit 7", run("point", 7_000_000), 0), ("sp.inp -M opt -b 3-21G", run("optimize"; basis = "3-21g"), 2), ("none.inp", "", 1), ("--version", "", 0), ("--help", "", 0),
        )
        @test "$words => $call => $code" in lines
    end
    @test "quantum_engine $(pkgversion(QuantumEngine)): sp.inp, 1 threads" in lines
    @test occursin("usage: quantum_engine [COMMAND]", message)
    @test occursin(r"the run mode `nmr`\nbacktrace:\n_run_file at .*:\d+", message) && count("backtrace:", message) == 1
    @test occursin("not implemented (24 magnetic properties): the run mode `nmr`", message) && occursin("io: opening file \"none.inp\"", message)
end

@testitem "cli: openblas does not serve dgemm" begin
    using LinearAlgebra: BLAS
    using QuantumEngine.CLI: _openblas_serves
    @test _openblas_serves()
    forward = BLAS.lbt_get_forward("dgemm_", :ilp64)
    other = BLAS.lbt_get_forward("dgemv_", :ilp64)
    @test forward != other
    # Pointing dgemm_ at another function stands for a second BLAS taking over the forward.
    BLAS.lbt_set_forward("dgemm_", other, :ilp64)
    try
        @test !_openblas_serves()
    finally
        BLAS.lbt_set_forward("dgemm_", forward, :ilp64)
    end
    @test _openblas_serves()
end
