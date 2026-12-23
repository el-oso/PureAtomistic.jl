@testmodule CommandLine begin
    using QuantumEngine.CLI: run_command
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
    using QuantumEngine.CLI: Arguments, parse_arguments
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
    a = read_words("run", "--dispersion", "--gpu", "--analytical-hessian", "a.inp")
    @test (a.dispersion, a.compute_mode) == (true, Input.GPU)
    a = read_words("aimext", "a.inp", "-r", "0.25", "-o", "b.ext")
    @test (a.command, a.resolution, a.output) == (:aimext, 0.25, "b.ext")
    @test read_words("aimqb", "--sumviz", "a.inp").command === :aimqb
    @test read_words("md", "a.inp").command === :md
    # The words given are not changed, and a value may start with a dash or hold an equals sign.
    words = ["--basis=a=b", "a.inp"]
    @test parse_arguments(words).basis == "a=b" && words == ["--basis=a=b", "a.inp"]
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
            (["aimint", "a.inp", "--no-deloc"], "--no-deloc"), (["a.inp", "--lenient"], "--lenient"),
        ]
        @test_throws message parse_arguments(words)
        @test_throws NotImplemented parse_arguments(words)
    end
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
    using .CommandLine: command
    cd(mktempdir()) do
        h2 = "basis sto-3g\nmethod hf\ngeometry angstrom\nH 0 0 0\nH 0 0 0.74\nend\n"
        foreach(m -> write("$m.inp", "run $m\n" * h2), ("nmr", "nbo", "bands", "dos"))
        write("spectroscopy.inp", "run spectroscopy\ntddft_triplets true\n" * h2)
        write("h2.inp", h2)
        write("bad.inp", "foo 1\n" * h2)
        write("wfx.inp", "export_wfx true\n" * h2)
        write("a.yaml", "")
        files = readdir()
        for (words, code, message) in [
                (["gui"], 3, "not implemented (17-cli-build): the command `gui`"), (["plot"], 3, "not implemented"), (["h2.inp", "--kgrid", "2 2 2"], 3, "not implemented (15-planewaves): --kgrid"),
                (["h2.inp", "--forward-hessian"], 3, "not implemented"), (["none.inp"], 1, "io: opening file \"none.inp\""), (["a.yaml"], 1, "input: a.yaml: YAML input"),
                (["bad.inp"], 1, "input: bad.inp:1: "), (["run", "nmr.inp"], 3, "not implemented (24"), (["wfx.inp"], 3, "not implemented (17-cli-build): the settings"), (["md", "wfx.inp"], 3, "not implemented (17-cli-build): the settings"), (["nbo.inp"], 3, "not implemented (13"), (["bands.inp"], 3, "not implemented (15"),
                (["dos.inp"], 3, "not implemented (15"), (["spectroscopy.inp"], 1, "response: run_mode spectroscopy gives the singlets"), (["h2.inp", "--foo"], 1, "cli: unknown option --foo"), (String[], 1, "cli: no input file"),
                (["aimext", "h2.inp", "-o", "h2.txt"], 1, "cli: the report of `aimext`"), (["aimint", "h2.inp", "-o", ".int"], 1, "cli: the report of `aimint`"),
                (["h2.inp", "-m", "pbe"], 3, "not implemented (17-cli-build): --method: give this setting in the input file"),
            ]
            c, out, err = command(words...)
            @test c === Cint(code)
            @test isempty(out) && startswith(err, message) && count('\n', err) == 1
        end
        # Nothing is written before a refusal.
        @test readdir() == files
    end
    c, out, err = command("--version")
    @test (c, out, err) == (0, "quantum_engine $(pkgversion(QuantumEngine))\n", "")
    c, out, err = command("run", "-h")
    @test c == 0 && startswith(out, "usage: quantum_engine run") && isempty(err)
end

# Whole runs in this process: the function of the run mode is called, with its files beside the input, and the exit codes 0 and 2.
@testitem "cli: runs" tags = [:checks] setup = [CommandLine] begin
    using .CommandLine: command
    h2(mode, settings = "") = "run $mode\nbasis sto-3g\nmethod hf\n$(settings)geometry angstrom\nH 0 0 0\nH 0 0 0.74\nend\n"
    cd(mktempdir()) do
        write("sp.inp", h2("sp"))
        write("hard.inp", h2("sp", "max_iterations 1\n"))
        write("opt.inp", h2("opt"))
        @test command("run", "sp.inp", "--memory-limit", "100") == (0, "", "")
        @test occursin("Total Energy", read("sp.log", String))
        c, out, err = command("hard.inp")
        @test c == 2 && isempty(out) && startswith(err, "scf: ")
        @test command("opt.inp") == (0, "", "")
        @test isfile("opt.log") && isfile("opt.xyz")
        @test command("aimext", "sp.inp", "-r", "0.3", "-o", "report.ext") == (0, "", "")
        @test isfile("report.ext") && !isfile("report.int")
    end
end

# The function that each command and run mode calls, in a child process in which the functions of the modes record their call instead of
# running: `run_command` compiles in seconds there, without the code below them.
@testitem "cli: run modes" tags = [:checks] begin
    script = raw"""
    using QuantumEngine.CLI: CLI
    const CALLS = String[]
    for f in (:point, :oniom, :oniom_optimize, :optimize, :ts, :neb, :irc, :freq, :md, :tddft, :spectroscopy, :bsse)
        @eval CLI $(Symbol(:_run_, f))(path::String, nworkers::Int, memory_limit_bytes::Int) = (push!($CALLS, string($(string(f)), " ", nworkers, " ", memory_limit_bytes)); 0)
    end
    @eval CLI _run_reports(a::Arguments, nworkers::Int, memory_limit_bytes::Int) = (push!($CALLS, string(a.command, " ", _report_log(a), " ", nworkers, " ", memory_limit_bytes)); 0)
    body(mode, more = "") = "run $mode\nbasis sto-3g\nmethod hf\n$(more)geometry angstrom\nH 0 0 0\nH 0 0 0.74\nend\n"
    cd(mktempdir()) do
        function calls(words...)
            empty!(CALLS)
            code = CLI.main(collect(String, words))
            println(join(words, ' '), " => ", join(CALLS, ','), " => ", code)
        end
        for mode in ("sp", "opt", "ts", "neb", "irc", "freq", "optfreq", "md", "tddft", "spectroscopy", "bsse", "qtaim", "nmr", "nbo", "bands", "dos")
            write("$mode.inp", body(mode))
            calls("$mode.inp")
        end
        write("wfx.inp", body("sp", "export_wfx true\n"))
        foreach(w -> calls(w...), (("wfx.inp",), ("md", "sp.inp"), ("aimext", "sp.inp"), ("aimint", "sp.inp", "-o", "r.int"), ("aimext", "sp.inp", "-o", "r.int"), ("sp.inp", "--memory-limit", "7"), ("sp.inp", "--gpu"), ("none.inp",), ("--version",), ("--help",)))
    end
    """
    cmd = `$(Base.julia_cmd()) --threads=1 --startup-file=no --project=$(Base.active_project()) -e $script`
    err = IOBuffer()
    out = withenv(() -> read(pipeline(cmd; stderr = err), String), "JULIA_LOAD_PATH" => join(LOAD_PATH, Sys.iswindows() ? ";" : ":"))
    lines = split(out, '\n')
    run(f, limit = 512_000_000) = "$f 1 $limit"
    for (words, call, code) in (
            ("sp.inp", run("point"), 0), ("opt.inp", run("optimize"), 0), ("ts.inp", run("ts"), 0), ("neb.inp", run("neb"), 0), ("irc.inp", run("irc"), 0),
            ("freq.inp", run("freq"), 0), ("optfreq.inp", run("freq"), 0), ("md.inp", run("md"), 0), ("tddft.inp", run("tddft"), 0),
            ("spectroscopy.inp", run("spectroscopy"), 0), ("bsse.inp", run("bsse"), 0), ("qtaim.inp", run("aimqb qtaim.log"), 0), ("nmr.inp", "", 3), ("nbo.inp", "", 3),
            ("bands.inp", "", 3), ("dos.inp", "", 3), ("wfx.inp", "", 3), ("md sp.inp", run("md"), 0), ("aimext sp.inp", run("aimext sp.log"), 0), ("aimint sp.inp -o r.int", run("aimint r.log"), 0), ("aimext sp.inp -o r.int", "", 1),
            ("sp.inp --memory-limit 7", run("point", 7_000_000), 0), ("sp.inp --gpu", "", 3), ("none.inp", "", 1), ("--version", "", 0), ("--help", "", 0),
        )
        @test "$words => $call => $code" in lines
    end
    message = String(take!(err))
    @test occursin("not implemented (24 magnetic properties): the run mode `nmr`", message) && occursin("io: opening file \"none.inp\"", message)
end
