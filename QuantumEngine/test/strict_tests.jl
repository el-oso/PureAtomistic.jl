# `test/strict/check.jl` runs once, in a fresh process, and prints a package section and, after the
# line `CONTROL`, a control section. It runs on two default threads so that the workload runs the
# threaded workspaces. Its output lines are described at the top of that file.
# `sections()` runs it on first use and the items below read the same run.
@testmodule StrictRun begin
    using QuantumEngine
    function run_check()
        script = joinpath(pkgdir(QuantumEngine), "test", "strict", "check.jl")
        # The scan judges the code that users run, so the child runs with the default bounds checking even when the test run
        # forces it on; `check.jl` prints the setting it runs with.
        cmd = `$(Base.julia_cmd()) --check-bounds=auto --threads=2 --startup-file=no --project=$(Base.active_project()) $script`
        buf = IOBuffer()
        # The laps of the check go to the log as they print, so that a run cut off by its deadline still shows where its time went.
        withenv("JULIA_LOAD_PATH" => join(LOAD_PATH, Sys.iswindows() ? ";" : ":")) do
            open(cmd) do io
                for l in eachline(io; keep = true)
                    write(buf, l)
                    occursin(r"^(TIME|CLASSES|UNCOMPILED|CALLS|CHECKED|UNJUDGED|SKIPPED|OPEN) ", l) && (print(stderr, "strict check: ", l); flush(stderr))
                end
            end
        end
        return String(take!(buf))
    end
    const OUTPUT = Ref{Union{Nothing, String}}(nothing)
    # The package section and the control section of the one run.
    function sections()
        isnothing(OUTPUT[]) && (OUTPUT[] = run_check())
        out = OUTPUT[]::String
        parts = split(out, r"^CONTROL$"m)
        length(parts) == 2 || error("check.jl printed $(length(parts) - 1) `CONTROL` lines, expected 1:\n$out")
        return String(parts[1]), String(parts[2])
    end
    checked(out) = Dict((m[1], m[2]) => parse(Int, m[3]) for m in eachmatch(r"^CHECKED (\w+) (\w+) (\d+)$"m, out))
    # The modules that the run judged.
    shard_modules(out) = split(match(r"^SHARD_MODULES (\S+)$"m, out)[1], ',')
    # Whether the run judged the module that defines `f`; an error if `check.jl` found no such module.
    function judged_here(out, f)
        m = match(Regex("^WATCHED_IN $f (\\S+)\$", "m"), out)
        isnothing(m) && error("check.jl names no module that defines $f")
        return m[1] in shard_modules(out)
    end
    # The gates: the scan judges each guarantee.
    const GATES = (("scan", "typestable"), ("scan", "noalloc"), ("scan", "noboxing"))
    const EVALUATOR_FUNCTIONS = ("_accept!", "_constrained_internal_step!", "_evaluate!", "_followed_mode!", "_line_search!", "_load_gradient!", "_refresh!", "_set_atoms!", "_step!", "_step_pair!", "step!")
    const MODULES = ("Errors", "Units", "System", "IO", "Input", "Basis", "Integrals", "Special", "DFT", "Solvation", "Dispersion", "SCF", "Correlation", "Gradients", "Geometry", "Vibrations", "Analysis", "Response", "Dynamics", "Embedding", "CLI")
end

@testitem "StrictMode policy holds in QuantumEngine" tags = [:checks, :scan] setup = [StrictRun] begin
    using .StrictRun: sections, checked, shard_modules, judged_here, GATES, MODULES, EVALUATOR_FUNCTIONS
    out, _ = sections()
    failures = filter(startswith("FAIL "), split(out, '\n'))
    isempty(failures) || foreach(println, failures)
    @test isempty(failures)
    @test occursin(r"^UNJUDGED 0$"m, out)
    @test occursin(r"^CHECK_BOUNDS 0$"m, out)
    # Only these functions are skipped. The scan judges one representative of each class, so a function whose representative
    # holds a model evaluator is judged and not skipped.
    skipped = split(match(r"^SKIPPED noalloc \d+ (\S*)$"m, out)[1], ",", keepempty = false)
    @test issubset(skipped, EVALUATOR_FUNCTIONS)
    for M in MODULES
        @test occursin(Regex("^POLICY $M typestable,noboxing\$", "m"), out)
    end
    # The scan judges the input runs of the optimizers, of the nudged elastic band and of the saddle search, from a path and from a parsed input.
    for f in ("optimize_from_input", "neb_from_input", "ts_from_input"), g in ("typestable", "noboxing"), sig in ("String", "InputFile, String")
        judged_here(out, f) && @test occursin(Regex("^JUDGED $g pass $f\\($sig\\)\$", "m"), out)
    end
    # It judges what writes the head and the tables of their logs.
    for f in ("log_box", "log_summary", "run_logger", "write_results", "log_final_point", "_remember", "_log_band_end", "write_irc_table", "_log_irc_settings"), g in ("typestable", "noboxing")
        judged_here(out, f) && @test occursin(Regex("^JUDGED $g pass $f\\(", "m"), out)
    end
    @test !occursin(r"^JUDGED \w+ fail"m, out)
    # The open findings of the command line are exactly these two; a third, or one that the scan no longer reports, fails the job.
    @test sort([m[1] for m in eachmatch(r"^OPEN scan noboxing (\w+)\("m, out)]) == ["main", "run_command"]
    n = checked(out)
    for gate in GATES
        # Each gate judged and passed something, summed over the swept modules.
        @test get(n, gate, 0) > 0
    end
    # The scan job (QUANTUMENGINE_SCAN=1) proves the key kernels of the judged modules with AllocCheck; the shards hold ten together.
    k = match(r"^KEY_KERNELS (\d+) (\d+)$"m, out)
    @test parse(Int, k[1]) == 10
    get(ENV, "QUANTUMENGINE_SCAN", "") == "1" && @test count(_ -> true, eachmatch(r"^PROVED noalloc "m, out)) == parse(Int, k[2])
end

# The control's function of `Errors` on a struct with a field of the abstract type `Real` is
# type-unstable, allocates and boxes, and its `showerror` method is type-unstable, so each gate
# must report a finding whose own guarantee is the gate's (`[✗ <guarantee> <code>]` in the
# finding's text). The `showerror` method is a method of a function that `Errors` does not own, so the
# sweep of `Errors` covers those. The control's `!` function that the scan reports as allocating
# although it does not is cleared by its AllocCheck proof.
@testitem "StrictMode gates reject the failing control" tags = [:checks, :scan] setup = [StrictRun] begin
    using .StrictRun: sections, GATES
    _, out = sections()
    for (engine, g) in GATES
        @test occursin(Regex("^FAIL $engine $g .*\\[✗ $g SM\\d{4}\\]", "m"), out)
    end
    @test occursin(r"^FAIL scan typestable showerror\("m, out)
    @test occursin(r"^PROVED noalloc _control_clear!"m, out)
    @test occursin(r"^FALSE_FINDING [1-9]"m, out)
    @test !occursin(r"^FAIL scan noalloc _control_clear!"m, out)
    @test occursin(r"^FAIL scan noalloc _control_value!"m, out)
    # :noalloc is judged only on names ending in `!`.
    @test !occursin(r"^FAIL scan noalloc _control_value[^!]"m, out)
    # A class is judged on one representative. The three defects in the representative of a class are reported;
    # the same defect in another member of the class is not seen.
    @test occursin(r"^FAIL scan typestable _control_member\("m, out)
    @test occursin(r"^FAIL scan noboxing _control_member\("m, out)
    @test occursin(r"^FAIL scan noalloc _control_member!\("m, out)
    @test !occursin(r"^FAIL scan \w+ _control_hidden"m, out)
end

# The calls of the StrictMode workload compile the entry points; no compiled signature of a
# submodule may then carry an unresolved call. The top module owns no functions and is not swept.
@testitem "test_calls sweep finds no unresolved call" tags = [:checks, :scan] setup = [StrictRun] begin
    using .StrictRun: sections, shard_modules
    out, _ = sections()
    @test !occursin(r"^FAIL calls "m, out)
    for M in shard_modules(out)
        m = match(Regex("^CALLS $M (\\d+)\$", "m"), out)
        @test !isnothing(m) && parse(Int, m[1]) > 0
    end
end

# Every exemption is still needed, has a compiled specialization, and states its reason.
@testitem "every exemption is used and reasoned" tags = [:checks, :scan] setup = [StrictRun] begin
    using .StrictRun: sections, shard_modules
    out, _ = sections()
    for M in shard_modules(out)
        @test occursin(Regex("^EXEMPT $M 0\$", "m"), out)
    end
    @test occursin(r"^REASONED true$"m, out)
end
