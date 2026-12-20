# `test/strict/check.jl` runs once, in a fresh process, and prints a package section and, after the
# line `CONTROL`, a control section. It runs on two default threads so that the workload runs the
# threaded workspaces. Its output lines are described at the top of that file.
# `sections()` runs it on first use and the items below read the same run.
@testmodule StrictRun begin
    using QuantumEngine
    using StrictMode, StrictModeTest
    using StrictMode: @strict_policy
    using SHA: sha256
    function run_check()
        script = joinpath(pkgdir(QuantumEngine), "test", "strict", "check.jl")
        # The check runs without coverage: it compiles every specialization of the package, and
        # instrumented code is several times slower to compile and run.
        cmd = `$(Base.julia_cmd()) --code-coverage=none --threads=2 --startup-file=no --project=$(Base.active_project()) $script`
        return read(addenv(cmd, "JULIA_LOAD_PATH" => join(LOAD_PATH, Sys.iswindows() ? ";" : ":")), String)
    end
    # With QE_STRICT_CACHE naming a directory, the output of a run without findings is kept there and
    # read back only by a run with the same stamp: the Julia version, the bounds-check setting, the
    # StrictMode and StrictModeTest versions and the SHA-256 of the resolved manifest of the active
    # environment, which fixes every dependency's version. CI keys the directory on the hash of the
    # sources the check judges, the files its workload reads and `test/strict/`. Any other stamp, or
    # no manifest, runs the check.
    function stamp()
        manifest = Base.project_file_manifest_path(Base.active_project())
        isnothing(manifest) && return ""
        digest = bytes2hex(open(sha256, manifest))
        return "# $VERSION check-bounds=$(Base.JLOptions().check_bounds) $(pkgversion(StrictMode)) $(pkgversion(StrictModeTest)) $digest\n"
    end
    function check_output()
        dir = get(ENV, "QE_STRICT_CACHE", "")
        file = joinpath(dir, "check.out")
        isempty(stamp()) && return run_check()
        if !isempty(dir) && isfile(file)
            text = read(file, String)
            startswith(text, stamp()) && return String(chopprefix(text, stamp()))
        end
        out = run_check()
        # Only a run whose package section has no finding is kept; the control section fails by design.
        parts = split(out, r"^CONTROL$"m)
        if !isempty(dir) && length(parts) == 2 && !occursin(r"^FAIL "m, parts[1])
            mkpath(dir)
            write(file, stamp() * out)
        end
        return out
    end
    # The output of the one run, or the error it ended with: a failed run is not repeated by the
    # next item that reads it.
    const OUTPUT = Ref{Union{Nothing, String, Exception}}(nothing)
    # The package section and the control section of the one run.
    function sections()
        if isnothing(OUTPUT[])
            OUTPUT[] = try
                check_output()
            catch err
                err isa Exception || rethrow()
                err
            end
        end
        OUTPUT[] isa Exception && throw(OUTPUT[])
        out = OUTPUT[]::String
        parts = split(out, r"^CONTROL$"m)
        length(parts) == 2 || error("check.jl printed $(length(parts) - 1) `CONTROL` lines, expected 1:\n$out")
        return String(parts[1]), String(parts[2])
    end
    checked(out) = Dict((m[1], m[2]) => parse(Int, m[3]) for m in eachmatch(r"^CHECKED (\w+) (\w+) (\d+)$"m, out))
    # The gates: each engine with the guarantees it judges. Every function of another package that
    # the package extends is listed for `:typestable` only.
    const GATES = (
        ("proof", "typestable"), ("proof", "noboxing"),
        ("scan", "noalloc"), ("scan", "noboxing"),
        ("other", "typestable"),
    )
    const OTHER = ("showerror", "show", "iterate", "length", "eltype", "close", "push!", "==", "hash")
    const MODULES = ("Errors", "Units", "System", "IO", "Input", "Basis", "Integrals", "Special", "DFT", "SCF")

    @strict_policy (:typestable, :noboxing)
end

@testitem "StrictRun helpers hold the StrictMode policy" tags = [:checks] setup = [StrictRun] begin
    using StrictModeTest: test_signatures
    sigs = Any[(StrictRun.stamp, ()), (StrictRun.run_check, ()), (StrictRun.check_output, ()), (StrictRun.sections, ()), (StrictRun.checked, (String,))]
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
end

@testitem "StrictMode policy holds in QuantumEngine" tags = [:checks] setup = [StrictRun] begin
    using .StrictRun: sections, checked, GATES, OTHER, MODULES
    out, _ = sections()
    failures = filter(startswith("FAIL "), split(out, '\n'))
    isempty(failures) || foreach(println, failures)
    @test isempty(failures)
    for M in MODULES
        @test occursin(Regex("^POLICY $M typestable,noboxing\$", "m"), out)
    end
    n = checked(out)
    for gate in GATES
        # Each gate judged and passed something, summed over the swept modules.
        @test get(n, gate, 0) > 0
    end
    # Each helper of the evaluator and the gradient has a specialization inside the call tree of a proved signature.
    covered = [(m[1], parse(Int, m[2])) for m in eachmatch(r"^COVERED (\S+) (\d+)$"m, out)]
    @test length(covered) >= 17
    for (name, count) in covered
        @test count > 0
    end
    # Every function of another package that the package extends had a specialization judged.
    judged = Set(m[1] for m in eachmatch(r"^JUDGED other (\S+)$"m, out))
    @test judged == Set(OTHER)
end

# The control's function of `Errors` on a struct with a field of the abstract type `Real` is
# type-unstable, allocates and boxes, and its `showerror` method is type-unstable, so each gate
# must report a finding whose own guarantee is the gate's (`[✗ <guarantee> <code>]` in the
# finding's text). The control's method of `abs2`, a Base function the listing does not name, must
# be reported unlisted.
@testitem "StrictMode gates reject the failing control" tags = [:checks] setup = [StrictRun] begin
    using .StrictRun: sections, GATES
    _, out = sections()
    for (engine, g) in GATES
        @test occursin(Regex("^FAIL $engine $g .*\\[✗ $g SM\\d{4}\\]", "m"), out)
    end
    @test occursin(r"^FAIL unlisted other Tuple\{typeof\(abs2\), "m, out)
    @test occursin(r"^FAIL scan noalloc _control_value!"m, out)
    # :noalloc is judged only on names ending in `!`.
    @test !occursin(r"^FAIL scan noalloc _control_value[^!]"m, out)
end

# The calls of the StrictMode workload compile the entry points; no compiled signature of a
# submodule may then carry an unresolved call. The top module owns no functions and is not swept.
@testitem "test_calls sweep finds no unresolved call" tags = [:checks] setup = [StrictRun] begin
    using .StrictRun: sections
    out, _ = sections()
    @test !occursin(r"^FAIL calls "m, out)
    for M in ("Errors", "Units", "System", "IO", "Input", "Basis", "Integrals", "Special", "DFT", "SCF", "Correlation", "Gradients", "Geometry")
        m = match(Regex("^CALLS $M (\\d+)\$", "m"), out)
        @test !isnothing(m) && parse(Int, m[1]) > 0
    end
end

# Every exemption is still needed, has a compiled specialization, and states its reason.
@testitem "every exemption is used and reasoned" tags = [:checks] setup = [StrictRun] begin
    using .StrictRun: sections
    out, _ = sections()
    for M in ("Errors", "Units", "System", "IO", "Input", "Basis", "Integrals", "Special", "DFT", "SCF", "Correlation", "Gradients", "Geometry")
        @test occursin(Regex("^EXEMPT $M 0\$", "m"), out)
    end
    @test occursin(r"^REASONED true$"m, out)
end
