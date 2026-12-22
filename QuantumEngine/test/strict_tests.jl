# `test/strict/check.jl` runs once, in a fresh process, and prints a package section and, after the
# line `CONTROL`, a control section. It runs on two default threads so that the workload runs the
# threaded workspaces. Its output lines are described at the top of that file.
# `sections()` runs it on first use and the items below read the same run.
@testmodule StrictRun begin
    using QuantumEngine
    function run_check()
        script = joinpath(pkgdir(QuantumEngine), "test", "strict", "check.jl")
        cmd = `$(Base.julia_cmd()) --threads=2 --startup-file=no --project=$(Base.active_project()) $script`
        return read(addenv(cmd, "JULIA_LOAD_PATH" => join(LOAD_PATH, Sys.iswindows() ? ";" : ":")), String)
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
    # The gates: each engine with the guarantees it judges, for which the failing control has a
    # violation. The functions of other packages that the package extends are all judged for
    # `:typestable`, and the potential contract of PureAtomistic for `:noboxing` too.
    const GATES = (
        ("proof", "typestable"), ("proof", "noboxing"),
        ("scan", "typestable"), ("scan", "noalloc"), ("scan", "noboxing"),
        ("other", "typestable"), ("other", "noboxing"),
    )
    const OTHER = ("showerror", "show", "iterate", "length", "eltype", "close", "push!", "==", "hash", "n_atoms", "cutoff", "prepare!", "energy_forces!")
    const MODULES = ("Errors", "Units", "System", "IO", "Input", "Basis", "Integrals", "Special", "DFT", "SCF", "Correlation", "Gradients", "Geometry", "Vibrations", "Analysis", "Dynamics")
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
    for M in ("Errors", "Units", "System", "IO", "Input", "Basis", "Integrals", "Special", "DFT", "SCF", "Correlation", "Gradients", "Geometry", "Vibrations", "Analysis", "Dynamics")
        m = match(Regex("^CALLS $M (\\d+)\$", "m"), out)
        @test !isnothing(m) && parse(Int, m[1]) > 0
    end
end

# Every exemption is still needed, has a compiled specialization, and states its reason.
@testitem "every exemption is used and reasoned" tags = [:checks] setup = [StrictRun] begin
    using .StrictRun: sections
    out, _ = sections()
    for M in ("Errors", "Units", "System", "IO", "Input", "Basis", "Integrals", "Special", "DFT", "SCF", "Correlation", "Gradients", "Geometry", "Vibrations", "Analysis", "Dynamics")
        @test occursin(Regex("^EXEMPT $M 0\$", "m"), out)
    end
    @test occursin(r"^REASONED true$"m, out)
end
