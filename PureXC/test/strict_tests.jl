# `test/strict/check.jl` in a fresh process, once after the package workload and once after the
# failing control's workload. Its output lines are described at the top of that file and of
# `test/strict/scan.jl`, which the package run includes. The package run is shared by the items that
# read it, so the workload compiles once.
@testmodule StrictRun begin
    using PureXC
    function run_check(args...)
        script = joinpath(pkgdir(PureXC), "test", "strict", "check.jl")
        cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) $script $args`
        return withenv(() -> read(cmd, String), "JULIA_LOAD_PATH" => join(LOAD_PATH, Sys.iswindows() ? ";" : ":"))
    end
    checked(out) = Dict((m[1], m[2]) => parse(Int, m[3]) for m in eachmatch(r"^CHECKED (\w+) (\w+) (\d+)$"m, out))
    # The output of the package run, produced by the first item that needs it.
    const PACKAGE_RUN = Ref{String}()
    package_run() = isassigned(PACKAGE_RUN) ? PACKAGE_RUN[] : (PACKAGE_RUN[] = run_check())
    # The gates: each engine with the guarantees it judges.
    const GATES = (
        ("proof", "typestable"), ("proof", "noboxing"),
        ("scan", "noalloc"), ("scan", "noboxing"),
        ("other", "typestable"), ("other", "noboxing"),
    )
    const OTHER = ("interface_trait", "_contract_specs", "_contract_desc", "size", "getindex", "setindex!", "*")
end

# Budget exception: the package run takes about 24 minutes on a laptop CPU and peaks at 5.3 GB, so it runs in a nightly job
# and not per push. After the workload one process holds about 2.4 GB, almost all of it native code that the garbage
# collector cannot reclaim, and the judging adds the rest. The other items stay within 5 minutes and 2 GB.
@testitem "StrictMode policy holds in PureXC" tags = [:checks] setup = [StrictRun] begin
    using .StrictRun: package_run, checked, GATES, OTHER
    out = package_run()
    # The seconds and the peak memory in MiB at the end of each phase.
    foreach(println, filter(startswith("PHASE "), split(out, "\n")))
    failures = filter(startswith("FAIL "), split(out, '\n'))
    isempty(failures) || foreach(println, failures)
    @test isempty(failures)
    @test occursin(r"^POLICY typestable,noboxing$"m, out)
    n = checked(out)
    for gate in GATES
        # Each gate judged something.
        @test get(n, gate, 0) > 0
    end
    # Every function of another package that the package extends had a specialization judged.
    judged = Set(m[1] for m in eachmatch(r"^JUDGED other (\S+)$"m, out))
    @test judged == Set(OTHER)
end

# A functional with the abstract number type `Real`, and the control's method of the listed
# `interface_trait` on thresholds of type `Real`, are type-unstable and boxed, so each gate must
# report a finding whose own guarantee is the gate's (`[✗ <guarantee> <code>]` in the finding's
# text). The `:noalloc` scan judges only names ending in `!`, so it must report the control's
# allocating `_control_value!`. The control's method of `abs2`, a Base function the listing does
# not name, must be reported unlisted.
@testitem "StrictMode gates reject the failing control" tags = [:checks] setup = [StrictRun] begin
    using .StrictRun: run_check, GATES
    out = run_check("control")
    for (engine, g) in GATES
        @test occursin(Regex("^FAIL $engine $g .*\\[✗ $g SM\\d{4}\\]", "m"), out)
    end
    @test occursin(r"^FAIL scan noalloc _control_value!"m, out)
    # :noalloc is judged only on names ending in `!`.
    @test !occursin(r"^FAIL (proof|scan) noalloc .*interface_trait"m, out)
    @test occursin(r"^FAIL unlisted other Tuple\{typeof\(abs2\), "m, out)
end

# `test/strict/scan.jl`, run by the package run after the workload: every compiled specialization
# that the script judges passes StrictMode's value-free `:typestable` scan. What it judges and its
# output lines are described at the top of that file.
@testitem "every compiled instance passes the value-free typestable scan" tags = [:checks] setup = [StrictRun] begin
    using .StrictRun: package_run
    out = package_run()
    m = match(r"^INSTANCES (\d+) ROOTS (\d+) GENERATED (\d+) SKIPPED (\d+)$"m, out)
    @test !isnothing(m) && parse(Int, m[1]) > 0
    # The specializations of the generated functions are judged; only their generator bodies are not.
    @test !isnothing(m) && parse(Int, m[3]) > 0 && parse(Int, m[4]) > 0
    @test !occursin(r"^SCANFAIL "m, out)
end

# The constant-parameter helpers of the functionals: every compiled instance of each (those of the
# package image and those the constructors compile here) passes StrictMode's value-free scan. An
# instance on the bare argument type `Type`, which Julia compiles for a method that does not
# specialize on its type argument, has no concrete return type and fails it.
@testitem "parameter helpers compile only specialized instances" tags = [:checks] begin
    using StrictMode, StrictModeTest
    P = PureXC
    for T in (Float64, Float32, BigFloat)
        scan_x(T), tpss_x(T), tpss_c(T), lda_c_pw(T), lda_c_pw_mod(T), p86_c(T), pbe_x(T), b88_x(T), lyp_c(T), mpw91_x(T)
    end
    helpers = (
        P._scan_x_params, P._tpss_x_params, P._tpss_c_params, P._pw92_a, P._pw92_mod_a, P._p86_params,
        P._pbe_x_params, P._b88_x_beta, P._lyp_c_params, P._mpw91_forms,
    )
    failing = String[]
    for h in helpers, m in methods(h), mi in Base.specializations(m)
        fs = findings(mi.specTypes; guarantees = (:typestable, :noboxing))
        any(f -> f.status !== :pass, fs) && push!(failing, string(mi.specTypes))
    end
    isempty(failing) || println("instances failing the scan:\n  ", join(failing, "\n  "))
    @test isempty(failing)
end

# `check.jl` batches its scans through StrictMode's `_compiled_items`, `_map_findings` and `_scan_findings`,
# which are not public.
@testitem "StrictMode internals used by the strict check exist" tags = [:checks] begin
    using StrictMode
    msg = "the strict check of test/strict/check.jl needs StrictMode internals that this StrictMode no longer has: "
    @test hasmethod(StrictMode._compiled_items, Tuple{Module}, (:guarantees, :only, :exempt)) || error(msg * "_compiled_items(::Module; guarantees, only, exempt)")
    @test hasmethod(StrictMode._map_findings, Tuple{Any, Vector}) || error(msg * "_map_findings(analyze, items)")
    @test hasmethod(StrictMode._scan_findings, Tuple{Any, Any, Any}) || error(msg * "_scan_findings(f, types, guarantees)")
end
