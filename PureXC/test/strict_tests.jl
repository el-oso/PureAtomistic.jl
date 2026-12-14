# `test/strict/check.jl` in a fresh process, once after the package workload and once after the
# failing control's workload. Its output lines are described at the top of that file.
@testmodule StrictRun begin
    using PureXC
    function run_check(args...)
        script = joinpath(pkgdir(PureXC), "test", "strict", "check.jl")
        cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) $script $args`
        return read(addenv(cmd, "JULIA_LOAD_PATH" => join(LOAD_PATH, Sys.iswindows() ? ";" : ":")), String)
    end
    checked(out) = Dict((m[1], m[2]) => parse(Int, m[3]) for m in eachmatch(r"^CHECKED (\w+) (\w+) (\d+)$"m, out))
    # The gates: each engine with the guarantees it judges.
    const GATES = (
        ("proof", "typestable"), ("proof", "noboxing"),
        ("scan", "noalloc"), ("scan", "noboxing"),
        ("other", "typestable"), ("other", "noboxing"),
    )
    const OTHER = ("interface_trait", "_contract_specs", "_contract_desc")
end

# Budget exception: this item takes 9 minutes 58 seconds and peaks at 6.5 GB. The workload compiles about
# 20k specializations in 5 minutes, and the scan of every specialization adds 2 GB. The other items
# stay within 5 minutes and 2 GB.
@testitem "StrictMode policy holds in PureXC" tags = [:checks] setup = [StrictRun] begin
    using .StrictRun: run_check, checked, GATES, OTHER
    out = run_check()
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

# `test/strict/scan.jl` in a fresh process: after the package workload, every compiled specialization
# that the script judges passes StrictMode's value-free `:typestable` scan. What it judges and its
# output lines are described at the top of that file.
@testitem "every compiled instance passes the value-free typestable scan" tags = [:checks] begin
    using PureXC
    script = joinpath(pkgdir(PureXC), "test", "strict", "scan.jl")
    cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) $script`
    out = read(addenv(cmd, "JULIA_LOAD_PATH" => join(LOAD_PATH, Sys.iswindows() ? ";" : ":")), String)
    m = match(r"^CHECKED (\d+) ROOTS (\d+) GENERATED (\d+) SKIPPED (\d+)$"m, out)
    @test !isnothing(m) && parse(Int, m[1]) > 0
    # The specializations of the generated functions are judged; only their generator bodies are not.
    @test !isnothing(m) && parse(Int, m[3]) > 0 && parse(Int, m[4]) > 0
    @test !occursin(r"^FAIL "m, out)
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
