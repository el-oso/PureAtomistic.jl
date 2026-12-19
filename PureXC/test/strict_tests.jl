# `test/strict/check.jl` in the test process: `StrictCheck.package_check` after the package workload and
# `StrictCheck.control_check` after the failing control's workload. Their output lines are described at
# the top of that file and of `test/strict/scan.jl`. The package run is shared by the items that read
# it, so the workload compiles once; these items run before the others, so the process has compiled
# only what the package and the workload compile.
@testmodule StrictRun begin
    using PureXC
    include(joinpath(pkgdir(PureXC), "test", "strict", "check.jl"))
    function capture(run)
        io = IOBuffer()
        run(io)
        return String(take!(io))
    end
    checked(out) = Dict((m[1], m[2]) => parse(Int, m[3]) for m in eachmatch(r"^CHECKED (\w+) (\w+) (\d+)$"m, out))
    # The outputs of the package run and of the control run, produced by the first item that needs each.
    const PACKAGE_RUN = Ref{String}()
    const CONTROL_RUN = Ref{String}()
    package_run() = isassigned(PACKAGE_RUN) ? PACKAGE_RUN[] : (PACKAGE_RUN[] = capture(StrictCheck.package_check))
    control_run() = isassigned(CONTROL_RUN) ? CONTROL_RUN[] : (CONTROL_RUN[] = capture(StrictCheck.control_check))
    # The gates: each engine with the guarantees it judges.
    const GATES = (
        ("proof", "typestable"), ("proof", "noboxing"),
        ("scan", "noalloc"), ("scan", "noboxing"),
        ("other", "typestable"), ("other", "noboxing"),
    )
    const OTHER = ("interface_trait", "_contract_specs", "_contract_desc")
end

# Budget exception: the package run takes about 415 s and peaks at 6.0 GB. One process holds about 2.4 GB
# after the workload of about 24k specializations, almost all of it native code that the garbage collector
# cannot reclaim, and the judging adds the rest. The other items stay within 5 minutes and 2 GB.
@testitem "StrictMode policy holds in PureXC" tags = [:checks] setup = [StrictRun] begin
    using .StrictRun: package_run, checked, GATES, OTHER
    out = package_run()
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

# The helpers of the meta-GGA functionals and the array layer (the kernels shared by the M06
# functionals, the SCAN and TPSS pieces, the uniform-gas energies, the 35-field output handling of
# order 4) are judged by the policy run through the compiled instances of the workload, not by calls of
# their own: every method of their files has a compiled instance after the workload, so the scan of the
# policy run reads its body.
@testitem "every method of the meta-GGA helper files is compiled by the workload" tags = [:checks] setup = [StrictRun] begin
    using .StrictRun: package_run
    package_run()
    dir = pkgdir(PureXC, "src")
    files = Set(joinpath(dir, f) for f in (
        "mgga/m06_x.jl", "mgga/m06_c.jl", "mgga/m06_kernels.jl", "mgga/scan_x.jl", "mgga/scan_c.jl", "mgga/scan_switch.jl",
        "mgga/tpss_x.jl", "mgga/tpss_c.jl", "mgga/mgga_rules.jl", "array.jl",
    ))
    uncompiled = String[]
    Base.visit(Core.methodtable) do m
        m isa Method && m.module === PureXC && string(m.file) in files || return nothing
        compiled = any(mi -> mi isa Core.MethodInstance && mi.specTypes isa DataType && isdefined(mi, :cache), Base.specializations(m))
        compiled || push!(uncompiled, string(m.sig, " at ", basename(string(m.file)), ":", m.line))
        return nothing
    end
    isempty(uncompiled) || println("methods without a compiled instance:\n  ", join(sort!(uncompiled), "\n  "))
    @test isempty(uncompiled)
end

# The control: `energy_density` on thresholds of the abstract number type `Real`, and its method of the
# listed `interface_trait`, are type-unstable and boxed, so each gate must
# report a finding whose own guarantee is the gate's (`[✗ <guarantee> <code>]` in the finding's
# text). The `:noalloc` scan judges only names ending in `!`, so it must report the control's
# allocating `_control_value!`. The control's method of `abs2`, a Base function the listing does
# not name, must be reported unlisted.
@testitem "StrictMode gates reject the failing control" tags = [:checks] setup = [StrictRun] begin
    using .StrictRun: control_run, GATES
    out = control_run()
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
