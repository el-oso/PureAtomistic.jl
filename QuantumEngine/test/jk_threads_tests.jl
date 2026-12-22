# The threaded J/K and one-electron paths of `Integrals` and their worker pool, each run in a child
# process with four default threads, since every worker needs a thread of its own.

# Runs `test/threads/merged_child.jl` once and keeps its output, whose lines `DONE <section>` and
# `FAIL <section>: <check>` the items of the thread-determinism sections read. A full run
# (QUANTUMENGINE_ALL_TESTS=1) runs every section in one child; otherwise each section asked for runs in a
# child of its own. A child that dies before its last line, `END`, fails every section it was to run.
@testmodule ThreadSections begin
    using QuantumEngine
    const OUTPUTS = Dict{String, String}()
    function output(s)
        everything = get(ENV, "QUANTUMENGINE_ALL_TESTS", "") == "1"
        return get!(OUTPUTS, everything ? "" : s) do
            child = joinpath(pkgdir(QuantumEngine), "test", "threads", "merged_child.jl")
            cmd = `$(Base.julia_cmd()) -t 4,0 --gcthreads=1,0 --startup-file=no --project=$(Base.active_project()) $child $(everything ? String[] : [s])`
            env = ("JULIA_LOAD_PATH" => join(LOAD_PATH, Sys.iswindows() ? ";" : ":"),)
            buf = IOBuffer()
            run(pipeline(ignorestatus(addenv(cmd, env...)); stdout = buf, stderr = buf))
            String(take!(buf))
        end
    end
    """Whether section `s` ran to its end with no failing check, in a child that reached its last line; prints the output otherwise."""
    function passed(s)
        out = output(s)
        ok = endswith(out, "END\n") && occursin("DONE $s\n", out) && !occursin("FAIL $s:", out)
        ok || print(out)
        return ok
    end
end

# Runs `test/threads/integrals_threads_child.jl` and keeps its output, whose lines
# `DONE <section>` and `FAIL <section>: <check>` the items read. A full run (QUANTUMENGINE_ALL_TESTS=1)
# runs every section in one child; otherwise each section asked for runs in a child of its own, so a
# push that lists one section pays for that section only.
@testmodule IntegralsThreads begin
    using QuantumEngine
    const OUTPUTS = Dict{String, String}()
    function output(s)
        everything = get(ENV, "QUANTUMENGINE_ALL_TESTS", "") == "1"
        return get!(OUTPUTS, everything ? "" : s) do
            child = joinpath(pkgdir(QuantumEngine), "test", "threads", "integrals_threads_child.jl")
            cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) $child $(everything ? String[] : [s])`
            env = ("JULIA_NUM_THREADS" => "4", "JULIA_LOAD_PATH" => join(LOAD_PATH, Sys.iswindows() ? ";" : ":"))
            buf = IOBuffer()
            run(pipeline(ignorestatus(addenv(cmd, env...)); stdout = buf, stderr = buf))
            String(take!(buf))
        end
    end
    """Whether section `s` of the child ran to its end with no failing check; prints the output otherwise."""
    function passed(s)
        out = output(s)
        ok = occursin("DONE $s\n", out) && !occursin("FAIL $s:", out)
        ok || print(out)
        return ok
    end
end

@testitem "jk threads: matches serial" setup = [IntegralsThreads] begin
    @test IntegralsThreads.passed("jk threads: matches serial")
end

@testitem "jk threads: repeatable" setup = [IntegralsThreads] begin
    @test IntegralsThreads.passed("jk threads: repeatable")
end

@testitem "jk threads: allocations" tags = [:checks] setup = [IntegralsThreads] begin
    @test IntegralsThreads.passed("jk threads: allocations")
end

@testitem "jk threads: busy workspace" setup = [IntegralsThreads] begin
    @test IntegralsThreads.passed("jk threads: busy workspace")
end

@testitem "jk threads: memory check" setup = [IntegralsThreads] begin
    @test IntegralsThreads.passed("jk threads: memory check")
end

@testitem "packed threads: matches serial" setup = [IntegralsThreads] begin
    @test IntegralsThreads.passed("packed threads: matches serial")
end

@testitem "packed threads: repeatable" setup = [IntegralsThreads] begin
    @test IntegralsThreads.passed("packed threads: repeatable")
end

@testitem "packed threads: allocations" tags = [:checks] setup = [IntegralsThreads] begin
    @test IntegralsThreads.passed("packed threads: allocations")
end

@testitem "packed threads: lifecycle" setup = [IntegralsThreads] begin
    @test IntegralsThreads.passed("packed threads: lifecycle")
end

@testitem "packed threads: unreachable workspaces" setup = [IntegralsThreads] begin
    @test IntegralsThreads.passed("packed threads: unreachable workspaces")
end

@testitem "potential threads: matches serial" setup = [IntegralsThreads] begin
    @test IntegralsThreads.passed("potential threads: matches serial")
end

@testitem "one-electron threads: matches serial" setup = [IntegralsThreads] begin
    @test IntegralsThreads.passed("one-electron threads: matches serial")
end

# The worker pool under four threads: reuse, `close`, the error of a failing chunk, the pool that
# a failed worker leaves dead, one loop at a time, the thread bound, and the finalizer.
@testitem "integrals threads: chunk workers" setup = [ThreadSections] begin
    @test ThreadSections.passed("integrals threads: chunk workers")
end

@testitem "integrals threads: unreachable workspaces" setup = [IntegralsThreads] begin
    @test IntegralsThreads.passed("integrals threads: unreachable workspaces")
end

@testitem "ri threads: matches serial" setup = [IntegralsThreads] begin
    @test IntegralsThreads.passed("ri threads: matches serial")
end

@testitem "ri threads: allocations" tags = [:checks] setup = [IntegralsThreads] begin
    @test IntegralsThreads.passed("ri threads: allocations")
end

# A workspace of two workers, in the two threads of the test process, against the serial one: one and
# two densities, within the rounding of a reordered sum.
@testitem "jk threads: two workers equal serial" setup = [Fixtures] begin
    using QuantumEngine: build_basis
    using QuantumEngine.Integrals: MDEngine, JKWorkspace, jk!
    using Random: MersenneTwister
    eng = MDEngine(build_basis(Fixtures.water(), "sto-3g"))
    n = eng.basis.nao
    rng = MersenneTwister(31)
    sym() = (A = 2 .* rand(rng, n, n) .- 1; (A .+ A') ./ 2)
    Pa, Pb = sym(), sym()
    serial, ws = JKWorkspace(eng), JKWorkspace(eng; nworkers = 2)
    J0, K0, J1, K1, J, K, J2, K2 = (zeros(n, n) for _ in 1:8)
    jk!((J0,), (K0,), serial, eng, (Pa,))
    jk!((J,), (K,), ws, eng, (Pa,))
    @test maximum(abs, J0) > 0.1 && maximum(abs, K0) > 0.1
    @test maximum(abs, J .- J0) <= 1.0e-12 * maximum(abs, J0)
    @test maximum(abs, K .- K0) <= 1.0e-12 * maximum(abs, K0)
    jk!((J0, J1), (K0, K1), serial, eng, (Pa, Pb))
    jk!((J, J2), (K, K2), ws, eng, (Pa, Pb))
    @test maximum(abs, J2 .- J1) <= 1.0e-12 * maximum(abs, J1)
    @test maximum(abs, K2 .- K1) <= 1.0e-12 * maximum(abs, K1)
    close(ws)
end
