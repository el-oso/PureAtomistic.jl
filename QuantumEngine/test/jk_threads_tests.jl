# The threaded J/K and one-electron paths of `Integrals` and their worker pool, each run in a child
# process with four default threads, since every worker needs a thread of its own.

# Runs `test/threads/integrals_threads_child.jl` once and keeps its output, whose lines
# `DONE <section>` and `FAIL <section>: <check>` the items read.
@testmodule IntegralsThreads begin
    using QuantumEngine
    const OUT = let
        child = joinpath(pkgdir(QuantumEngine), "test", "threads", "integrals_threads_child.jl")
        cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) $child`
        env = ("JULIA_NUM_THREADS" => "4", "JULIA_LOAD_PATH" => join(LOAD_PATH, Sys.iswindows() ? ";" : ":"))
        buf = IOBuffer()
        run(pipeline(ignorestatus(addenv(cmd, env...)); stdout = buf, stderr = buf))
        String(take!(buf))
    end
    """Whether section `s` of the child ran to its end with no failing check; prints the output otherwise."""
    function passed(s)
        ok = occursin("DONE $s\n", OUT) && !occursin("FAIL $s:", OUT)
        ok || print(OUT)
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
@testitem "integrals threads: chunk workers" begin
    using QuantumEngine
    child = joinpath(pkgdir(QuantumEngine), "test", "threads", "chunk_workers_child.jl")
    cmd = `$(Base.julia_cmd()) -t 4,0 --gcthreads=1,0 --startup-file=no --project=$(Base.active_project()) $child`
    out = IOBuffer()
    ok = success(pipeline(addenv(cmd, "JULIA_LOAD_PATH" => join(LOAD_PATH, Sys.iswindows() ? ";" : ":")); stdout = out, stderr = out))
    ok || print(String(take!(out)))
    @test ok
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
