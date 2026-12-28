# The worker pools of a self-consistent field run, each item run in a child process with four
# default threads (`test/threads/scf_threads_child.jl`), since every worker needs a thread of its
# own: pools released after a return and after each throw, a constructor that throws, a worker that
# does not start, the split of the RI-J pools, the one-electron matrices of the threaded workspace,
# repeatability and agreement across worker counts.

# Runs `test/threads/scf_threads_child.jl` with the given sections (all but the slow one when
# none) and returns its output, whose lines `DONE <section>` and `FAIL <section>: <check>` the
# items read.
@testmodule SCFThreads begin
    using QuantumEngine
    function run_child(sections::String...)
        child = joinpath(pkgdir(QuantumEngine), "test", "threads", "scf_threads_child.jl")
        cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) $child $(collect(sections))`
        env = ("JULIA_NUM_THREADS" => "4,0", "JULIA_LOAD_PATH" => join(LOAD_PATH, Sys.iswindows() ? ";" : ":"))
        buf = IOBuffer()
        run(pipeline(ignorestatus(addenv(cmd, env...)); stdout = buf, stderr = buf))
        return String(take!(buf))
    end
    const OUT = Dict{String, String}()
    """Whether section `s` of `out` ran to its end with no failing check; prints the output otherwise. Without `out`, the section runs in a child of its own."""
    function passed(s, out = get!(() -> run_child(s), OUT, s))
        ok = occursin("DONE $s\n", out) && !occursin("FAIL $s:", out) && !occursin("FAIL child:", out)
        ok || print(out)
        return ok
    end
end

@testitem "threads: pools released" setup = [SCFThreads] begin
    @test SCFThreads.passed("threads: pools released")
end

@testitem "threads: constructor throw releases" setup = [SCFThreads] begin
    @test SCFThreads.passed("threads: constructor throw releases")
end

# Lowers the start limit of the workspace's workers to 0.5 s.
@testitem "threads: worker start failure" setup = [SCFThreads] begin
    @test SCFThreads.passed("threads: worker start failure")
end

@testitem "threads: one-electron order" setup = [SCFThreads] begin
    @test SCFThreads.passed("threads: one-electron order")
end

@testitem "threads: packed J/K" setup = [SCFThreads] begin
    @test SCFThreads.passed("threads: packed J/K")
end

@testitem "threads: gradient after a converged state" setup = [SCFThreads] begin
    @test SCFThreads.passed("threads: gradient after a converged state")
end

@testitem "threads: repeatable" setup = [SCFThreads] begin
    @test SCFThreads.passed("threads: repeatable")
end

@testitem "threads: worker counts agree" setup = [SCFThreads] begin
    @test SCFThreads.passed("threads: worker counts agree")
end

# Benzene/6-31G, since water/6-31G has no limit at which both the workspace's and the one-electron
# workspace's buffers fit and the packed three-center tensor does not.
@testitem "threads: rij split" tags = [:slow] setup = [SCFThreads] begin
    s = "threads: rij split"
    @test SCFThreads.passed(s, SCFThreads.run_child(s))
end

@testitem "threads: refusal before one-electron work" setup = [SCFThreads] begin
    @test SCFThreads.passed("threads: refusal before one-electron work")
end
