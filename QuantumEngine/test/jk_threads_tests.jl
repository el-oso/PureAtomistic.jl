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

# The compiled signatures that park and restart worker pools: the chunk workers, the J/K workspace
# and RI context, the Fock builders and the SCF loop that parks them.
@testitem "park!: strict signatures" tags = [:checks] setup = [Fixtures] begin
    using QuantumEngine
    using QuantumEngine.Integrals: Integrals, ChunkWorkers, JKWorkspace, MDEngine, RIContext, park!, unpark!, run_chunks!
    using QuantumEngine.SCF: SCF, SCFState, SCFOptions, RestrictedReference, HartreeFock, DirectJK, RIJK
    using QuantumEngine.IO: Logger
    using StrictModeTest: test_signatures
    struct ParkJob end
    Integrals.chunk!(::ParkJob, ::Int, ::Int) = nothing
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    aux = build_basis(mol, "def2-universal-jkfit")
    ws = JKWorkspace(MDEngine(bs))
    ctx = RIContext(bs, aux)
    sts = [SCFState(RestrictedReference(), mol, bs, m) for m in (HartreeFock(DirectJK()), HartreeFock(RIJK(aux)))]
    sigs = Any[
        (park!, (ChunkWorkers{ParkJob},)),
        (unpark!, (ChunkWorkers{ParkJob},)),
        (Integrals._start_pool, (Type{ParkJob}, Int)),
        (park!, (typeof(ws),)),
        (unpark!, (typeof(ws),)),
        (park!, (typeof(ctx),)),
        (unpark!, (typeof(ctx),)),
    ]
    z = zeros(bs.nao, bs.nao)
    ks = SCF.fock_builder(
        SCF.KohnSham(QuantumEngine.DFT.resolve_functional(Val(:pbe), Float64), DirectJK()), RestrictedReference(), bs, mol, z, z;
        nworkers = 1, memory_limit_bytes = 512_000_000
    )
    append!(
        sigs, Any[
            (run_chunks!, (ChunkWorkers{ParkJob}, ParkJob, Int, Int)),
            (Integrals._throw_not_open, (Int,)),
            (park!, (typeof(ks),)),
            (unpark!, (typeof(ks),)),
            (park!, (typeof(ks.xc.ws),)),
            (unpark!, (typeof(ks.xc.ws),)),
            (SCF._park_xc, (typeof(ks.xc),)),
            (SCF._unpark_xc, (typeof(ks.xc),)),
            (SCF._park_xc, (Nothing,)),
            (SCF._unpark_xc, (Nothing,)),
        ]
    )
    for st in sts
        push!(sigs, (park!, (typeof(st.builder),)))
        push!(sigs, (unpark!, (typeof(st.builder),)))
        push!(sigs, (SCF._resume_scf, (typeof(st), Logger{Base.DevNull, Base.DevNull}, Threads.Atomic{Bool})))
    end
    results = test_signatures(sigs; guarantees = (:typestable, :noboxing))
    @test all(r -> r.status === :pass, results)
    foreach(close, sts)
    close(ks)
end
