# Jobs whose work allocates, which a launch does too, and the two ways to reach it from a `!` function.
@testmodule DeviceProbe begin
    using QuantumEngine.Integrals: Integrals, DeviceTask, run_device!
    using StrictMode: @strict_function, @strict_policy

    struct Scale end
    function Integrals.device_work(::Scale, host::Vector{Matrix{T}}, phase::Int) where {T}
        phase == 3 && throw(DomainError(phase, "the work failed"))
        scratch = fill(T(phase), size(host[1], 2))
        for j in axes(host[1], 2), i in axes(host[1], 1)
            host[2][i, j] = scratch[j] * host[1][i, j]
        end
        return nothing
    end

    # Waits for a timer, which fires in the event loop of Julia's main thread.
    struct Sleep end
    Integrals.device_work(::Sleep, host::Vector{Matrix{Float32}}, phase::Int) = (sleep(0.01); host[1][1] = phase; nothing)

    # Takes longer than the caller waits between two looks at the event loop.
    struct Slow end
    Integrals.device_work(::Slow, ::Vector{Matrix{Float64}}, ::Int) = (Libc.systemsleep(0.02); nothing)

    # The failing control: the caller allocates.
    direct!(host::Vector{Matrix{Float64}}, phase::Int) = Integrals.device_work(Scale(), host, phase)
    posted!(d::DeviceTask{Float64}, phase::Int) = run_device!(d, phase)

    # The bytes allocated by any thread during `n` calls, the fewest of five counts: another task of the process may
    # allocate during one.
    function posted_bytes(d, n)
        count() = @allocated for _ in 1:n
            posted!(d, 1)
        end
        return minimum(_ -> count(), 1:5)
    end

    @strict_policy (:typestable, :noboxing)
end

@testitem "device task: runs, fails and closes" setup = [DeviceProbe] begin
    using QuantumEngine.Integrals: Integrals, DeviceTask, run_device!
    using .DeviceProbe: Scale, Sleep
    held, gates = Integrals._HELD_THREADS[], Integrals._LIVE_GATES[]
    host = [[1.0 2.0; 3.0 4.0], zeros(2, 2)]
    d = DeviceTask{Float64}(Scale(), host)
    @test Integrals._HELD_THREADS[] == held + 1
    for phase in (1, 2, 5)
        @test isnothing(run_device!(d, phase))
        @test host[2] == phase .* host[1]
    end
    @test_throws "integrals: a device phase must be positive, got 0" run_device!(d, 0)
    # The thread of the device counts for later pools.
    @test_throws "free: Julia runs" Integrals._check_threads(Threads.nthreads(:default))
    # An error of the work keeps its type, and the device stays unusable after it.
    @test_throws DomainError run_device!(d, 3)
    @test_throws "integrals: this DeviceTask failed" run_device!(d, 1)
    close(d)
    @test_throws "integrals: this DeviceTask is closed" run_device!(d, 1)
    @test Integrals._HELD_THREADS[] == held && Integrals._LIVE_GATES[] == gates
    e = DeviceTask{Float32}(Sleep(), [zeros(Float32, 1, 1)])
    run_device!(e, 7)
    @test only(e.channel.host[1]) == 7
    # A second call while one runs is refused.
    Integrals._acquire!(e)
    @test_throws "integrals: the device is in use" run_device!(e, 1)
    @test_throws "integrals: the device is in use" close(e)
    Integrals._release!(e)
    close(e)
    close(e)
    @test Integrals._HELD_THREADS[] == held && Integrals._LIVE_GATES[] == gates
end

@testitem "device task: StrictMode" tags = [:checks] setup = [DeviceProbe] begin
    using QuantumEngine.Integrals: Integrals, DeviceTask, device_work, run_device!
    using .DeviceProbe: DeviceProbe, Scale, Slow, direct!, posted!, posted_bytes
    using StrictMode, StrictModeTest
    host = [ones(8, 8), zeros(8, 8)]
    d = DeviceTask{Float64}(Scale(), host)
    posted!(d, 1)
    direct!(host, 1)
    findings = audit(DeviceProbe; sweep = true, guarantees = (:noalloc,), only = r"!$", dispatch_suggest = false)
    status(f) = unique(x.status for x in findings if Symbol(x.func) === f)
    @test status(:direct!) == [:fail]
    @test status(:posted!) == [:pass]
    sigs = [
        (posted!, (DeviceTask{Float64}, Int)), (run_device!, (DeviceTask{Float64}, Int)), (run_device!, (DeviceTask{Float32}, Int)),
        (device_work, (Scale, Vector{Matrix{Float64}}, Int)),
        (DeviceTask{Float64}, (Scale, Vector{Matrix{Float64}})), (DeviceTask{Float32}, (Scale, Vector{Matrix{Float32}})),
        (close, (DeviceTask{Float64},)), (Integrals._device_loop, (Integrals._DeviceChannel{Float64}, Scale)),
    ]
    @test iszero(StrictMode.nfailures(test_signatures(sigs; guarantees = (:typestable, :noboxing))))
    # AllocCheck does not prove `run_device!`: the callbacks of the event loop may allocate. The bytes are counted
    # instead, over every thread, so those of the work are the whole count.
    work_bytes = (device_work(Scale(), host, 1); @allocated device_work(Scale(), host, 1))
    posted_bytes(d, 1)
    @test work_bytes > 0
    @test posted_bytes(d, 100) == 100 * work_bytes
    close(d)
    slow = DeviceTask{Float64}(Slow(), host)
    posted_bytes(slow, 1)
    @test iszero(posted_bytes(slow, 5))
    close(slow)
end

# One default thread and one interactive thread, the caller on the latter: a device task holds the only default thread.
@testitem "device task: the only default thread" tags = [:checks] setup = [DeviceProbe] begin
    script = raw"""
    using QuantumEngine.Integrals: Integrals, DeviceTask, run_device!
    struct Fill end
    Integrals.device_work(::Fill, host::Vector{Matrix{Float64}}, phase::Int) = (fill!(host[1], phase); nothing)
    task() = DeviceTask{Float64}(Fill(), [zeros(1, 1)])
    settled() = timedwait(() -> iszero(Integrals._HELD_THREADS[]) && iszero(Integrals._LIVE_GATES[]), 30.0) === :ok
    @assert Threads.nthreads(:default) == 1 && Threads.threadpool() === :interactive
    # A dropped device gives its thread back.
    @noinline drop() = (run_device!(task(), 1); nothing)
    drop()
    GC.gc()
    println("DROPPED ", settled())
    # A thread kept busy: the error comes after the limit, and the task ends once it starts.
    Integrals._START_SECONDS[] = 0.2
    busy = Threads.Atomic{Bool}(true)
    spinner = Threads.@spawn :default while busy[]
        GC.safepoint()
    end
    seconds = @elapsed message = try
        task()
        "no error"
    catch err
        err.msg
    end
    println("START ", seconds < 20, " ", message)
    busy[] = false
    println("RELEASED ", settled())
    Integrals._START_SECONDS[] = 30.0
    d = task()
    run_device!(d, 3)
    println("AGAIN ", only(d.channel.host[1]))
    close(d)
    """
    cmd = `$(Base.julia_cmd()) --threads=1,1 --startup-file=no --project=$(Base.active_project()) -e $script`
    out = withenv(() -> read(cmd, String), "JULIA_LOAD_PATH" => join(LOAD_PATH, ':'))
    @test occursin(r"^DROPPED true$"m, out)
    @test occursin(r"^START true integrals: the device task did not start within 0\.2 s"m, out)
    @test occursin(r"^RELEASED true$"m, out)
    @test occursin(r"^AGAIN 3\.0$"m, out)
end
