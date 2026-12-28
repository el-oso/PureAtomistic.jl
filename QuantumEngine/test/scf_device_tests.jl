# `OnDevice`: a run whose grid work and fitted matrices a device forms, against the run on the CPU. The devices of these items work on the
# host (`HostDevices`); `test/gpu/scf_tests.jl` has those of KernelAbstractions.

@testmodule DeviceRun begin
    using QuantumEngine: QuantumEngine, build_basis
    using QuantumEngine.IO: Logger, Normal
    using QuantumEngine.SCF: SCFOptions, SCFState, resume_scf

    export state_run, line

    # The result, the builder and the log of a run of `method`; `kw` are options of the SCF.
    function state_run(ref, mol, method; basis = "sto-3g", kw...)
        io = IOBuffer()
        st = SCFState(ref, mol, build_basis(mol, basis), method; options = SCFOptions(; energy_tol = 1.0e-10, kw...), logger = Logger(io, devnull; verbosity = Normal))
        r = try
            resume_scf(st; logger = Logger(io, devnull; verbosity = Normal))
        finally
            close(st)
        end
        return r, st.builder, String(take!(io))
    end

    # The lines of a log that hold `text`.
    line(log, text) = filter(contains(text), split(log, '\n'))
end

@testmodule IdleDevices begin
    using QuantumEngine.Integrals: Integrals, DeviceTask, RIContext, _ri_device_host
    using QuantumEngine.DFT: DFT, MolecularGrid

    export IdleBackend

    struct IdleBackend end
    struct IdleDevice end
    Integrals.device_work(::IdleDevice, ::Vector{<:Matrix}, ::Int) = nothing
    Integrals.check_device(::IdleBackend, ::Type{<:AbstractFloat}) = nothing
    Integrals.ri_device(::IdleBackend, ctx::RIContext{T}; device_memory_limit_bytes::Int = 2^31) where {T <: AbstractFloat} =
        [DeviceTask{T}(IdleDevice(), _ri_device_host(T, ctx.eng.basis.nao, ctx.max_occupied))]
    DFT.xc_device(::IdleBackend, ::MolecularGrid{T}, ::DFT.BasisSet, host::Vector{Matrix{T}}; tau::Bool = false, device_memory_limit_bytes::Int = 2^31) where {T <: AbstractFloat} =
        [DeviceTask{T}(IdleDevice(), host)]
end

@testitem "on device: the run of the cpu" setup = [Fixtures, HostDevices, DeviceRun] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: resolve_functional
    using QuantumEngine.Integrals: Integrals
    using QuantumEngine.SCF: SCF, HartreeFock, KohnSham, KohnShamWord, KOHN_SHAM_WORDS, OnDevice, PackedJK, RIJ, RIJK, RIK, RestrictedReference, UnrestrictedReference,
        WithField, WithHubbard, WithSolvation, SolvationOptions, _val_symbol, _jk_builder
    using QuantumEngine.Errors: SCFNotConverged
    using QuantumEngine.IO: Logger, Normal
    using QuantumEngine.SCF: SCFOptions, run_scf
    using StaticArrays: SVector
    water, nh2 = Fixtures.water(), Fixtures.nh2_radical()
    aux = build_basis(water, "def2-universal-jkfit")
    word(name) = findfirst(w -> _val_symbol(w) === name, KOHN_SHAM_WORDS)
    pbe, b3lyp = resolve_functional(Val(:pbe), Float64), resolve_functional(Val(:b3lyp), Float64)
    held = Integrals._HELD_THREADS[]
    cases = (
        (RestrictedReference(), water, KohnSham(pbe, PackedJK()), (;), (1, 0), "exchange-correlation; on the CPU: J"),
        (RestrictedReference(), water, KohnSham(b3lyp, RIJK(aux)), (;), (1, 1), "exchange-correlation, J, K"),
        (RestrictedReference(), water, KohnShamWord(word(:b3lyp), RIJK(aux)), (; offload_jk = false), (1, 0), "exchange-correlation; on the CPU: J, K"),
        (UnrestrictedReference(), nh2, KohnShamWord(word(:pbe), PackedJK()), (;), (1, 0), "exchange-correlation; on the CPU: J"),
        # A fitted K is no work for a functional without exact exchange.
        (RestrictedReference(), water, KohnSham(pbe, RIK(aux)), (;), (1, 0), "exchange-correlation; on the CPU: J"),
        (RestrictedReference(), water, KohnShamWord(word(:pbe), RIK(aux)), (;), (1, 0), "exchange-correlation; on the CPU: J"),
        (RestrictedReference(), water, HartreeFock(RIJ(aux)), (;), (0, 1), "J; on the CPU: K"),
        (RestrictedReference(), water, HartreeFock(RIK(aux)), (;), (0, 1), "K; on the CPU: J"),
    )
    xc_devices(t::SCF.XCTerm) = length(t.ws.job.device)
    xc_devices(t::SCF.XCSumTerm) = sum(slot -> sum(ws -> length(ws.job.device), slot; init = 0), t.slots)
    for (ref, mol, m, kw, (nxc, njk), text) in cases
        cpu, bc, logc = state_run(ref, mol, m)
        dev, bd, logd = state_run(ref, mol, OnDevice(m, HostBackend(); kw...))
        # Two runs, each converged to `energy_tol`.
        @test abs(cpu.energy - dev.energy) <= 2.0e-10
        @test cpu.iterations == dev.iterations
        # The builder has the type of the CPU's, so the driver is compiled once for both.
        @test typeof(bc) === typeof(bd)
        @test length(_jk_builder(bd).device) == njk && (m isa HartreeFock || xc_devices(bd.xc) == nxc)
        @test isempty(line(logc, "device")) && line(logd, "on the device") == ["scf: on the device: " * text]
        @test length(line(logd, "grid batches")) == nxc
        @test Integrals._HELD_THREADS[] == held
    end
    # Inside every other decorator. Each iteration evaluates the two batches with a bad point again on the host.
    decorated(m) = WithSolvation(WithField(WithHubbard(m, ["O" => 0.1]), SVector(0.0, 0.0, 0.01)), SolvationOptions(; model = :cpcm, epsilon = 10.0))
    m = KohnSham(pbe, PackedJK())
    cpu, _, _ = state_run(RestrictedReference(), water, decorated(m))
    dev, b, log = state_run(RestrictedReference(), water, decorated(OnDevice(m, HostBackend([1, 700]))))
    @test abs(cpu.energy - dev.energy) <= 2.0e-10
    n = dev.iterations
    @test only(line(log, "grid batches")) == "scf: the CPU evaluated $(2n) of $(n * length(b.inner.inner.inner.xc.ws.job.grid.batches)) grid batches again, because a density from the device was negative or not a number"
    # A run that does not converge reports them too.
    io = IOBuffer()
    @test_throws SCFNotConverged run_scf(
        RestrictedReference(), water, build_basis(water, "sto-3g"), OnDevice(m, HostBackend()); options = SCFOptions(max_iterations = 2), logger = Logger(io, devnull; verbosity = Normal),
    )
    @test length(line(String(take!(io)), "grid batches")) == 1
end

# The count of auxiliary functions below which the CPU forms J is a value that a running process changes.
@testitem "on device: J on the cpu" setup = [Fixtures, HostDevices, DeviceRun] begin
    using QuantumEngine: build_basis
    using QuantumEngine.Integrals: _RI_COULOMB
    using QuantumEngine.SCF: SCF, HartreeFock, OnDevice, RIJ, RIJK, RestrictedReference, fock!, fock_builder
    mol = Fixtures.h2()
    bs, aux = build_basis(mol, "sto-3g"), build_basis(mol, "def2-universal-jkfit")
    S = H = zeros(2, 2)
    P, C, occ = [1.0 0.5; 0.5 1.0], [1.0 0.0; 0.0 1.0], [2.0, 0.0]
    @test iszero(SCF.DEVICE_J_MIN_AUX[])
    J(limit, path) = try
        SCF.DEVICE_J_MIN_AUX[] = limit
        b = fock_builder(OnDevice(HartreeFock(path), HostBackend()), RestrictedReference(), bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8)
        F = zeros(2, 2)
        fock!((F,), b, (P,), (C,), (occ,))
        close(b)
        # The last phase the device ran, 0 for none.
        (F, only(b.device).channel.phase[])
    finally
        SCF.DEVICE_J_MIN_AUX[] = 0
    end
    F, phase = J(0, RIJ(aux))
    @test phase == _RI_COULOMB && J(aux.nao, RIJ(aux))[2] == _RI_COULOMB
    F0, phase0 = J(aux.nao + 1, RIJ(aux))
    @test iszero(phase0)
    @test F ≈ F0 rtol = 1.0e-13
    @test J(typemax(Int), RIJK(aux))[2] == _RI_COULOMB + 1
    # No keyword takes the device away.
    b = fock_builder(OnDevice(HartreeFock(RIJ(aux)), HostBackend()), RestrictedReference(), bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8, backend = nothing, offload_jk = false)
    @test length(b.device) == 1
    close(b)
    logs = try
        SCF.DEVICE_J_MIN_AUX[] = typemax(Int)
        map(path -> last(state_run(RestrictedReference(), mol, OnDevice(HartreeFock(path(aux)), HostBackend()))), (RIJK, RIJ))
    finally
        SCF.DEVICE_J_MIN_AUX[] = 0
    end
    @test map(log -> only(line(log, "on the device")), logs) == ("scf: on the device: K; on the CPU: J", "scf: on the device: nothing; on the CPU: J, K")
end

@testitem "on device: refusals" setup = [Fixtures, HostDevices] begin
    using QuantumEngine: build_basis
    using QuantumEngine.Errors: NotImplemented
    using QuantumEngine.DFT: resolve_functional
    using QuantumEngine.Integrals: Integrals
    using QuantumEngine.SCF: SCF, HartreeFock, KohnSham, KohnShamWord, KOHN_SHAM_WORDS, OnDevice, PackedJK, RIJK, RestrictedReference, RestrictedOpenReference, WithField, WithHubbard, _val_symbol, fock_builder, run_scf
    using StaticArrays: SVector
    mol = Fixtures.h2()
    bs, aux = build_basis(mol, "sto-3g"), build_basis(mol, "def2-universal-jkfit")
    spec(name) = resolve_functional(Val(name), Float64)
    hf, pbe = HartreeFock(RIJK(aux)), KohnSham(spec(:pbe), PackedJK())
    run(m; ref = RestrictedReference(), kw...) = run_scf(ref, mol, bs, m; kw...)
    held = Integrals._HELD_THREADS[]
    # Nothing to offload: no functional, and J and K that are exact or stay on the CPU.
    for (m, kw) in ((HartreeFock(PackedJK()), (;)), (KohnSham(spec(:rhf), PackedJK()), (;)), (hf, (; offload_jk = false)))
        @test_throws "scf: a device has nothing to do" run(OnDevice(m, HostBackend(); kw...))
    end
    # The backend is checked before anything is computed, also by `fock_builder`.
    for m in (hf, pbe)
        @test_throws "integrals: a device needs a KernelAbstractions backend (load KernelAbstractions and Metal, CUDA or AMDGPU), got a value of type String" run(OnDevice(m, "x"))
        @test_throws "integrals: a device needs a KernelAbstractions backend" fock_builder(OnDevice(m, "x"), RestrictedReference(), bs, mol, zeros(2, 2), zeros(2, 2); nworkers = 1, memory_limit_bytes = 10^8)
        # No room on the device.
        @test_throws "no room on the device" run(OnDevice(m, HostBackend(); device_memory_limit_bytes = 1))
        @test Integrals._HELD_THREADS[] == held
    end
    @test_throws "scf: OnDevice takes HartreeFock, KohnSham or KohnShamWord and goes inside every other decorator, as in WithField(OnDevice(method, backend), field); got WithField" OnDevice(WithField(hf, SVector(0.0, 0.0, 0.1)), HostBackend())
    # `nworkers` take one thread less than their number and the device one more; the check comes before anything is computed.
    free = Threads.nthreads(:default) - (Threads.threadpool() === :default) - held
    @test_throws "worker threads besides the calling one" SCF._check_builder(OnDevice(pbe, HostBackend()), bs, free + 1, 10^8, 1)
    @test isnothing(SCF._check_builder(OnDevice(pbe, HostBackend()), bs, free, 10^8, 1))
    # The second device refuses while the pool of J and K and the first device hold their threads, which it gives back.
    for m in (KohnSham(spec(:b3lyp), RIJK(aux)), KohnShamWord(findfirst(w -> _val_symbol(w) === :b3lyp, KOHN_SHAM_WORDS), RIJK(aux)))
        @test_throws "no second device" run(OnDevice(m, HostBackend([-1])))
        @test Integrals._HELD_THREADS[] == held
    end
    # A device that fails during a run: the error keeps its type, and the run gives its threads back.
    @test_throws DomainError run(OnDevice(pbe, HostBackend([0])))
    @test Integrals._HELD_THREADS[] == held
    @test_throws "scf: the stability analysis is built for HartreeFock and KohnSham, got OnDevice" run(OnDevice(hf, HostBackend()); stability = :check)
    # A double hybrid has no restricted open-shell form, whatever goes around it.
    dh = KohnSham(spec(:b2plyp), PackedJK())
    word = KohnShamWord(findfirst(w -> _val_symbol(w) === :b2plyp, KOHN_SHAM_WORDS), PackedJK())
    for m in (dh, word), wrap in (m -> OnDevice(m, HostBackend()), m -> WithField(m, SVector(0.0, 0.0, 0.1)), m -> WithHubbard(m, ["O" => 0.1]))
        @test_throws "has a PT2 term, which a RestrictedOpenReference does not define" run(wrap(m); ref = RestrictedOpenReference())
    end
end

# Each function on its concrete arguments, with a backend and without one. The devices of `IdleBackend` have no work, so that the proofs are of the
# package and not of the dense products of `HostDevices`. `scf_from_input` reaches the builders of every method without a backend and with one.
@testitem "on device: signatures" tags = [:checks] setup = [Fixtures, IdleDevices] begin
    using QuantumEngine: build_basis
    using QuantumEngine.Input: Input, ComputeMode, InputFile
    using QuantumEngine.DFT: XCWorkspace, build_grid, device_batches, grid_level_spec, resolve_functional
    using QuantumEngine.Integrals: boys!, check_device
    using QuantumEngine.IO: Logger
    using QuantumEngine.SCF: SCF, HartreeFock, JKPath, KohnSham, KohnShamWord, OnDevice, PackedJK, RIJK, RestrictedReference, RestrictedOpenReference, SCFOptions, SCFSummary, fock_builder, scf_from_input
    using StrictMode, StrictModeTest
    StrictMode.assert_enabled()
    mol = Fixtures.h2()
    bs = build_basis(mol, "sto-3g")
    path = JKPath{Float64}(PackedJK())
    B, M, L, R = typeof(bs), Matrix{Float64}, typeof(Logger(devnull, devnull)), RestrictedReference
    backend = IdleBackend()
    sigs = Any[(check_device, (IdleBackend, Type{Float64}))]
    for m in (HartreeFock(path), KohnShamWord(2, path), KohnSham(resolve_functional(Val(:pbe), Float64), path))
        on = OnDevice(m, backend)
        D = typeof(on)
        push!(sigs, (OnDevice, (typeof(m), IdleBackend)))
        push!(sigs, (Core.kwcall, (NamedTuple{(:offload_jk, :device_memory_limit_bytes), Tuple{Bool, Int}}, Type{OnDevice}, typeof(m), IdleBackend)))
        push!(sigs, (SCF._exchange_fraction, (Type{Float64}, typeof(m))), (SCF._offloads_jk, (D, Type{Float64})), (SCF._with_path, (typeof(identity), D)))
        push!(sigs, (SCF._check_builder, (D, B, Int, Int, Int)), (SCF._has_functional, (typeof(m),)), (SCF._check_reference_method, (RestrictedOpenReference, D)))
        push!(sigs, (SCF._state_builder, (D, R, B, typeof(mol), M, M, SCFOptions{Float64}, Int, typeof(boys!), typeof(boys!), L)))
        b = fock_builder(m, R(), bs, mol, zeros(2, 2), zeros(2, 2); nworkers = 1, memory_limit_bytes = 10^8)
        push!(sigs, (SCF._log_device, (L, typeof(b), Bool)), (SCF._host_batches, (typeof(b),)), (SCF._jk_builder, (typeof(b),)))
        b isa SCF.HFBuilder ? push!(sigs, (SCF._j_on_device, (typeof(b),))) : push!(sigs, (SCF._xc_batches, (typeof(b.xc),)))
        close(b)
        push!(sigs, (SCF._on_device, (typeof(m), Nothing)), (SCF._on_device, (typeof(m), typeof(SCF._run_device(backend, Input.GPU, 1)))))
    end
    ws = XCWorkspace(resolve_functional(Val(:pbe), Float64), build_grid(mol, bs, grid_level_spec(0)), bs)
    push!(sigs, (device_batches, (typeof(ws),)))
    close(ws)
    append!(
        sigs, Any[
            (SCF._log_host_batches, (L, NTuple{2, Int})), (SCF._run_device, (Nothing, ComputeMode, Int)), (SCF._run_device, (IdleBackend, ComputeMode, Int)),
            (SCF._mode_word, (ComputeMode,)), (SCF._check_compute_mode, (ComputeMode, Bool, Bool)), (SCF._check_input_built, (InputFile, Bool, Bool)),
        ]
    )
    # A run of the typed method, which no input reaches.
    typed = typeof(OnDevice(KohnSham(resolve_functional(Val(:pbe), Float64), PackedJK()), backend))
    push!(sigs, (Core.kwcall, (NamedTuple{(:options,), Tuple{SCFOptions{Float64}}}, typeof(SCF.run_scf), R, typeof(mol), B, typed)))
    drop(r) = nothing
    for BACKEND in (Nothing, IdleBackend)
        K = NamedTuple{(:backend, :device_memory_limit_bytes), Tuple{BACKEND, Int}}
        push!(sigs, (Core.kwcall, (K, typeof(scf_from_input), typeof(drop), InputFile, typeof(mol), B, L)))
    end
    findings = test_signatures(sigs; guarantees = (:typestable, :noboxing))
    foreach(println, filter(f -> f.status !== :pass, findings))
    @test all(f -> f.status === :pass, findings)
end

@testitem "input: on a device" setup = [Fixtures, HostDevices, InputRef] begin
    using QuantumEngine.Analysis: analysis_from_input
    using QuantumEngine.Input: Input, GPU, Hybrid, MethodSpec
    # PBE forms no K. With `gpu` the device forms the fitted J too, with `hybrid` the CPU does.
    input(; kw...) = mk(Fixtures.h2(); basis = "sto-3g", scf_convergence = 1.0e-10, method = MethodSpec(Input.PBE, Input.AutoReference, (0, 0), 0.0), use_ri_j = true, kw...)
    cpu, _, cpu_log = run_input(input())
    @test !occursin("device", cpu_log)
    for (mode, text) in ((GPU, "exchange-correlation, J"), (Hybrid, "exchange-correlation; on the CPU: J"))
        dev, _, dev_log = run_input(input(; compute_mode = mode); backend = HostBackend())
        @test abs(dev.energy - cpu.energy) <= 2.0e-10
        @test occursin("scf: on the device: $text\n", dev_log)
        @test_throws "no room on the device" run_input(input(; compute_mode = mode); backend = HostBackend(), device_memory_limit_bytes = 1)
    end
    # The single point with its files hands the backend on when the input has a mode, and needs one then.
    mktempdir() do dir
        path, logfile = joinpath(dir, "h2.inp"), joinpath(dir, "h2.log")
        @test_throws "scf: compute_mode hybrid needs a backend" analysis_from_input(input(; compute_mode = Hybrid), path; output = logfile, what = ())
        dev = analysis_from_input(input(; compute_mode = Hybrid), path; output = logfile, what = (), backend = HostBackend()).summary
        @test abs(dev.energy - cpu.energy) <= 2.0e-10
        @test occursin("scf: on the device: exchange-correlation; on the CPU: J\n", read(logfile, String))
    end
end

@testitem "on device: exchange fraction and a failing log" setup = [Fixtures, HostDevices] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: resolve_functional
    using QuantumEngine.SCF: SCF, HartreeFock, KohnSham, KohnShamWord, KOHN_SHAM_WORDS, PackedJK, RestrictedReference, _val_symbol, fock_builder
    using QuantumEngine.IO: Logger
    word(name) = findfirst(w -> _val_symbol(w) === name, KOHN_SHAM_WORDS)
    path = SCF.JKPath{Float64}(PackedJK())
    @test SCF._exchange_fraction(Float64, HartreeFock(path)) == 1.0
    @test SCF._exchange_fraction(Float64, KohnSham(resolve_functional(Val(:pbe), Float64), path)) == 0.0
    @test SCF._exchange_fraction(Float64, KohnSham(resolve_functional(Val(:b3lyp), Float64), path)) ≈ 0.2
    @test SCF._exchange_fraction(Float64, KohnShamWord(word(:pbe), path)) == 0.0
    @test SCF._exchange_fraction(Float64, KohnShamWord(word(:b3lyp), path)) ≈ 0.2
    struct BrokenLog <: IO end
    Base.write(::BrokenLog, ::UInt8) = error("log closed")
    Base.unsafe_write(::BrokenLog, ::Ptr{UInt8}, ::UInt) = error("log closed")
    mol = Fixtures.h2()
    bs = build_basis(mol, "sto-3g")
    b = fock_builder(HartreeFock(path), RestrictedReference(), bs, mol, zeros(2, 2), zeros(2, 2); nworkers = 1, memory_limit_bytes = 10^8)
    @test_throws "log closed" SCF._log_device(Logger(BrokenLog(), BrokenLog()), b, false)
end
