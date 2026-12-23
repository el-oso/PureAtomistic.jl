# Whole self-consistent field runs on a device against the runs on the CPU, from the Julia API and from an input.
@testmodule DeviceSCF begin
    using QuantumEngine: QuantumEngine, build_basis
    using QuantumEngine.DFT: resolve_functional
    using QuantumEngine.SCF: KohnSham, OnDevice, SCFOptions, SCFState, resume_scf

    functional(name, ::Type{T}) where {T} = resolve_functional(Val(name), T)

    # The result and the builder of a run, whose devices are closed.
    function run(ref, mol, bs, method, options)
        st = SCFState(ref, mol, bs, method; options)
        r = try
            resume_scf(st)
        finally
            close(st)
        end
        return r, st.builder
    end
end

@testitem "gpu: scf" tags = [:gpu] setup = [GPUBackend, DeviceSCF, Fixtures] begin
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: KohnSham, OnDevice, PackedJK, RIJK, RestrictedReference, UnrestrictedReference, SCFOptions, FLOOR_MULTIPLE, energy_floor
    water, nh2, oh = Fixtures.water(), Fixtures.nh2_radical(), Fixtures.oh_radical()
    closed, open = RestrictedReference(), UnrestrictedReference()
    for T in precisions
        aux = build_basis(water, "def2-universal-jkfit", T)
        # Float32 has no fitted metric for water. In Float64 the density of OH does not converge to these thresholds on the CPU, so NH2 is the open shell.
        cases = T === Float64 ? ((closed, water, :pbe, PackedJK()), (closed, water, :b3lyp, RIJK(aux)), (open, nh2, :pbe, PackedJK())) :
            ((closed, water, :pbe, PackedJK()), (open, oh, :pbe, PackedJK()))
        options = T === Float64 ? SCFOptions(energy_tol = 1.0e-10) : SCFOptions{T}()
        for (ref, mol, name, path) in cases
            m = KohnSham(DeviceSCF.functional(name, T), path)
            bs = build_basis(mol, "6-31g", T)
            cpu, dev = first(DeviceSCF.run(ref, mol, bs, m, options)), first(DeviceSCF.run(ref, mol, bs, OnDevice(m, backend), options))
            println("scf, ", name, ", ", T, ": difference ", dev.energy - cpu.energy, " Ha, iterations ", cpu.iterations, " and ", dev.iterations)
            # Two runs, each converged to its energy threshold.
            @test abs(dev.energy - cpu.energy) <= 2 * (T === Float64 ? options.energy_tol : FLOOR_MULTIPLE * energy_floor(T, cpu.energy))
            @test dev.iterations == cpu.iterations
        end
    end
end

# The gradient reads the grid and the fitting context of the builder on the host.
@testitem "gpu: gradient after a device scf" tags = [:gpu] setup = [GPUBackend, DeviceSCF, Fixtures] begin
    using QuantumEngine: build_basis
    using QuantumEngine.Gradients: gradient
    using QuantumEngine.SCF: KohnSham, OnDevice, PackedJK, RestrictedReference, SCFOptions
    if Float64 in precisions
        mol = Fixtures.water()
        bs = build_basis(mol, "6-31g")
        m = KohnSham(DeviceSCF.functional(:pbe, Float64), PackedJK())
        options = SCFOptions(energy_tol = 1.0e-12, commutator_tol = 1.0e-9, density_tol = 1.0e-10, max_iterations = 200)
        G, Gd = map((m, OnDevice(m, backend))) do method
            r, b = DeviceSCF.run(RestrictedReference(), mol, bs, method, options)
            gradient(mol, bs, r, b).total
        end
        println("gradient after a device scf, largest difference: ", maximum(abs, G - Gd))
        # The bound of "evaluator: warm start", two runs with the same thresholds from different densities.
        @test maximum(abs, G - Gd) <= 1.0e-8
    else
        @test_skip "the backend has no Float64"
    end
end

@testitem "gpu: input modes" tags = [:gpu] setup = [GPUBackend, Fixtures, InputRef] begin
    using QuantumEngine.Input: Input, GPU, Hybrid, MethodSpec
    using QuantumEngine.SCF: scf_from_input
    using QuantumEngine.IO: Logger, Normal
    T = last(precisions)
    h2 = Fixtures.h2()
    # The energy and the log of an input in the last precision of the backend.
    function run(inp; kw...)
        io = IOBuffer()
        s = scf_from_input(r -> nothing, inp, h2, build_basis(h2, inp.basis, T), Logger(io, devnull; verbosity = Normal); kw...)
        return s, String(take!(io))
    end
    pbe = MethodSpec(Input.PBE, Input.AutoReference, (0, 0), 0.0)
    fitted = (; use_ri_j = true, use_ri_k = true)
    cases = ((Hybrid, (; method = pbe), "exchange-correlation; on the CPU: J"), (GPU, fitted, "J, K"))
    # The fitted metric of H2 needs Float64.
    for (mode, kw, text) in (T === Float64 ? cases : cases[1:1])
        inp(; more...) = mk(h2; basis = "sto-3g", scf_convergence = T === Float64 ? 1.0e-10 : 1.0e-4, kw..., more...)
        cpu, logc = run(inp())
        dev, logd = run(inp(compute_mode = mode); backend)
        println("input mode ", mode, ", ", T, ": difference ", dev.energy - cpu.energy, " Ha")
        @test abs(dev.energy - cpu.energy) <= 2 * inp().scf_convergence
        @test !occursin("on the device", logc) && occursin("scf: on the device: " * text * "\n", logd)
        @test occursin("grid batches again", logd) == (mode === Hybrid)
    end
    @test_throws "scf: a device has nothing to do" run(mk(h2; compute_mode = GPU); backend)
    @test_throws "scf: a device has nothing to do" run(mk(h2; compute_mode = Hybrid, fitted...); backend)
    T === Float64 && @test_throws "gpu: the fitted J and K need" run(mk(h2; compute_mode = GPU, fitted...); backend, device_memory_limit_bytes = 1)
end
