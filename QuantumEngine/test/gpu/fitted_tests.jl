# The fitted J and K of a device against those of the CPU context it was made from.
@testmodule FittedDevice begin
    using QuantumEngine: QuantumEngine, build_basis, Molecule, Atom
    using QuantumEngine.Integrals: RIContext, ri_coulomb!, ri_exchange!, ri_device, run_device!, _RI_COULOMB
    using LinearAlgebra: issymmetric, qr
    using Random: MersenneTwister

    context(mol, ::Type{T}; kw...) where {T} =
        RIContext(build_basis(mol, "6-31g", T), build_basis(mol, "def2-universal-jkfit", T); kw...)
    # The hydrogen atom has an auxiliary metric that Float32 can fit; water has none (see "ri: Float32").
    hydrogen() = Molecule([Atom("H", [0.0, 0.0, 0.0])])

    # A symmetric density with noise above the diagonal, which must not be read, and orthonormal orbitals.
    function inputs(::Type{T}, n, nocc) where {T}
        rng = MersenneTwister(16)
        P = 2 .* rand(rng, T, n, n) .- 1
        return P, Matrix(qr(2 .* rand(rng, T, n, nocc) .- 1).Q)[:, 1:nocc]
    end
    coulomb(x, P) = ri_coulomb!(fill!(similar(P), NaN), x, P)
    exchange(x, C) = ri_exchange!(fill!(similar(C, size(C, 1), size(C, 1)), NaN), x, C)
    difference(A, B) = maximum(abs, A - B)

    # 20 times the largest difference on the CPU backend, an NVIDIA RTX 4070 and the AMD gate GPU, 2026-12-23: 2.0e-13 in Float64
    # (K of water, NVIDIA) and 9.5e-7 in Float32 (K of the hydrogen atom, NVIDIA).
    tolerance(::Type{Float64}) = 4.0e-12
    tolerance(::Type{Float32}) = 2.0f-5
    posted_bytes(d, phase, n) = minimum(_ -> (@allocated run_device!(d, phase)), 1:n)
    export issymmetric, build_basis, context, hydrogen, inputs, coulomb, exchange, difference, tolerance, posted_bytes
end

@testitem "gpu: fitted J and K" tags = [:gpu] setup = [GPUBackend, Fixtures, FittedDevice] begin
    using QuantumEngine.Integrals: ri_device, ri_exchange!, ri_coulomb!, _RI_COULOMB
    if Float64 in precisions
        ctx = context(Fixtures.water(), Float64; max_occupied = 5)
        n = ctx.eng.basis.nao
        P, C = inputs(Float64, n, 5)
        d = only(ri_device(backend, ctx))
        J, K = coulomb(d, P), exchange(d, C)
        println("fitted J and K, Float64, largest difference: ", difference(J, coulomb(ctx, P)), " ", difference(K, exchange(ctx, C)))
        @test difference(J, coulomb(ctx, P)) <= tolerance(Float64)
        @test issymmetric(J)
        @test difference(K, K') <= 8 * eps() * maximum(abs, K)
        # Every number of orbitals from none to `max_occupied`, after a call with more of them.
        for nocc in (5, 1, 0, 3)
            Co = C[:, 1:nocc]
            @test difference(exchange(d, Co), exchange(ctx, Co)) <= tolerance(Float64)
        end
        @test iszero(exchange(d, C[:, 1:0]))
        # A repeat gives the same numbers up to the order of the sums, which a device need not repeat.
        @test all(isapprox.(coulomb(d, P), J; rtol = 8 * eps(), atol = 8 * eps() * maximum(abs, J)))
        @test all(isapprox.(exchange(d, C), K; rtol = 8 * eps(), atol = 8 * eps() * maximum(abs, K)))
        @test_throws "integrals: Cocc has 6 orbitals, above max_occupied = 5 of the RIContext" exchange(d, zeros(n, 6))
        @test_throws "integrals: Cocc is 12×2, the basis has 13 functions" ri_exchange!(zeros(n, n), d, zeros(n - 1, 2))
        @test_throws "integrals: density 1 is 12×12, the basis has 13 functions" ri_coulomb!(zeros(n, n), d, zeros(n - 1, n - 1))
        # Seen in the log, not gated: the bytes belong to KernelAbstractions and to the package of the backend.
        println("host bytes per call, fitted J: ", posted_bytes(d, _RI_COULOMB, 5), ", fitted K: ", posted_bytes(d, _RI_COULOMB + 5, 5))
        close(d)
        @test_throws "integrals: this DeviceTask is closed" coulomb(d, P)
    else
        @test_skip "the backend has no Float64"
    end
end

@testitem "gpu: fitted J in Float32" tags = [:gpu] setup = [GPUBackend, FittedDevice] begin
    using QuantumEngine.Integrals: ri_device
    ctx = context(hydrogen(), Float32; max_occupied = 1)
    n = ctx.eng.basis.nao
    P, C = inputs(Float32, n, 1)
    d = only(ri_device(backend, ctx))
    J, K = coulomb(d, P), exchange(d, C)
    println("fitted J and K, Float32, largest difference: ", difference(J, coulomb(ctx, P)), " ", difference(K, exchange(ctx, C)))
    @test eltype(J) === eltype(K) === Float32
    @test difference(J, coulomb(ctx, P)) <= tolerance(Float32)
    @test difference(K, exchange(ctx, C)) <= tolerance(Float32)
    close(d)
end

@testitem "gpu: fitted refusals" tags = [:gpu] setup = [GPUBackend, FittedDevice] begin
    using QuantumEngine.Integrals: Integrals, ri_device
    ext = Base.get_extension(QuantumEngine, :QuantumEngineGPUExt)
    T = last(precisions)
    held = Integrals._HELD_THREADS[]
    direct = context(hydrogen(), T; memory_limit_bytes = 0)
    packed = 3 * direct.aux.nao * sizeof(T)
    @test_throws "gpu: the fitted J and K need an in-core RIContext; raise its memory_limit_bytes to at least $packed bytes" ri_device(backend, direct)
    @test context(hydrogen(), T; memory_limit_bytes = packed).in_core
    for nocc in (0, 2)
        ctx = context(hydrogen(), T; max_occupied = nocc)
        bytes = ext._ri_device_bytes(T, 2, ctx.aux.nao, nocc)
        @test_throws "gpu: the fitted J and K need $bytes bytes on the device, above device_memory_limit_bytes = $(bytes - 1)" ri_device(backend, ctx; device_memory_limit_bytes = bytes - 1)
        # The figure is that of the arrays, of which `G` shares the memory of `B3`.
        dev = ext.Launch.DeviceRI(backend, ctx)
        @test bytes == sizeof(T) * sum(length, (dev.B3, dev.Vinvhalf, dev.K, dev.P, dev.J, dev.γ, dev.d, dev.C, dev.X, dev.Z))
        close(only(ri_device(backend, ctx; device_memory_limit_bytes = bytes)))
    end
    # A basis set the backend cannot compute in is refused before anything else.
    @test_throws "gpu: Single has no Float64; build the basis set in Float32" ri_device(SingleBackend(), context(hydrogen(), Float64; memory_limit_bytes = 0))
    @test Integrals._HELD_THREADS[] == held
end

@testitem "gpu: fitted builder" tags = [:gpu] setup = [GPUBackend, FittedDevice] begin
    using QuantumEngine.Integrals: Integrals
    using QuantumEngine.SCF: HartreeFock, PackedJK, RIJ, RIJK, RIK, RestrictedReference, UnrestrictedReference, fock!, fock_builder, park!, unpark!
    T = last(precisions)
    mol = hydrogen()
    bs, aux = build_basis(mol, "6-31g", T), build_basis(mol, "def2-universal-jkfit", T)
    n = bs.nao
    S = H = zeros(T, n, n)
    held = Integrals._HELD_THREADS[]
    builder(jk; kw...) = fock_builder(HartreeFock(jk), RestrictedReference(), bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8, max_occupied = 2, kw...)
    _, C = inputs(T, n, 2)
    # One density with a full orbital, and two with different occupations, one of them without an electron.
    cases = (((C,), (T[2, 0],)), ((C, C), (T[1, 0.5], T[0, 0])))
    for jk in (RIJ(aux), RIJK(aux), RIK(aux))
        cpu, dev = builder(jk), builder(jk; backend)
        @test isempty(cpu.device) && length(dev.device) == 1 && typeof(cpu) === typeof(dev)
        for (Cs, occ) in cases
            P = map((c, o) -> c * (o .* c'), Cs, occ)
            F, G = map(copy, P), map(copy, P)
            Ecpu, Edev = fock!(F, cpu, P, Cs, occ), fock!(G, dev, P, Cs, occ)
            # J and K enter F and the energies with factors of at most 1.
            tol = tolerance(T)
            @test all(maximum(abs, f - g) <= tol for (f, g) in zip(F, G))
            @test abs(Ecpu.coulomb - Edev.coulomb) <= tol && abs(Ecpu.exchange - Edev.exchange) <= tol
        end
        park!(dev)
        P = (C * C',)
        @test_throws "integrals: this DeviceTask is parked" fock!((zeros(T, n, n),), dev, P, (C,), (T[1, 1],))
        unpark!(dev)
        fock!((zeros(T, n, n),), dev, P, (C,), (T[1, 1],))
        close(dev)
        close(cpu)
    end
    # An exact path has nothing for the device.
    exact = builder(PackedJK(); backend)
    @test isempty(exact.device)
    close(exact)
    # A refused device leaves no pool open.
    @test_throws "above device_memory_limit_bytes = 1" builder(RIJ(aux); backend, device_memory_limit_bytes = 1, nworkers = 2)
    @test Integrals._HELD_THREADS[] == held
end
