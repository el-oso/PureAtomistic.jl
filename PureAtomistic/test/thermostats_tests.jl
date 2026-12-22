@testmodule ThermostatFixtures begin
    using PureAtomistic
    using PureAtomistic.Systems
    using PureAtomistic.Thermostats
    using Random, Statistics
    import PureAtomistic: n_atoms, cutoff, prepare!, energy_forces!

    # k_B in eV/K and the atomic mass unit in eV fs² / Å², written out so that the unit factors
    # are not checked against the constants they test.
    const KB_LITERAL = 8.617333262145179e-5
    const AMU_LITERAL = 103.64269652680504

    # Free particles: zero energy and forces. The potential counts its evaluations.
    struct FreeParticles{T} <: AbstractPotential
        result::PotentialResult{T}
        evaluations::Base.RefValue{Int}
    end
    FreeParticles{T}(n::Integer) where {T} = FreeParticles{T}(PotentialResult{T}(n), Ref(0))
    n_atoms(p::FreeParticles) = size(p.result.forces, 2)
    cutoff(::FreeParticles) = 0.0
    prepare!(::FreeParticles, positions, cell) = nothing
    function energy_forces!(p::FreeParticles, positions, cell)
        p.evaluations[] += 1
        return nothing
    end

    # An ideal gas of `n` argon-mass atoms in a 20 Å cube, with velocities at `temp` K and zero
    # center-of-mass momentum, so `3n - 3` degrees of freedom.
    function ideal_gas(::Type{T}, n, thermostat; temp = 300.0, dt = 2.0, seed = 1, rng = Xoshiro(7)) where {T}
        x = 20 .* rand(Xoshiro(seed + 100), T, 3, n)
        sys = System{T}(x, zeros(T, 3, n), fill(T(39.948), n), fill(18, n), T[20 0 0; 0 20 0; 0 0 20])
        maxwell_boltzmann!(sys, temp, Xoshiro(seed))
        return Simulation(sys, FreeParticles{T}(n), VelocityVerlet(dt); thermostat, rng)
    end

    # A generator whose normal draws are always -100, so every Marsaglia-Tsang proposal has
    # 1 + c x <= 0 and is rejected.
    struct StuckRNG <: Random.AbstractRNG end
    Random.randn(::StuckRNG, ::Type{Float64}) = -100.0

    # Mean of `x` and its standard error from the means of `nb` consecutive blocks.
    function block_mean(x, nb)
        L = length(x) ÷ nb
        b = [mean(@view x[((i - 1) * L + 1):(i * L)]) for i in 1:nb]
        return mean(b), std(b) / sqrt(nb)
    end

    # Mean of the variances of `nb` consecutive blocks of `x` and its standard error.
    function block_var(x, nb)
        L = length(x) ÷ nb
        b = [var(@view x[((i - 1) * L + 1):(i * L)]) for i in 1:nb]
        return mean(b), std(b) / sqrt(nb)
    end

    # The kinetic energy of an 11-atom ideal gas (N_f = 30) under the Bussi thermostat at 300 K,
    # τ = 1 fs, dt = 2 fs, sampled every 5 steps over 100000 steps.
    function bussi_ideal_gas_samples()
        sim = ideal_gas(Float64, 11, BussiThermostat(300.0, 1.0))
        K = Float64[]
        run!(sim, 100_000; every = 5, observer = s -> push!(K, kinetic_energy(s.system)))
        return K
    end

    # The z scores of the four quantiles `ps` of `K` against an independent sample of
    # Gamma(N_f/2, kT) drawn as kT/2 times a sum of N_f squared standard normals; the standard
    # error of each difference comes from `B` bootstrap resamples of both samples.
    function quantile_z(K, nf, kT; ps = (0.1, 0.25, 0.5, 0.9), M = 100_000, B = 100)
        rng = Xoshiro(99)
        ref = [kT / 2 * sum(abs2, randn(rng, nf)) for _ in 1:M]
        d = quantile(K, collect(ps)) .- quantile(ref, collect(ps))
        brng = Xoshiro(5)
        boot = [
            quantile(rand(brng, K, length(K)), collect(ps)) .- quantile(rand(brng, ref, M), collect(ps))
                for _ in 1:B
        ]
        se = [std(getindex.(boot, j)) for j in eachindex(d)]
        return d ./ se
    end
end

@testitem "thermostats reject invalid arguments" setup = [VerletFixtures, ThermostatFixtures] begin
    using PureAtomistic.Thermostats
    using Random
    using PureAtomistic.Systems
    using OffsetArrays
    @test_throws "pureatomistic: the temperature must be non-negative and finite, got -1.0" LangevinBAOAB(-1.0, 0.01)
    @test_throws "pureatomistic: the temperature must be non-negative and finite, got NaN" LangevinBAOAB(NaN, 0.01)
    @test_throws "pureatomistic: the friction must be non-negative and finite, got -0.1" LangevinBAOAB(300, -0.1)
    @test_throws "pureatomistic: the friction must be non-negative and finite, got Inf" LangevinBAOAB(300, Inf)
    @test LangevinBAOAB(300, 0) isa LangevinBAOAB
    @test_throws "pureatomistic: the temperature must be non-negative and finite, got Inf" BussiThermostat(Inf, 10.0)
    @test_throws "pureatomistic: the coupling time must be positive, got 0.0" BussiThermostat(300, 0.0)
    @test_throws "pureatomistic: the coupling time must be positive, got NaN" BussiThermostat(300, NaN)
    @test_throws "pureatomistic: removed_dof must not be negative, got -1" BussiThermostat(300, 10.0; removed_dof = -1)
    @test BussiThermostat(300, Inf).tau === Inf
    @test_throws "pureatomistic: the gamma shape must be positive and finite, got 0.0" randgamma(Xoshiro(1), 0.0)
    @test_throws "pureatomistic: the gamma shape must be positive and finite, got -2" randgamma(Xoshiro(1), -2)
    @test_throws "pureatomistic: the gamma shape must be positive and finite, got Inf" randgamma(Xoshiro(1), Inf)

    sim = VerletFixtures.harmonic_simulation(Float64, 1.0)
    struct NoStepIntegrator <: AbstractIntegrator end
    @test_throws "pureatomistic: a thermostat needs the VelocityVerlet integrator, got" Simulation(
        sim.system, sim.potential, NoStepIntegrator(); thermostat = LangevinBAOAB(300, 0.01), rng = Xoshiro(0)
    )
    # The BAOAB step indexes the masses by the velocity columns, so it declares 1-based arrays.
    s = sim.system
    n = natoms(s)
    osys = System{Float64}(
        OffsetArray(copy(s.positions), 0:2, 0:(n - 1)), OffsetArray(copy(s.velocities), 0:2, 0:(n - 1)),
        OffsetArray(copy(s.masses), 0:(n - 1)), OffsetArray(copy(s.species), 0:(n - 1)), s.cell
    )
    @test_throws "offset arrays are not supported" thermostat_step!(
        LangevinBAOAB(300, 0.01), osys, sim.potential, 1.0, Xoshiro(0), nothing
    )
end

@testitem "Marsaglia-Tsang gamma sampler has the gamma moments" setup = [ThermostatFixtures] begin
    using PureAtomistic.Thermostats
    using Random, Statistics
    # Gamma(a, 1) has mean a and variance a; the sample variance of N draws has standard error
    # √((μ₄ - a²)/N) with the central fourth moment μ₄ = 3a² + 6a. The bound is 5 standard
    # errors (a correct sampler exceeds it with probability 6e-7). Measured with N = 200000 and
    # Xoshiro(11): mean z 0.08, 1.85, 1.76 and variance z 0.76, 2.02, 2.18 for a = 0.3, 1, 15, in
    # both precisions; over seeds 1-20 the mean z averages -0.06, 0.28, 0.45.
    N = 200_000
    for T in (Float64, Float32), a in (0.3, 1.0, 15.0)
        rng = Xoshiro(11)
        @test randgamma(rng, T(a)) isa T
        x = [Float64(randgamma(rng, T(a))) for _ in 1:N]
        @test all(>(0), x)
        @test abs(mean(x) - a) <= 5 * sqrt(a / N)
        @test abs(var(x) - a) <= 5 * sqrt((2a^2 + 6a) / N)
    end
    # Shape 1 is the exponential distribution, CDF 1 - e^(-x): the CDF at the sample quantile q_p
    # is p within the binomial standard error √(p(1-p)/N), bound 5 of them. Measured deviations
    # at p = 0.1, 0.25, 0.5, 0.9 are 0.46, 0.56, 0.42, 0.13 standard errors.
    rng = Xoshiro(12)
    x = [randgamma(rng, 1.0) for _ in 1:N]
    for p in (0.1, 0.25, 0.5, 0.9)
        @test abs(1 - exp(-quantile(x, p)) - p) <= 5 * sqrt(p * (1 - p) / N)
    end
    # An integer shape is accepted and promoted.
    @test randgamma(Xoshiro(1), 2) isa Float64
    # A generator that never yields an acceptable proposal ends in an error, not an endless loop.
    @test_throws "pureatomistic: the gamma sampler rejected 10000 proposals in a row" randgamma(
        ThermostatFixtures.StuckRNG(), 2.0
    )
end

@testitem "Bussi ideal-gas kinetic energy follows Gamma(N_f/2, kT)" setup = [ThermostatFixtures] begin
    using Statistics
    F = ThermostatFixtures
    # Without forces only the thermostat changes K, and its stationary distribution is Gamma with
    # shape N_f/2 = 15 and scale kT: mean N_f kT/2, variance N_f (kT)²/2. With τ = 1 fs and
    # samples every 5 steps the lag-1 correlation of the samples is -0.005; the standard errors
    # are from 20 blocks of 1000 samples, the quantile errors from a bootstrap. Bounds are 5
    # standard errors. Measured z: mean -0.90, variance -2.06, quantiles 0.1, 0.25, 0.5, 0.9:
    # 0.11, -0.04, -1.98, -2.23 (over seeds 1-60 the mean and variance z average 0.20 ± 0.14
    # and -0.09 ± 0.15). The cross term of α² has zero mean and sets the variance: without it
    # the stationary variance is (1 - c)/(1 + c) = 0.46 of the canonical one (c = e^-1 per
    # half-step), and the variance z measured -83 to -147 over 20 seeds (relative standard
    # error 1.0%), so the 5-standard-error bound rejects that update in every seed.
    kT = F.KB_LITERAL * 300
    nf = 30
    K = F.bussi_ideal_gas_samples()
    m, se = F.block_mean(K, 20)
    @test abs(m - nf * kT / 2) <= 5 * se
    v, sev = F.block_var(K, 20)
    @test abs(v - nf * kT^2 / 2) <= 5 * sev
    @test all(z -> abs(z) <= 5, F.quantile_z(K, nf, kT))
end

@testitem "Bussi kinetic energy relaxes with the coupling time" setup = [ThermostatFixtures] begin
    using PureAtomistic.Systems
    using Random, Statistics
    F = ThermostatFixtures
    # The mean of α² K over the noise is c K + (1 - c) K̄ with c = exp(-t/τ), so after n steps
    # (2n half-steps of dt/2) the mean is exactly K̄ + (K₀ - K̄) exp(-n dt/τ). 400 replicas start
    # at 30 K (K₀ = 15 k_B · 30 K exactly) toward 300 K with τ = 20 fs. Bound: 5 standard errors
    # of the replica mean. Measured z at n = 5, 10, 20: 1.74, -0.21, -0.34. The initial kinetic
    # energy equals K₀ to 1.5 eps (maxwell_boltzmann! rescales to the target); bound 25 eps.
    kT, nf, τ, dt = F.KB_LITERAL * 300, 30, 20.0, 2.0
    K0, Kbar = nf / 2 * F.KB_LITERAL * 30, nf * kT / 2
    steps = (5, 10, 20)
    K = zeros(400, length(steps))
    for r in axes(K, 1)
        sim = F.ideal_gas(Float64, 11, BussiThermostat(300.0, τ); temp = 30.0, rng = Xoshiro(r))
        @test kinetic_energy(sim.system) ≈ K0 rtol = 25 * eps()
        for (j, n) in pairs(steps)
            run!(sim, n - sim.step_count)
            K[r, j] = kinetic_energy(sim.system)
        end
    end
    for (j, n) in pairs(steps)
        expected = Kbar + (K0 - Kbar) * exp(-n * dt / τ)
        @test abs(mean(K[:, j]) - expected) <= 5 * std(K[:, j]) / sqrt(size(K, 1))
    end
end

@testitem "Bussi with an infinite coupling time is NVE bit for bit" setup = [VerletFixtures] begin
    using Random
    F = VerletFixtures
    for T in (Float64, Float32)
        a = F.lj_simulation(T, 2.0)
        b = F.lj_simulation(T, 2.0; thermostat = BussiThermostat(10.0, Inf), rng = Xoshiro(3))
        run!(a, 500)
        run!(b, 500)
        @test a.system.positions == b.system.positions
        @test a.system.velocities == b.system.velocities
        @test total_energy(a) == total_energy(b)
    end
end

@testitem "BAOAB harmonic oscillators sample kT/k and kT/m" setup = [VerletFixtures, ThermostatFixtures] begin
    using Statistics
    F = ThermostatFixtures
    # 32 copper atoms on springs k = 0.5 eV/Å² (96 independent oscillators, ω dt = 0.017) at
    # 300 K with γ = 0.01/fs and dt = 2 fs over 200000 steps, sampled every 10 steps after the
    # first 1000 samples. Oracle: ⟨x²⟩ = kT/k and ⟨v²⟩ = kT/m per component; the O(dt²)
    # discretization error of the velocities, (ω dt)²/4 = 8e-5 relative, is below the standard
    # error. Standard errors from 19 blocks of 10 ps (1/γ = 100 fs); bound 5 of them. Measured:
    # relative standard errors 4.1e-3 (x²) and 2.3e-3 (v²), z 0.644 and 1.107 in both
    # precisions: `randn(rng, Float32)` rounds the Float64 draw, so both runs see the same noise.
    kT = F.KB_LITERAL * 300
    for T in (Float64, Float32)
        sim = VerletFixtures.harmonic_simulation(T, 2.0; thermostat = LangevinBAOAB(300.0, 0.01))
        sites = copy(sim.potential.sites)
        X2, V2 = Float64[], Float64[]
        run!(
            sim, 200_000; every = 10,
            observer = s -> (push!(X2, mean(abs2, s.system.positions .- sites)); push!(V2, mean(abs2, s.system.velocities)))
        )
        x2, sx = F.block_mean(X2[1001:end], 19)
        v2, sv = F.block_mean(V2[1001:end], 19)
        @test abs(x2 - kT / 0.5) <= 5 * sx
        @test abs(v2 - kT / (63.546 * F.AMU_LITERAL)) <= 5 * sv
    end
end

@testitem "BAOAB friction and force evaluations" setup = [ThermostatFixtures] begin
    using Random
    F = ThermostatFixtures
    # At zero temperature on free particles the O step is v ← c₁ v with c₁ = exp(-γ dt) and the
    # other sub-steps leave v unchanged, so after n steps v = exp(-n γ dt) v₀. Rounding bound:
    # c₁ is rounded once and each of the n products once, 2n eps(T) relative (measured 3.9 eps
    # in Float64 and 1.1 eps in Float32 for n = 100). Each step
    # evaluates the forces once, so n steps and the constructor make n + 1 evaluations.
    n = 100
    for T in (Float64, Float32)
        sim = F.ideal_gas(T, 4, LangevinBAOAB(0.0, 0.01); dt = 2.0)
        v0 = Float64.(sim.system.velocities)
        run!(sim, n)
        @test maximum(abs, Float64.(sim.system.velocities) .- exp(-n * 0.01 * 2.0) .* v0) <=
            2n * eps(T) * maximum(abs, v0)
        @test sim.potential.evaluations[] == n + 1
        b = F.ideal_gas(T, 4, BussiThermostat(300.0, 10.0); dt = 2.0)
        run!(b, n)
        @test b.potential.evaluations[] == n + 1
    end
end

@testitem "seeded thermostatted runs reproduce bit for bit" setup = [VerletFixtures] begin
    using Random
    F = VerletFixtures
    for T in (Float64, Float32), th in (LangevinBAOAB(300.0, 0.01), BussiThermostat(300.0, 50.0; removed_dof = 0))
        a = F.harmonic_simulation(T, 2.0; thermostat = th, rng = Xoshiro(42))
        b = F.harmonic_simulation(T, 2.0; thermostat = th, rng = Xoshiro(42))
        c = F.harmonic_simulation(T, 2.0; thermostat = th, rng = Xoshiro(43))
        run!(a, 200)
        run!(b, 200)
        run!(c, 200)
        @test a.system.positions == b.system.positions
        @test a.system.velocities == b.system.velocities
        @test a.system.velocities != c.system.velocities
    end
end

@testitem "thermostats on one atom and on a cell without neighbors" setup = [ThermostatFixtures] begin
    using PureAtomistic.Systems
    using Random
    F = ThermostatFixtures
    one_atom(v) = System{Float64}(zeros(3, 1), reshape(v, 3, 1), [63.546], [29], [10.0 0 0; 0 10 0; 0 0 10])
    sim = Simulation(
        one_atom([0.01, 0.0, 0.0]), F.FreeParticles{Float64}(1), VelocityVerlet(2.0);
        thermostat = BussiThermostat(300.0, 10.0), rng = Xoshiro(1)
    )
    @test_throws "pureatomistic: the Bussi thermostat needs at least one degree of freedom, got 0" step!(sim)
    sim = Simulation(
        one_atom([0.01, 0.0, 0.0]), F.FreeParticles{Float64}(1), VelocityVerlet(2.0);
        thermostat = BussiThermostat(300.0, 10.0; removed_dof = 0), rng = Xoshiro(1)
    )
    run!(sim, 10)
    @test all(isfinite, sim.system.velocities)
    sim = Simulation(
        one_atom([0.0, 0.0, 0.0]), F.FreeParticles{Float64}(1), VelocityVerlet(2.0);
        thermostat = BussiThermostat(300.0, 10.0; removed_dof = 0), rng = Xoshiro(1)
    )
    @test_throws "pureatomistic: the Bussi thermostat cannot rescale velocities with zero kinetic energy" step!(sim)
    sim = Simulation(
        one_atom([0.0, 0.0, 0.0]), F.FreeParticles{Float64}(1), VelocityVerlet(2.0);
        thermostat = LangevinBAOAB(300.0, 0.01), rng = Xoshiro(1)
    )
    run!(sim, 10)
    @test all(isfinite, sim.system.velocities)
    @test any(!iszero, sim.system.velocities)

    # Two argon atoms 10 Å apart in a 30 Å cube with a 6 Å cutoff: no pair, zero force.
    x = [0.0 10.0; 0.0 0.0; 0.0 0.0]
    cell = [30.0 0 0; 0 30 0; 0 0 30]
    for th in (LangevinBAOAB(100.0, 0.01), BussiThermostat(100.0, 10.0))
        sys = System{Float64}(copy(x), [0.001 -0.001; 0.0 0.0; 0.0 0.0], [39.948, 39.948], [18, 18], cell)
        lj = LennardJones(copy(x), cell; epsilon = 0.0104, sigma = 3.4, r_cut = 6.0)
        gas = Simulation(sys, lj, VelocityVerlet(2.0); thermostat = th, rng = Xoshiro(1))
        run!(gas, 20)
        @test iszero(gas.potential.result.forces)
        @test all(isfinite, gas.system.velocities)
    end
end

@testitem "thermostatted runs on views equal runs on arrays" setup = [VerletFixtures] begin
    using PureAtomistic.Systems
    using Random
    F = VerletFixtures
    for th in (LangevinBAOAB(300.0, 0.01), BussiThermostat(300.0, 50.0; removed_dof = 0))
        ref = F.harmonic_simulation(Float64, 2.0; thermostat = th, rng = Xoshiro(5))
        n = natoms(ref.system)
        bigx, bigv = zeros(3, n + 4), zeros(3, n + 4)
        bigx[:, 1:n] .= ref.system.positions
        bigv[:, 1:n] .= ref.system.velocities
        sys = System{Float64}(
            view(bigx, :, 1:n), view(bigv, :, 1:n), ref.system.masses, ref.system.species, ref.system.cell
        )
        sim = Simulation(sys, HarmonicPotential(copy(ref.potential.sites), 0.5), VelocityVerlet(2.0); thermostat = th, rng = Xoshiro(5))
        run!(ref, 50)
        run!(sim, 50)
        @test sys.positions == ref.system.positions
        @test sys.velocities == ref.system.velocities
        @test iszero(bigv[:, (n + 1):end])
    end
end

@testitem "thermostat steps and the gamma sampler do not allocate" tags = [:checks] setup = [VerletFixtures] begin
    using StrictModeTest, StrictMode
    using PureAtomistic.Thermostats
    using Random
    F = VerletFixtures
    register_alloc_barrier!(PureAtomistic.Potentials._regrow!)
    @noinline stepper!(s) = step!(s)
    @noinline runner!(s) = run!(s, 3)
    @noinline gamma(rng, a) = randgamma(rng, a)
    for T in (Float64, Float32)
        rng = Xoshiro(1)
        for a in (T(0.3), T(15))
            gamma(rng, a)
            @test_noalloc gamma(rng, a)
        end
        for th in (LangevinBAOAB(300.0, 0.01), BussiThermostat(300.0, 50.0))
            for make in (F.harmonic_simulation, F.lj_simulation, F.mace_simulation)
                sim = make === F.mace_simulation ? make(T, 0.5; thermostat = th) : make(T, 2.0; thermostat = th)
                stepper!(sim)
                @test_noalloc stepper!(sim)
                @test_steady_state stepper!(sim)
                @test_steady_state runner!(sim)
                make === F.harmonic_simulation || @test sim.potential.n_regrows == 0
            end
        end
    end
end

@testitem "TrimCheck: thermostats" tags = [:checks] begin
    using TrimCheck
    @validate(
        init = begin
            using PureAtomistic, PureAtomistic.Systems, PureAtomistic.Thermostats, Random
            const SYS64 = System{Float64, Matrix{Float64}, Matrix{Float64}, Vector{Float64}, Vector{Int}, Matrix{Float64}}
            const SYS32 = System{Float32, Matrix{Float32}, Matrix{Float32}, Vector{Float32}, Vector{Int}, Matrix{Float32}}
            const SIMB64 = Simulation{Float64, SYS64, HarmonicPotential{Float64}, VelocityVerlet, LangevinBAOAB, Xoshiro, Nothing}
            const SIMB32 = Simulation{Float32, SYS32, HarmonicPotential{Float32}, VelocityVerlet, LangevinBAOAB, Xoshiro, Nothing}
            const SIMS64 = Simulation{Float64, SYS64, LennardJones{Float64}, VelocityVerlet, BussiThermostat, Xoshiro, Nothing}
            const SIMS32 = Simulation{Float32, SYS32, LennardJones{Float32}, VelocityVerlet, BussiThermostat, Xoshiro, Nothing}
            const SIMN64 = Simulation{Float64, SYS64, HarmonicPotential{Float64}, VelocityVerlet, NoseHooverChain{3}, Xoshiro, Nothing}
            const SIMN32 = Simulation{Float32, SYS32, LennardJones{Float32}, VelocityVerlet, NoseHooverChain{3}, Xoshiro, Nothing}
            const SIMW64 = Simulation{Float64, SYS64, LennardJones{Float64}, VelocityVerlet, BerendsenThermostat, Xoshiro, Nothing}
            new_chain(t, τ, state) = NoseHooverChain(t, τ, state)
            new_berendsen(t, τ) = BerendsenThermostat(t, τ)
            new_baoab(t, g) = LangevinBAOAB(t, g)
            new_bussi(t, τ) = BussiThermostat(t, τ)
            new_sim(s, p, dt, th, rng) = Simulation(s, p, VelocityVerlet(dt); thermostat = th, rng)
            step_it(s) = step!(s)
            run_it(s, n) = run!(s, n)
        end,
        new_baoab(Float64, Float64),
        new_bussi(Float64, Float64),
        new_chain(Float64, Float64, Vector{Float64}),
        new_berendsen(Float64, Float64),
        new_sim(SYS64, HarmonicPotential{Float64}, Float64, LangevinBAOAB, Xoshiro),
        new_sim(SYS32, LennardJones{Float32}, Float64, BussiThermostat, Xoshiro),
        step_it(SIMB64),
        step_it(SIMB32),
        step_it(SIMS64),
        step_it(SIMS32),
        step_it(SIMN64),
        step_it(SIMN32),
        step_it(SIMW64),
        extended_energy(NoseHooverChain{3}, SYS64),
        run_it(SIMB64, Int),
        run_it(SIMS32, Int),
        randgamma(Xoshiro, Float64),
        randgamma(Xoshiro, Float32),
    )
end

@testitem "thermostat return types are concrete and the contract holds" tags = [:checks] begin
    using PureAtomistic.Systems, PureAtomistic.Thermostats
    using TypeContracts, Random
    for T in (Float64, Float32), th in (LangevinBAOAB(300.0, 0.01), BussiThermostat(300.0, 50.0))
        sys = fcc_cell(T(3.6), 1, :Cu)
        sim = Simulation(sys, HarmonicPotential(copy(sys.positions), 0.5), VelocityVerlet(1.0); thermostat = th, rng = Xoshiro(0))
        @test Base.return_types(step!, (typeof(sim),)) == [Nothing]
        @test Base.return_types(randgamma, (Xoshiro, T)) == [T]
    end
    @test LangevinBAOAB <: AbstractThermostat
    @test BussiThermostat <: AbstractThermostat
    @test NoseHooverChain <: AbstractThermostat
    @test BerendsenThermostat <: AbstractThermostat
    @verify NoseHooverChain{3} trim_compat = true
    @verify BerendsenThermostat trim_compat = true
    @verify LangevinBAOAB trim_compat = true
    @verify BussiThermostat trim_compat = true
    # A thermostat without the contract's method fails the check.
    struct NoStep <: AbstractThermostat end
    @test_throws Exception @verify NoStep
end

@testitem "BAOAB splitting order on one oscillator at ω h = 1" setup = [ThermostatFixtures] begin
    using PureAtomistic.Systems
    using Random, Statistics
    F = ThermostatFixtures
    # One atom on a spring in reduced units, m·amu = k = kT = 1 and γ = h = 1 (ω h = 1), so the
    # splitting error is large. The stationary moments of each splitting are the fixed point of
    # its linear map: BAOAB samples x exactly, ⟨x²⟩ = 1, with ⟨v²⟩ = 1 - (ω h/2)² = 0.75;
    # ABOBA gives 1 and 4/3, OBABO 4/3 and 1, AOBOA 1.128 and 1.285. 200000 steps after 100 of
    # burn-in, the 3 components averaged per step; standard errors from 20 blocks; bound 5 of
    # them. Measured (Xoshiro(1)): ⟨x²⟩ 0.9971 ± 0.0020 (z -1.4), ⟨v²⟩ 0.7501 ± 0.0019 (z 0.1).
    # The same run with the OBABO step gave ⟨x²⟩ 1.3319 (z 97) and with ABOBA ⟨v²⟩ 1.3336
    # (z 170), so a reordered step fails by at least 19 times the bound. The 100 Å cell keeps
    # the displacement far below half the cell, where the spring's minimum image would switch.
    sys = System{Float64}(zeros(3, 1), zeros(3, 1), [1 / F.AMU_LITERAL], [1], [100.0 0 0; 0 100 0; 0 0 100])
    sim = Simulation(
        sys, HarmonicPotential(zeros(3, 1), 1.0), VelocityVerlet(1.0);
        thermostat = LangevinBAOAB(1 / F.KB_LITERAL, 1.0), rng = Xoshiro(1)
    )
    run!(sim, 100)
    X2, V2 = Float64[], Float64[]
    run!(
        sim, 200_000;
        observer = s -> (push!(X2, sum(abs2, s.system.positions) / 3); push!(V2, sum(abs2, s.system.velocities) / 3))
    )
    x2, sx = F.block_mean(X2, 20)
    v2, sv = F.block_mean(V2, 20)
    @test abs(x2 - 1) <= 5 * sx
    @test abs(v2 - 0.75) <= 5 * sv
end

@testitem "seeded thermostatted runs match a golden bit pattern" setup = [ThermostatFixtures] begin
    using PureAtomistic.Systems
    using Random
    F = ThermostatFixtures
    # Pins the documented noise draw order (BAOAB: atom by atom, x, y, z; Bussi: R₁, then the
    # gamma variate). Random does not promise the same Xoshiro stream across Julia releases;
    # these bits were checked identical on Julia 1.12.7 and 1.13.3. A failure on a new release
    # calls for checking the Xoshiro stream before the thermostat.
    golden = Dict(
        LangevinBAOAB => UInt64[
            0x3fc956dc076b1f17, 0xbfc4a804008bdfe6, 0xbfa477c4bf4426fb,
            0x3ffbda6ca1f5636d, 0x3fcf761b1253c877, 0xbf66e988cfb091a7,
        ],
        BussiThermostat => UInt64[
            0x3fc9280fbf54b9fb, 0xbfc34dd2ac3d868b, 0xbfa81bcc13f32c3a,
            0x3ffbe3d4d34e3599, 0x3fcdd4c351937795, 0x3fad08ef1cfd8d23,
        ],
    )
    for th in (LangevinBAOAB(300.0, 0.01), BussiThermostat(300.0, 50.0; removed_dof = 0))
        sys = System{Float64}(
            [0.1 1.9; -0.2 0.3; 0.05 -0.1], [0.01 -0.02; 0.005 0.0; -0.01 0.015], [63.546, 1.008], [29, 1],
            [10.0 0 0; 0 10 0; 0 0 10]
        )
        sim = Simulation(
            sys, HarmonicPotential([0.0 2.0; 0.0 0.0; 0.0 0.0], 0.5), VelocityVerlet(1.0);
            thermostat = th, rng = Xoshiro(2024)
        )
        run!(sim, 10)
        @test reinterpret(UInt64, vec(sim.system.positions)) == golden[typeof(th)]
    end
end

@testitem "thermostat fallback rejects a hook it would drop" setup = [ThermostatFixtures] begin
    using PureAtomistic.Thermostats
    using PureAtomistic.Systems: no_hook
    using Random

    struct IntegrateOnly <: AbstractThermostat end
    calls = Ref(0)
    function Thermostats.thermostat_step!(::IntegrateOnly, sys, potential, dt, rng, integrate!)
        calls[] += 1
        return nothing
    end
    sys = ThermostatFixtures.ideal_gas(Float64, 4, IntegrateOnly())
    # The hook-free seven-argument call reaches the six-argument method ...
    thermostat_step!(IntegrateOnly(), sys.system, sys.potential, 1.0, Xoshiro(0), nothing, no_hook)
    @test calls[] == 1
    # ... and any other hook would be dropped, so it throws.
    @test_throws "pureatomistic: IntegrateOnly has no thermostat_step! method that takes an after_drift! hook" thermostat_step!(
        IntegrateOnly(), sys.system, sys.potential, 1.0, Xoshiro(0), nothing, s -> nothing
    )
    @test calls[] == 1
end

# Oracle: the six-argument step with the same seed, since the Bussi step moves the positions only
# through `integrate!` and ignores the hook.
@testitem "Bussi thermostat step with a hook argument equals the step without one" setup = [ThermostatFixtures] begin
    using PureAtomistic.Thermostats
    using PureAtomistic.Systems: no_hook
    using Random

    th = BussiThermostat(300.0, 10.0)
    integrate!(sys, potential) = nothing
    a = ThermostatFixtures.ideal_gas(Float64, 4, th)
    b = ThermostatFixtures.ideal_gas(Float64, 4, th)
    v0 = copy(b.system.velocities)
    thermostat_step!(th, a.system, a.potential, 2.0, Xoshiro(5), integrate!)
    thermostat_step!(th, b.system, b.potential, 2.0, Xoshiro(5), integrate!, no_hook)
    @test b.system.velocities ≈ a.system.velocities rtol = 8eps()
    # Both half-steps rescaled the velocities.
    @test !isapprox(b.system.velocities, v0; rtol = 1.0e-3)
end

@testmodule ChainFixtures begin
    using PureAtomistic
    using PureAtomistic.Systems, PureAtomistic.Thermostats
    using Random
    import PureAtomistic: n_atoms, cutoff, prepare!, energy_forces!

    # Every pair of atoms joined by a spring of stiffness `k` (eV/Å²) and rest length `r0` (Å).
    struct SpringCluster <: AbstractPotential
        k::Float64
        r0::Float64
        result::PotentialResult{Float64}
    end
    n_atoms(p::SpringCluster) = size(p.result.forces, 2)
    cutoff(::SpringCluster) = 0.0
    prepare!(::SpringCluster, positions, cell) = nothing
    function energy_forces!(p::SpringCluster, positions, cell)
        F = p.result.forces
        fill!(F, 0.0)
        E = 0.0
        for j in axes(positions, 2), i in 1:(j - 1)
            d = ntuple(c -> positions[c, i] - positions[c, j], 3)
            r = sqrt(sum(abs2, d))
            E += p.k * (r - p.r0)^2 / 2
            f = -p.k * (r - p.r0) / r
            for c in 1:3
                F[c, i] += f * d[c]
                F[c, j] -= f * d[c]
            end
        end
        p.result.energy = E
        return nothing
    end

    # Four 35 amu atoms on a tetrahedron with springs whose breathing mode, ω² = 4k/m, is ω = 0.1/fs,
    # at `temp` K without linear or angular momentum: 6 degrees of freedom.
    function cluster(dt, thermostat; temp = 300.0, seed = 2)
        x = 2.0 .* [1.0 1.0 -1.0 -1.0; 1.0 -1.0 1.0 -1.0; 1.0 -1.0 -1.0 1.0] ./ sqrt(8)
        k = 35 * AMU_IN_EV_FS2_PER_A2 * 0.1^2 / 4
        sys = System{Float64}(x, zeros(3, 4), fill(35.0, 4), fill(17, 4), zeros(3, 3))
        maxwell_boltzmann!(sys, temp, Xoshiro(seed); remove_rotation = true)
        return Simulation(sys, SpringCluster(k, 2.0, PotentialResult{Float64}(4)), VelocityVerlet(dt); thermostat, rng = Xoshiro(0))
    end

    # The chain half-step over `t` written out from eqs. (29) and (35) of Martyna et al. (1996) in BigFloat:
    # the new state and the factor of the velocities.
    function reference_half_step(state, K2, nf, kT, τ, t, substeps, weights)
        M = length(state) ÷ 2
        ξ, v = big.(state[1:M]), big.(state[(M + 1):end])
        Q = [k == 1 ? nf * big(kT) * big(τ)^2 : big(kT) * big(τ)^2 for k in 1:M]
        s = big(1.0)
        G(k) = k == 1 ? (s^2 * big(K2) - nf * big(kT)) / Q[1] : (Q[k - 1] * v[k - 1]^2 - big(kT)) / Q[k]
        for _ in 1:substeps, w in weights
            δ = big(w) * big(t) / substeps
            v[M] += δ / 2 * G(M)
            for k in (M - 1):-1:1
                a = exp(-δ / 4 * v[k + 1])
                v[k] = a * (a * v[k] + δ / 2 * G(k))
            end
            s *= exp(-δ * v[1])
            ξ .+= δ .* v
            for k in 1:(M - 1)
                a = exp(-δ / 4 * v[k + 1])
                v[k] = a * (a * v[k] + δ / 2 * G(k))
            end
            v[M] += δ / 2 * G(M)
        end
        return [ξ; v], s
    end
end

@testitem "chain and Berendsen reject invalid arguments" setup = [ThermostatFixtures] begin
    using Random
    F = ThermostatFixtures
    @test_throws "pureatomistic: the temperature of a Nosé–Hoover chain must be positive and finite, got 0" NoseHooverChain(0, 10.0, zeros(4))
    @test_throws "pureatomistic: the coupling time of a Nosé–Hoover chain must be positive and finite, got Inf" NoseHooverChain(300, Inf, zeros(4))
    @test_throws "needs an even length of at least 4, got 2" NoseHooverChain(300, 10.0, zeros(2))
    @test_throws "needs an even length of at least 4, got 5" NoseHooverChain(300, 10.0, zeros(5))
    @test_throws "pureatomistic: the state of a Nosé–Hoover chain must be finite" NoseHooverChain(300, 10.0, [NaN, 0, 0, 0])
    @test_throws "pureatomistic: removed_dof must not be negative, got -1" NoseHooverChain(300, 10.0, zeros(4); removed_dof = -1)
    @test_throws "pureatomistic: substeps must be at least 1, got 0" NoseHooverChain(300, 10.0, zeros(4); substeps = 0)
    @test_throws "pureatomistic: the weights of a Nosé–Hoover chain must sum to 1, got 0.5" NoseHooverChain(300, 10.0, zeros(4); weights = (0.5,))
    @test_throws "pureatomistic: the temperature must be non-negative and finite, got -1" BerendsenThermostat(-1, 10.0)
    @test_throws "pureatomistic: the coupling time must be positive, got 0" BerendsenThermostat(300, 0)
    @test_throws "pureatomistic: removed_dof must not be negative, got -2" BerendsenThermostat(300, 10; removed_dof = -2)
    chain = F.ideal_gas(Float64, 2, NoseHooverChain(300, 10.0, zeros(4); removed_dof = 6))
    @test_throws "pureatomistic: the Nosé–Hoover chain needs at least one degree of freedom, got 0" step!(chain)
    @test_throws "pureatomistic: the Nosé–Hoover chain needs at least one degree of freedom, got 0" extended_energy(chain.thermostat, chain.system)
    @test_throws "pureatomistic: the Berendsen thermostat needs at least one degree of freedom, got 0" step!(F.ideal_gas(Float64, 2, BerendsenThermostat(300, 10.0; removed_dof = 6)))
    @test_throws "pureatomistic: the Berendsen thermostat cannot rescale velocities with zero kinetic energy" step!(F.ideal_gas(Float64, 2, BerendsenThermostat(300, 10.0); temp = 0.0))
    # λ² = 1 + (h/τ)(T₀/T - 1) = 1 - 2 for T₀ = 0 and τ = h/2.
    @test_throws "needs a coupling time longer than the time step, got 1.0 fs for a step of 2.0 fs" step!(F.ideal_gas(Float64, 4, BerendsenThermostat(0, 1.0); dt = 2.0))
    @test_throws "needs a coupling time longer than the time step, got 2.0 fs for a step of 2.0 fs" step!(F.ideal_gas(Float64, 4, BerendsenThermostat(0, 2.0); dt = 2.0))
end

@testitem "nose-hoover: one step against BigFloat" setup = [ThermostatFixtures, ChainFixtures] begin
    using PureAtomistic.Systems
    F, C = ThermostatFixtures, ChainFixtures
    kT = KB_EV_PER_K * 350
    w1 = 1 / (2 - cbrt(2.0))
    for M in (2, 3, 5), (substeps, weights) in ((1, (w1, 1 - 2w1, w1)), (3, (1.0,)), (2, (0.25, 0.5, 0.25)))
        state0 = [0.02 * sin(1.7 * k) for k in 1:(2M)]
        th = weights == (w1, 1 - 2w1, w1) ? NoseHooverChain(350, 15.0, copy(state0); substeps) : NoseHooverChain(350, 15.0, copy(state0); substeps, weights)
        # Free particles: the integrator leaves the velocities unchanged, so a step is two half-steps.
        sim = F.ideal_gas(Float64, 4, th; dt = 2.0)
        v0 = copy(sim.system.velocities)
        K2 = 2 * kinetic_energy(sim.system)
        a, s1 = C.reference_half_step(state0, K2, 9, kT, 15.0, 1.0, substeps, weights)
        b, s2 = C.reference_half_step(a, s1^2 * K2, 9, kT, 15.0, 1.0, substeps, weights)
        step!(sim)
        @test maximum(abs, th.state .- b) <= 64 * eps() * maximum(abs, state0)
        @test maximum(abs, sim.system.velocities .- s1 * s2 .* v0) <= 64 * eps() * maximum(abs, v0)
        Q = kT * 15.0^2
        e = 9 * (Q * b[M + 1]^2 / 2 + kT * b[1]) + sum(Q * b[M + k]^2 / 2 + kT * b[k] for k in 2:M)
        @test extended_energy(th, sim.system) ≈ e rtol = 64 * eps()
    end
end

@testitem "nose-hoover: reversible" setup = [ThermostatFixtures] begin
    using Random
    F = ThermostatFixtures
    state = [0.01, -0.02, 0.015, 0.03, -0.01, 0.02]
    sim = F.ideal_gas(Float64, 4, NoseHooverChain(300, 20.0, copy(state)); temp = 500.0)
    v0 = copy(sim.system.velocities)
    nothing_moves(sys, potential) = nothing
    step(t) = PureAtomistic.Thermostats.thermostat_step!(sim.thermostat, sim.system, sim.potential, t, Xoshiro(1), nothing_moves)
    step(2.0)
    @test maximum(abs, sim.system.velocities .- v0) > 1.0e-3 * maximum(abs, v0)
    step(-2.0)
    @test maximum(abs, sim.system.velocities .- v0) <= 64 * eps() * maximum(abs, v0)
    @test maximum(abs, sim.thermostat.state .- state) <= 64 * eps() * maximum(abs, state)
end

@testitem "nose-hoover: conserved" setup = [ChainFixtures] begin
    C = ChainFixtures
    # The largest deviation of total plus extended energy from its start over `nsteps` steps.
    function drift(dt, nsteps)
        th = NoseHooverChain(300.0, 20.0, zeros(6); removed_dof = 6)
        sim = C.cluster(dt, th)
        E0, d = total_energy(sim) + extended_energy(th, sim.system), 0.0
        for _ in 1:nsteps
            step!(sim)
            d = max(d, abs(total_energy(sim) + extended_energy(th, sim.system) - E0))
        end
        return d
    end
    long, coarse, fine = drift(0.5, 5000), drift(0.5, 200), drift(0.25, 400)
    println("nose-hoover: conserved energy within $long eV over 2.5 ps, $coarse and $fine eV over 100 fs at 0.5 and 0.25 fs")
    # 1e-5 Ha.
    @test long <= 1.0e-5 * 27.211386245988
    @test coarse / fine ≈ 4 rtol = 0.1
end

@testitem "nose-hoover: temperature" tags = [:checks] setup = [ThermostatFixtures, ChainFixtures] begin
    using PureAtomistic.Systems
    F, C = ThermostatFixtures, ChainFixtures
    sim = C.cluster(0.5, NoseHooverChain(300.0, 10.0, zeros(6); removed_dof = 6))
    T = Float64[]
    run!(sim, 1000)
    run!(sim, 200_000; observer = s -> push!(T, temperature(s.system; dof = 6)))
    # Blocks of 5000 steps, 2500 fs = 250 τ.
    m, se = F.block_mean(T, 40)
    println("nose-hoover: mean temperature $m K, standard error $se K")
    @test se <= 0.02 * 300
    @test abs(m - 300) <= 4 * se
end

@testitem "berendsen: relaxation" setup = [ThermostatFixtures] begin
    using PureAtomistic.Systems
    F = ThermostatFixtures
    for T in (Float64, Float32)
        sim = F.ideal_gas(T, 11, BerendsenThermostat(300.0, 20.0); temp = 30.0, dt = 2.0)
        Kbar = 30 / 2 * F.KB_LITERAL * 300
        for _ in 1:20
            K = Float64(kinetic_energy(sim.system))
            step!(sim)
            @test Float64(kinetic_energy(sim.system)) ≈ K + 2.0 / 20.0 * (Kbar - K) rtol = 8 * eps(T)
        end
        # An infinite coupling time leaves the velocities as they are.
        free = F.ideal_gas(T, 4, BerendsenThermostat(300.0, Inf))
        v0 = copy(free.system.velocities)
        run!(free, 5)
        @test free.system.velocities == v0
    end
end

@testitem "chain and Berendsen runs reproduce, on views and with a hook" setup = [VerletFixtures] begin
    using PureAtomistic.Systems
    using Random
    F = VerletFixtures
    for T in (Float64, Float32), make in (() -> NoseHooverChain(300.0, 50.0, zeros(6); removed_dof = 0), () -> BerendsenThermostat(300.0, 50.0; removed_dof = 0))
        a = F.harmonic_simulation(T, 2.0; thermostat = make(), rng = Xoshiro(1))
        b = F.harmonic_simulation(T, 2.0; thermostat = make(), rng = Xoshiro(2))
        s = a.system
        n = natoms(s)
        bigx, bigv = zeros(T, 3, n + 2), zeros(T, 3, n + 2)
        bigx[:, 1:n] .= s.positions
        bigv[:, 1:n] .= s.velocities
        sys = System{T}(view(bigx, :, 1:n), view(bigv, :, 1:n), s.masses, s.species, s.cell)
        c = Simulation(sys, HarmonicPotential(copy(a.potential.sites), T(0.5)), VelocityVerlet(2.0); thermostat = make(), rng = Xoshiro(3))
        run!(a, 50)
        run!(b, 50)
        run!(c, 50)
        # Neither thermostat draws random numbers.
        @test a.system.velocities == b.system.velocities && a.system.positions == b.system.positions
        @test sys.velocities == a.system.velocities && sys.positions == a.system.positions
        @test iszero(bigv[:, (n + 1):end])
        # With a hook argument the step is the step without one.
        inner!(x, potential) = PureAtomistic.advance!(VelocityVerlet(2.0), x, potential)
        PureAtomistic.Thermostats.thermostat_step!(a.thermostat, a.system, a.potential, 2.0, a.rng, inner!)
        PureAtomistic.Thermostats.thermostat_step!(b.thermostat, b.system, b.potential, 2.0, b.rng, inner!, x -> error("the hook is integrate!'s"))
        @test a.system.velocities == b.system.velocities
    end
end

# The dynamics of four atoms on springs that Molly computed; `reference/molly/README.md` says what is comparable.
@testmodule MollyValues begin
    using PureAtomistic
    using PureAtomistic.Potentials, PureAtomistic.Systems
    using TOML
    import PureAtomistic: n_atoms, cutoff, prepare!, energy_forces!

    const DATA = TOML.parsefile(joinpath(@__DIR__, "reference", "molly", "values.toml"))
    matrix(v) = Matrix{Float64}(reduce(hcat, v))

    # Springs `k_pair (r - r0)² / 2` between all pairs and `k_site[a] |x_a - s_a|² / 2` to one site per atom.
    struct SiteSprings <: AbstractPotential
        k_pair::Float64
        r0::Float64
        k_site::Vector{Float64}
        sites::Matrix{Float64}
        result::PotentialResult{Float64}
    end
    function SiteSprings()
        m = DATA["model"]
        return SiteSprings(m["k_pair"], m["r0"], Float64.(m["k_site"]), matrix(m["sites"]), PotentialResult{Float64}(4))
    end
    n_atoms(p::SiteSprings) = length(p.k_site)
    cutoff(::SiteSprings) = 0.0
    prepare!(::SiteSprings, positions, cell) = nothing
    function energy_forces!(p::SiteSprings, positions, cell)
        F, E = p.result.forces, 0.0
        for a in axes(F, 2), c in 1:3
            d = positions[c, a] - p.sites[c, a]
            E += p.k_site[a] * d^2 / 2
            F[c, a] = -p.k_site[a] * d
        end
        for j in axes(F, 2), i in 1:(j - 1)
            d = ntuple(c -> positions[c, i] - positions[c, j], 3)
            r = sqrt(sum(abs2, d))
            E += p.k_pair * (r - p.r0)^2 / 2
            f = -p.k_pair * (r - p.r0) / r
            for c in 1:3
                F[c, i] += f * d[c]
                F[c, j] -= f * d[c]
            end
        end
        p.result.energy = E
        return nothing
    end

    function start(dt, thermostat; rng)
        v = DATA["verlet"]
        sys = System{Float64}(matrix(v["x0"]), matrix(v["v0"]), fill(DATA["model"]["mass"], 4), fill(17, 4), zeros(3, 3))
        return Simulation(sys, SiteSprings(), VelocityVerlet(dt); thermostat, rng)
    end
end

@testitem "molly: velocity verlet" setup = [MollyValues] begin
    using PureAtomistic.Systems
    using Random: Xoshiro
    M = MollyValues
    @test M.DATA["model"]["kb"] == KB_EV_PER_K && M.DATA["model"]["amu"] == AMU_IN_EV_FS2_PER_A2
    sim = M.start(M.DATA["verlet"]["dt"], nothing; rng = Xoshiro(0))
    for f in M.DATA["verlet"]["frames"]
        run!(sim, f["step"] - sim.step_count)
        @test sim.system.positions ≈ M.matrix(f["positions"]) rtol = 1.0e-10
        @test sim.system.velocities ≈ M.matrix(f["velocities"]) rtol = 1.0e-10
        @test sim.potential.result.energy ≈ f["potential"] rtol = 1.0e-10
        @test kinetic_energy(sim.system) ≈ f["kinetic"] rtol = 1.0e-10
    end
end

@testitem "molly: chain update" setup = [MollyValues] begin
    using PureAtomistic.Systems
    using PureAtomistic.Thermostats: Thermostats, NoseHooverChain
    using Random: Xoshiro
    c = MollyValues.DATA["chain"]
    state = Float64[c["xi0"]; c["v0"]]
    chain = NoseHooverChain(c["temperature"], c["tau"], state; removed_dof = 12 - c["n_dof"], substeps = c["n_mts"], weights = (1.0,))
    sys = MollyValues.start(1.0, nothing; rng = Xoshiro(0)).system
    sys.velocities .*= sqrt(c["ke_ratio"] * c["n_dof"] * KB_EV_PER_K * c["temperature"] / (2 * kinetic_energy(sys)))
    v0 = copy(sys.velocities)
    for call in 1:10
        Thermostats._chain_half_step!(chain, sys, c["dt"])
        call in (1, 10) || continue
        want = c["after_$call"]
        @test sys.velocities ≈ want["scale"] .* v0 rtol = 1.0e-12
        @test state ≈ Float64[want["xi"]; want["v"]] rtol = 1.0e-12
    end
end

# 10⁶ steps per thermostat. The chains of the two codes are two splittings of the same equations, so only
# averages can be compared.
@testitem "molly: averages" tags = [:checks] setup = [MollyValues] begin
    using PureAtomistic.Systems
    using PureAtomistic.Thermostats: BussiThermostat, NoseHooverChain, extended_energy
    using Random: Xoshiro
    mean(x) = sum(x) / length(x)
    var(x) = sum(abs2, x .- mean(x)) / (length(x) - 1)
    for (name, thermostat) in (
            ("nhc", w -> NoseHooverChain(w["temperature"], w["tau"], zeros(6); removed_dof = 12 - w["n_dof"])),
            ("csvr", w -> BussiThermostat(w["temperature"], w["tau"]; removed_dof = 12 - w["n_dof"])),
        )
        w = MollyValues.DATA[name]
        sim = MollyValues.start(w["dt"], thermostat(w); rng = Xoshiro(1))
        K, H = Float64[], Float64[]
        function record(s)
            push!(K, kinetic_energy(s.system))
            name == "nhc" && push!(H, total_energy(s) + extended_energy(s.thermostat, s.system))
            return nothing
        end
        run!(sim, w["steps"]; observer = record)
        k = @view K[(length(K) ÷ 10 + 1):end]
        blocks = collect(Iterators.partition(k, length(k) ÷ 50))[1:50]
        m = mean(k)
        σm = sqrt(var(mean.(blocks)) / 50)
        σv = sqrt(var([mean((b .- m) .^ 2) for b in blocks]) / 50)
        println("molly: $name, mean $m ± $σm against $(w["mean"]) ± $(w["mean_error"]), variance $(var(k)) ± $σv against $(w["variance"]) ± $(w["variance_error"])")
        @test abs(m - w["mean"]) <= 4 * hypot(σm, w["mean_error"])
        @test abs(var(k) - w["variance"]) <= 4 * hypot(σv, w["variance_error"])
        # The chain keeps its conserved quantity over the whole run to a tenth of k_B T.
        name == "nhc" && println("molly: spread of the conserved quantity $(maximum(H) - minimum(H)) eV")
        name == "nhc" && @test maximum(H) - minimum(H) <= 0.1 * KB_EV_PER_K * w["temperature"]
    end
end
