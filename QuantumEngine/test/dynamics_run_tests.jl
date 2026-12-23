# Molecular-dynamics runs: the integration against the closed form of velocity Verlet on a harmonic pair,
# energy and momentum conservation on Hartree-Fock energies, failures, files and options.

@testmodule MDModels begin
    using QuantumEngine
    using QuantumEngine.Units: BOHR_TO_ANGSTROM, HARTREE_TO_EV, AMU_TO_KG, ELEMENTARY_CHARGE
    using StaticArrays: SVector

    # One amu in electron masses and one fs in atomic units of time, from the constants of `Units`.
    const AMU_FS2 = AMU_TO_KG / ELEMENTARY_CHARGE * 1.0e10        # eV fs²/Å² per amu
    const AU_FS = sqrt(9.1093837015e-31 * (BOHR_TO_ANGSTROM * 1.0e-10)^2 / (HARTREE_TO_EV * ELEMENTARY_CHARGE)) * 1.0e15

    # Two atoms joined by a spring of `k` Ha/bohr² and rest length `r0` bohr.
    struct Spring
        k::Float64
        r0::Float64
    end
    function (s::Spring)(mol)
        d = mol.atoms[2].position - mol.atoms[1].position
        r = sqrt(sum(abs2, d))
        g = s.k * (r - s.r0) * d / r
        return s.k * (r - s.r0)^2 / 2, hcat(-g, g)
    end
    pair(r; mass = 35.0) = Molecule([Atom("Cl", [0.0, 0.0, 0.0]; mass), Atom("Cl", [0.0, 0.0, r]; mass)])

    # Free atoms.
    free(mol) = (0.0, zeros(3, length(mol.atoms)))

    hydrogen(r) = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, r])])

    # Springs of `k` Ha/bohr² between all pairs of atoms at the distances `r0` of `mol`.
    struct Springs
        k::Float64
        r0::Matrix{Float64}
    end
    Springs(k, mol::Molecule) = Springs(k, [sqrt(sum(abs2, a.position - b.position)) for a in mol.atoms, b in mol.atoms])
    function (s::Springs)(mol)
        E, G = 0.0, zeros(3, length(mol.atoms))
        for i in axes(G, 2), j in 1:(i - 1)
            d = mol.atoms[i].position - mol.atoms[j].position
            r = sqrt(sum(abs2, d))
            E += s.k * (r - s.r0[i, j])^2 / 2
            g = s.k * (r - s.r0[i, j]) * d / r
            G[:, i] .+= g
            G[:, j] .-= g
        end
        return E, G
    end

    # Σ_a x_a × y_a, with X about the center of mass for the masses m.
    function cross_sum(X, Y, m)
        R = X .- X * m ./ sum(m)
        return sum([R[2, a] * Y[3, a] - R[3, a] * Y[2, a], R[3, a] * Y[1, a] - R[1, a] * Y[3, a], R[1, a] * Y[2, a] - R[2, a] * Y[1, a]] for a in eachindex(m))
    end

    # Linear and angular momentum of a frame about the center of mass, and its torque, in atomic units.
    function momenta(frame, m)
        me = m ./ (9.1093837015e-31 / AMU_TO_KG)
        X, V = frame.positions ./ BOHR_TO_ANGSTROM, frame.velocities ./ BOHR_TO_ANGSTROM .* AU_FS
        F = frame.forces .* (BOHR_TO_ANGSTROM / HARTREE_TO_EV)
        return (; P = V * me, L = cross_sum(X, V .* me', m), torque = cross_sum(X, F, m))
    end
end

@testitem "md: verlet exact" setup = [MDModels] begin
    using QuantumEngine.Dynamics: MDOptions, run_md
    using QuantumEngine.Units: BOHR_TO_ANGSTROM, HARTREE_TO_EV
    M = MDModels
    k, r0, dt = 0.2, 3.0, 0.5
    r = run_md(M.Spring(k, r0), M.pair(r0 + 0.1); options = MDOptions(; dt_fs = dt, nsteps = 10_000, temperature_K = 0, thermostat = :nve))
    @test length(r.frames) == 10_001 && r.dof == 1
    kA, μ = k * HARTREE_TO_EV / BOHR_TO_ANGSTROM^2, 35 / 2 * M.AMU_FS2
    ω = sqrt(kA / μ)
    x = [f.positions[3, 2] - f.positions[3, 1] - r0 * BOHR_TO_ANGSTROM for f in r.frames]
    v = [f.velocities[3, 2] - f.velocities[3, 1] for f in r.frames]
    # The quantity velocity Verlet conserves exactly for a harmonic force.
    H = @. μ * v^2 / 2 + kA * x^2 / 2 * (1 - (ω * dt)^2 / 4)
    @test maximum(abs, H .- H[1]) <= 1.0e-11 * H[1]
    @test maximum(abs, r.conserved .- r.conserved[1]) <= 1.0e-6 * HARTREE_TO_EV
    # The period from the upward zero crossings, against cos(ω̃ dt) = 1 - (ω dt)²/2.
    up = [i - 1 + x[i] / (x[i] - x[i + 1]) for i in 1:(length(x) - 1) if x[i] < 0 <= x[i + 1]]
    period = (up[end] - up[1]) / (length(up) - 1) * dt
    @test period ≈ 2π * dt / acos(1 - (ω * dt)^2 / 2) rtol = 1.0e-6
    @test period ≈ 2π / ω rtol = 1.0e-3
end

@testitem "md: h2 nve" setup = [MDModels] begin
    using QuantumEngine.Dynamics: MDOptions, run_md
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.SCF: HartreeFock, PackedJK, SCFOptions
    using QuantumEngine.Units: HARTREE_TO_EV
    function drift(dt, nsteps)
        ev = Evaluator(HartreeFock(PackedJK()), "sto-3g"; scf_options = SCFOptions(; energy_tol = 1.0e-10))
        r = run_md(ev, MDModels.hydrogen(1.4); options = MDOptions(; dt_fs = dt, nsteps, temperature_K = 0, thermostat = :nve))
        return maximum(abs, r.conserved .- r.conserved[1]) / HARTREE_TO_EV
    end
    fine, coarse = drift(0.1, 200), drift(0.2, 100)
    println("md: h2 energy within $fine Ha at 0.1 fs and $coarse Ha at 0.2 fs over 20 fs")
    @test fine <= 1.0e-5
    @test coarse / fine ≈ 4 rtol = 0.15
end

@testitem "md: momentum" setup = [MDModels, Fixtures] begin
    using QuantumEngine.Dynamics: MDOptions, run_md
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.SCF: HartreeFock, PackedJK, SCFOptions
    using QuantumEngine.Vibrations: masses
    M = MDModels
    mol = Fixtures.water()
    m = masses(mol)
    options = MDOptions(; nsteps = 20, temperature_K = 300, thermostat = :nve)
    # Springs exert no torque, so the integrator alone decides what is left.
    r = run_md(M.Springs(0.5, mol), mol; options)
    last_frame = M.momenta(r.frames[end], m)
    @test maximum(abs, last_frame.P) <= 1.0e-10
    @test maximum(abs, last_frame.L) <= 1.0e-10
    # The gradient of a density converged to a threshold has a small torque τ. Velocity Verlet changes L by
    # exactly dt (τₖ + τₖ₊₁) / 2 in step k.
    ev = Evaluator(HartreeFock(PackedJK()), "sto-3g"; scf_options = SCFOptions(; energy_tol = 2.0e-12, commutator_tol = 5.0e-12, density_tol = 1.0e-12))
    r = run_md(ev, mol; options)
    @test r.dof == 3
    @test r.temperature[1] ≈ 300 rtol = 1.0e-13
    q = [M.momenta(f, m) for f in r.frames]
    @test maximum(abs, q[end].P) <= 1.0e-10
    @test maximum(abs, q[end].L) <= 1.0e-10
    ΔL = options.dt_fs / M.AU_FS * (sum(x.torque for x in q) - (q[1].torque + q[end].torque) / 2)
    println("md: water after 20 steps, P = $(q[end].P), L = $(q[end].L), from the torques $(ΔL) atomic units")
    @test maximum(abs, q[end].L - q[1].L - ΔL) <= 1.0e-12
end

@testitem "md: thermostats" setup = [MDModels] begin
    using QuantumEngine.Dynamics: MDOptions, run_md
    M = MDModels
    spring, mol = M.Spring(0.2, 3.0), M.pair(3.05)
    run(thermostat; kw...) = run_md(spring, mol; options = MDOptions(; nsteps = 200, temperature_K = 300, tau_fs = 20, thermostat, kw...))
    nve, nhc, csvr, berendsen = run(:nve), run(:nhc), run(:csvr), run(:berendsen)
    # The same first velocities, then four different runs.
    @test all(r -> r.frames[1].velocities == nve.frames[1].velocities, (nhc, csvr, berendsen))
    @test length(unique(r -> r.frames[end].positions, (nve, nhc, csvr, berendsen))) == 4
    @test all(isnan, csvr.conserved) && all(isnan, berendsen.conserved)
    # The chain exchanges energy with the pair, and only the sum with its own energy is conserved.
    total(r) = [f.energy for f in r.frames] .+ r.temperature .* (8.617333262145179e-5 / 2)
    spread(x) = maximum(x) - minimum(x)
    @test nve.conserved ≈ total(nve) rtol = 1.0e-12
    @test spread(nhc.conserved) < 0.05 * spread(total(nhc))
    # Free atoms relax to the target temperature at the reported degrees of freedom: 3 atoms without drift have
    # 3. Weak coupling reaches it, and the stochastic one samples it (4000 steps at a coupling time of 2 steps;
    # the bound is 5 standard errors with 1000 independent samples).
    three = Molecule([Atom("Cl", [0.0, 0.0, 0.0]), Atom("Cl", [0.0, 0.0, 4.0]), Atom("Cl", [0.0, 3.0, 1.0])])
    weak = run_md(M.free, three; options = MDOptions(; nsteps = 400, temperature_K = 300, tau_fs = 5, thermostat = :berendsen), velocities = [0.0 0.0 0.0; 0.0 0.0 0.0; -0.001 0.001 0.0])
    @test weak.dof == 3
    @test weak.temperature[1] < 100
    @test weak.temperature[end] ≈ 300 rtol = 1.0e-6
    sampled = run_md(M.free, three; options = MDOptions(; nsteps = 4000, temperature_K = 300, tau_fs = 1, thermostat = :csvr))
    @test sum(sampled.temperature) / 4001 ≈ 300 rtol = 5 * sqrt(2 / 3 / 1000)
    # The length of the chain and the coupling time enter.
    @test run(:nhc; nhc_length = 5).frames[end].positions != nhc.frames[end].positions
    @test run(:nhc; tau_fs = 40).frames[end].positions != nhc.frames[end].positions
end

@testitem "md: evaluator failure" setup = [MDModels] begin
    using QuantumEngine.Dynamics: MDOptions, MDStepError, run_md
    import PureAtomistic
    M = MDModels
    function failing(k)
        calls = Ref(0)
        return mol -> ((calls[] += 1) == k + 1 ? throw(ErrorException("no energy")) : M.Spring(0.2, 3.0)(mol))
    end
    mktempdir() do dir
        for k in (0, 1, 3)
            path = joinpath(dir, "run$k.xyz")
            err = try
                run_md(failing(k), M.pair(3.1); options = MDOptions(; nsteps = 5, temperature_K = 0, thermostat = :nve, trajectory_path = path))
            catch e
                e
            end
            @test err isa MDStepError
            @test err.step == k
            @test err.cause == ErrorException("no energy")
            @test startswith(sprint(showerror, err), "dynamics: step $k failed")
            # The reader takes no empty file, which is what a failure at step 0 leaves.
            @test (iszero(k) ? filesize(path) : length(PureAtomistic.IO.read_extxyz(path))) == k
            @test countlines(joinpath(dir, "run$k.csv")) == k + 1
        end
        # A failure to write is not a failed step.
        @test_throws SystemError run_md(M.free, M.pair(3.1); options = MDOptions(; nsteps = 1, trajectory_path = joinpath(dir, "none", "a.xyz")))
    end
    @test_throws InterruptException run_md(mol -> throw(InterruptException()), M.pair(3.1); options = MDOptions(; nsteps = 1))
end

@testitem "md: small systems" setup = [MDModels] begin
    using QuantumEngine.Dynamics: MDOptions, run_md
    M = MDModels
    atom = Molecule([Atom("Ar", [0.1, 0.2, 0.3])])
    r = run_md(M.free, atom; options = MDOptions(; nsteps = 10, temperature_K = 300, thermostat = :nve))
    @test r.dof == 3
    @test r.temperature ≈ fill(300.0, 11) rtol = 1.0e-13
    v = r.frames[1].velocities
    @test !iszero(v) && r.frames[end].velocities == v
    @test r.frames[end].positions ≈ r.frames[1].positions .+ 5.0 .* v rtol = 1.0e-13
    @test run_md(M.free, atom; options = MDOptions(; nsteps = 1)).dof == 3
    # Two atoms: one degree of freedom without drift, six with it.
    @test run_md(M.free, M.pair(3.0); options = MDOptions(; nsteps = 1)).dof == 1
    @test run_md(M.free, M.pair(3.0); options = MDOptions(; nsteps = 1, remove_drift = false)).dof == 6
    # No step: the start frame alone.
    @test length(run_md(M.free, atom; options = MDOptions(; nsteps = 0)).frames) == 1
    calls = Ref(0)
    ghost = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H@", [0.0, 0.0, 1.0])])
    @test_throws "atom 2 is a ghost" run_md(mol -> (calls[] += 1; M.free(mol)), ghost)
    @test iszero(calls[])
    # Single precision throughout.
    h = Molecule([Atom("H", Float32[0, 0, 0]), Atom("H", Float32[0, 0, 1.5])])
    s = run_md(mol -> (0.0f0, zeros(Float32, 3, 2)), h; options = MDOptions(; nsteps = 2))
    @test eltype(s.conserved) === Float32 && s.frames[1].positions isa Matrix{Float32}
    @test s.temperature[1] ≈ 298.15 rtol = 1.0e-5
end

@testitem "md: reproducible" setup = [MDModels] begin
    using QuantumEngine.Dynamics: MDOptions, run_md
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.SCF: HartreeFock, PackedJK
    mol = MDModels.hydrogen(1.45)
    atoms = copy(mol.atoms)
    function run(seed)
        ev = Evaluator(HartreeFock(PackedJK()), "sto-3g")
        return run_md(ev, mol; options = MDOptions(; nsteps = 5, thermostat = :csvr, tau_fs = 10, seed))
    end
    a, b, c = run(1), run(1), run(2)
    same(x, y) = all(i -> x.frames[i].positions == y.frames[i].positions && x.frames[i].velocities == y.frames[i].velocities && x.frames[i].energy == y.frames[i].energy, 1:6)
    @test same(a, b)
    @test !same(a, c)
    @test mol.atoms == atoms
end

@testitem "md: given velocities" setup = [MDModels] begin
    using OffsetArrays: OffsetArray
    using QuantumEngine.Dynamics: MDOptions, run_md
    M = MDModels
    o = MDOptions(; nsteps = 1, thermostat = :nve)
    stretch = [0.0 0.0; 0.0 0.0; -0.01 0.01]
    r = run_md(M.free, M.pair(3.0), options = o, velocities = stretch)
    @test r.frames[1].velocities == stretch
    @test stretch == [0.0 0.0; 0.0 0.0; -0.01 0.01]
    for v in (OffsetArray(stretch, -1, 3), view([stretch stretch], :, 1:2))
        @test run_md(M.free, M.pair(3.0); options = o, velocities = v).frames[1].velocities == stretch
    end
    @test_throws "dynamics: the given velocities have a linear momentum" run_md(M.free, M.pair(3.0); options = o, velocities = stretch .+ 0.001)
    turn = [-0.01 0.01; 0.0 0.0; 0.0 0.0]
    @test_throws "dynamics: the given velocities have an angular momentum" run_md(M.free, M.pair(3.0); options = o, velocities = turn)
    free = MDOptions(; nsteps = 1, thermostat = :nve, remove_drift = false)
    @test run_md(M.free, M.pair(3.0); options = free, velocities = turn).frames[1].velocities == turn
    @test_throws "dynamics: velocities have size (3, 3), expected (3, 2)" run_md(M.free, M.pair(3.0); options = o, velocities = zeros(3, 3))
    @test_throws "dynamics: the velocities must be finite" run_md(M.free, M.pair(3.0); options = o, velocities = fill(NaN, 3, 2))
end

@testitem "md: files" setup = [MDModels] begin
    using QuantumEngine.Dynamics: MDOptions, run_md
    using QuantumEngine.IO: Logger
    import PureAtomistic
    M = MDModels
    mktempdir() do dir
        path = joinpath(dir, "traj.extxyz")
        out = IOBuffer()
        r = run_md(M.Spring(0.2, 3.0), M.pair(3.1); options = MDOptions(; nsteps = 4, trajectory_path = path), logger = Logger(out, devnull))
        frames = PureAtomistic.IO.read_extxyz(path)
        @test length(frames) == 5
        for (a, b) in zip(frames, r.frames)
            @test a.species == ["Cl", "Cl"] && a.pbc == (false, false, false) && isempty(a.cell)
            @test a.positions == b.positions && a.velocities == b.velocities && a.forces == b.forces
            @test a.energy == b.energy && a.time == b.time
        end
        lines = readlines(joinpath(dir, "traj.csv"))
        @test lines[1] == "step,time_fs,potential,kinetic,conserved,temperature"
        rows = [parse.(Float64, split(l, ',')) for l in lines[2:end]]
        @test [x[1] for x in rows] == 0:4 && [x[2] for x in rows] == 0.0:0.5:2.0
        @test [x[3] for x in rows] == [f.energy for f in r.frames]
        @test [x[5] for x in rows] == r.conserved && [x[6] for x in rows] == r.temperature
        # One degree of freedom: K = k_B T / 2.
        @test [x[4] for x in rows] ≈ r.temperature .* (8.617333262145179e-5 / 2) rtol = 1.0e-12
        @test count("MD step", String(take!(out))) == 5
    end
end

@testitem "md: options" setup = [MDModels] begin
    using QuantumEngine.Dynamics: MDOptions, run_md
    using StaticArrays: SVector
    o = MDOptions()
    @test (o.dt_fs, o.nsteps, o.temperature_K, o.thermostat, o.tau_fs, o.nhc_length, o.remove_drift, o.seed, o.trajectory_path) ==
        (0.5, 1000, 298.15, :nhc, 100.0, 3, true, 0x853C49E6748FEA9B, nothing)
    @test_throws "use the chain, thermostat = :nhc" MDOptions(; thermostat = :nose_hoover)
    @test_throws NotImplemented MDOptions(; thermostat = :nose_hoover)
    @test_throws "dynamics: unknown thermostat :andersen (expected :nve, :nhc, :csvr or :berendsen)" MDOptions(; thermostat = :andersen)
    @test_throws "dynamics: the time step must be positive and finite, got 0.0 fs" MDOptions(; dt_fs = 0)
    @test_throws "dynamics: nsteps must be ≥ 0, got -1" MDOptions(; nsteps = -1)
    @test_throws "dynamics: the temperature must be ≥ 0 and finite, got -1.0 K" MDOptions(; temperature_K = -1)
    @test_throws "dynamics: the thermostat :csvr needs a temperature above 0 K" MDOptions(; temperature_K = 0, thermostat = :csvr)
    @test_throws "dynamics: the coupling time must be positive and finite, got 0.0 fs" MDOptions(; tau_fs = 0)
    @test_throws "dynamics: nhc_length must be ≥ 2, got 1" MDOptions(; nhc_length = 1)
    @test_throws "ends in .csv" MDOptions(; trajectory_path = "a.csv")
    @test_throws "ends in .csv" MDOptions(; trajectory_path = "a.CSV")
    # Without a thermostat its coupling time and the length of its chain are not read.
    @test MDOptions(; thermostat = :nve, tau_fs = 0, nhc_length = 1, temperature_K = 0).thermostat === :nve
    M = MDModels
    charged = Molecule(M.pair(3.0).atoms; point_charges = [PointCharge(1.0, SVector(0.0, 0.0, 9.0))])
    @test_throws "dynamics: external point charges do not conserve the momentum" run_md(M.free, charged; options = MDOptions(; nsteps = 1))
    @test run_md(M.free, charged; options = MDOptions(; nsteps = 1, remove_drift = false)).dof == 6
end

@testitem "TrimCheck: molecular-dynamics runs" tags = [:checks] begin
    using TrimCheck
    @validate(
        init = begin
            using QuantumEngine
            include(joinpath(pkgdir(QuantumEngine), "test", "trim_patches.jl"))
            using QuantumEngine.Dynamics, QuantumEngine.Gradients
            using QuantumEngine.SCF: HartreeFock, JKPath
            const Mol = Molecule{Float64, Vector{Atom{Float64}}}
            const Ev = Evaluator{Float64, HartreeFock{JKPath{Float64}}}
            options(dt, n, T, th, path) = MDOptions(; dt_fs = dt, nsteps = n, temperature_K = T, thermostat = th, trajectory_path = path)
            run_it(ev, mol, o) = run_md(ev, mol; options = o)
            run_from(ev, mol, o, v) = run_md(ev, mol; options = o, velocities = v)
        end,
        options(Float64, Int, Float64, Symbol, String),
        options(Float64, Int, Float64, Symbol, Nothing),
        run_it(Ev, Mol, MDOptions),
        run_from(Ev, Mol, MDOptions, Matrix{Float64}),
    )
end
