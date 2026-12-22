# Molecular dynamics against the oracle's captured trajectories (`[md.<name>]` in `test/oracle/references.toml`,
# RHF/STO-3G) and its velocity autocorrelation and spectrum of a synthetic trajectory (`bench/results/oracle_cache`).

@testmodule MDOracle begin
    using QuantumEngine
    using QuantumEngine.Dynamics: EvaluatorPotential, molecule_system
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.SCF: HartreeFock, PackedJK, SCFOptions
    using QuantumEngine.Units: BOHR_TO_ANGSTROM, HARTREE_TO_EV
    using PureAtomistic, TOML
    using Random: Xoshiro

    using Test

    export compare

    const DIR = joinpath(pkgdir(QuantumEngine), "test", "oracle")
    # The oracle's conversions (`dynamics/bomd.rs:49-54`).
    const TIME_AU_PER_FS = 41.341374575751
    const ME_PER_AMU = 1822.888486209

    capture(name) = TOML.parsefile(joinpath(DIR, "references.toml"))["md"][name]
    tolerance(quantity) = TOML.parsefile(joinpath(DIR, "tolerances.toml"))["md"][quantity]["value"]

    "The captured frames as `3 × n × frames`."
    frames(c, key) = reshape(Float64.(c[key]), 3, length(c["masses"]), :)

    """
    The potential energies (Ha), positions (bohr) and largest gradient component (Ha/bohr) of the run of the capture `c`: its first frame, its masses
    and its settings, integrated by velocity Verlet with `thermostat(; T, τ, removed_dof)`.
    """
    function trajectory(c, thermostat)
        X, V = frames(c, "positions"), frames(c, "velocities")
        symbols = length(c["masses"]) == 2 ? ["H", "H"] : ["O", "H", "H"]
        mol = Molecule([Atom(symbols[a], X[:, a, 1]; mass = c["masses"][a]) for a in eachindex(symbols)])
        ev = Evaluator(HartreeFock(PackedJK()), c["basis"]; scf_options = SCFOptions(; energy_tol = c["scf_convergence"], max_iterations = 100))
        sys = molecule_system(mol)
        sys.velocities .= V[:, :, 1] .* (BOHR_TO_ANGSTROM * TIME_AU_PER_FS)
        n = length(symbols)
        sim = PureAtomistic.Simulation(
            sys, EvaluatorPotential(ev, mol), PureAtomistic.VelocityVerlet(c["dt"]);
            thermostat = thermostat(; T = c["temperature"], τ = c["tau"], removed_dof = n == 2 ? 5 : 6), rng = Xoshiro(0),
        )
        E, Y, G = Float64[], similar(X), Ref(0.0)
        function record(s)
            push!(E, s.potential.result.energy / HARTREE_TO_EV)
            Y[:, :, length(E)] = s.system.positions ./ BOHR_TO_ANGSTROM
            G[] = max(G[], maximum(abs, s.potential.result.forces) * BOHR_TO_ANGSTROM / HARTREE_TO_EV)
            return nothing
        end
        record(sim)
        PureAtomistic.run!(sim, size(X, 3) - 1; observer = record)
        return (; E, X = Y, G = G[], dE = maximum(abs, E .- c["energies"]), dX = maximum(abs, Y .- X))
    end

    """
    The largest difference (bohr) that a gradient difference of 2e-7 Ha/bohr, the largest closed-shell
    residual of `docs/src/parity.md`, makes over the run: `δF t² / (2 m)` for the lightest atom.
    """
    function position_bound(c)
        t = (size(frames(c, "positions"), 3) - 1) * c["dt"] * TIME_AU_PER_FS
        return 2.0e-7 * t^2 / (2 * minimum(c["masses"]) * ME_PER_AMU)
    end

    "Test the run of the capture `name` with `thermostat` against the stored frames."
    function compare(name, thermostat)
        c = capture(name)
        r = trajectory(c, thermostat)
        bound = position_bound(c)
        println("md oracle: $name, $(length(r.E)) frames, energy within $(r.dE) Ha, positions within $(r.dX) bohr (bound $bound)")
        @test length(r.E) == length(c["energies"])
        # The tolerances are measured margins, and at most what the gradient difference can cause: the energy
        # follows the positions with the largest gradient of the run.
        @test tolerance("position") <= bound
        @test tolerance("energy") <= r.G * bound * sqrt(3 * length(c["masses"])) + 1.0e-9
        @test r.dX <= tolerance("position")
        @test r.dE <= tolerance("energy")
        return nothing
    end

    "The array `field` of the release run of the oracle kernel `kernel` in the cache."
    function cached(kernel, field)
        dir = joinpath(pkgdir(QuantumEngine), "bench", "results", "oracle_cache")
        for file in readdir(dir; join = true)
            text = read(file, String)
            occursin(Regex("\"kernel\": ?\"$kernel\""), text) && occursin(r"\"build\": ?\"release\"", text) || continue
            m = match(Regex("\"$field\": ?\\[([^\\]]*)\\]"), text)
            isnothing(m) || return [parse(Float64, x) for x in split(m[1], ',')]
        end
        error("no cached $kernel")
    end
end

@testitem "md oracle: nve" setup = [MDOracle] begin
    for name in ("h2_nve", "water_nve")
        compare(name, (; kw...) -> nothing)
    end
end

@testitem "md oracle: nhc" setup = [MDOracle] begin
    using PureAtomistic: NoseHooverChain
    # The oracle's chain step has three equal substeps and no higher-order weights.
    compare("water_nhc", (; T, τ, removed_dof) -> NoseHooverChain(T, τ, zeros(6); removed_dof, substeps = 3, weights = (1.0,)))
end

@testitem "md oracle: berendsen" setup = [MDOracle] begin
    using PureAtomistic: BerendsenThermostat
    compare("water_berendsen", (; T, τ, removed_dof) -> BerendsenThermostat(T, τ; removed_dof))
end

@testitem "md oracle: spectrum" setup = [MDOracle] begin
    using PureAtomistic.Analysis: vacf!, velocity_spectrum!
    # The synthetic trajectory of the harness: atoms, axes and frames count from 0.
    frame(t) = (; velocities = [cos(0.05 * (3a + k) * t) for k in 0:2, a in 0:2], time = 0.5t)
    lags, c = zeros(1000), zeros(1000)
    vacf!(lags, c, zeros(20_000), frame.(0:1999); masses = MDOracle.cached("vacf", "masses"))
    want = MDOracle.cached("vacf", "vacf")
    @test maximum(abs, c .- want) <= 1.0e-10 * maximum(abs, want)
    spectrum = zeros(801)
    velocity_spectrum!(spectrum, 0.0:5.0:4000.0, lags, c)
    want = MDOracle.cached("vdos", "intensities")
    # The oracle sets negative intensities to 0.
    println("md oracle: spectrum within $(maximum(abs, max.(spectrum, 0) .- want) / maximum(want)) of its maximum")
    @test maximum(abs, max.(spectrum, 0) .- want) <= 1.0e-10 * maximum(want)
end
