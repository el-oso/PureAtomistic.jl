# Writes `values.toml`: molecular dynamics of four atoms on springs computed by Molly, for the items
# "molly: …" of `thermostats_tests.jl`. See README.md.
module MollyReference

    using Molly
    using Molly: propagate_nose_hoover_chain!
    using Random: Xoshiro
    using Statistics: mean, var
    using TOML

    # The constants of PureAtomistic: Boltzmann's constant in eV/K and one amu in eV fs²/Å². With lengths in Å,
    # energies in eV and times in fs as plain numbers no unit conversion of Molly takes part.
    const KB = 1.380649e-23 / 1.602176634e-19
    const AMU = 1.6605390666e-27 / (1.602176634e-19 * 1.0e-10)
    const MASS = 35.0
    const TEMPERATURE = 300.0
    const TAU = 20.0
    # Springs between all pairs, k (r - r0)² / 2, and one from every atom to its site, k_i |x - x_i|² / 2. The
    # sites leave no momentum conserved, so the averages do not depend on the start.
    const K_PAIR = MASS * AMU * 0.1^2 / 4
    const R0 = 2.0
    const K_SITE = (0.5, 0.8, 1.1, 1.4)
    const SITES = [SVector(1.0, 1.0, 1.0), SVector(1.0, -1.0, -1.0), SVector(-1.0, 1.0, -1.0), SVector(-1.0, -1.0, 1.0)] ./ sqrt(2)
    const PAIRS = [(i, j) for i in 1:4 for j in (i + 1):4]
    # Molly keeps the coordinates in 0 … BOX; the atoms sit around its middle, far from a wrap.
    const BOX = 1000.0
    shifted(x) = x .+ BOX / 2

    function cluster()
        bonds = InteractionList2Atoms(first.(PAIRS), last.(PAIRS), [HarmonicBond(K_PAIR, R0) for _ in PAIRS])
        restraints = InteractionList1Atoms(collect(1:4), [HarmonicPositionRestraint(K_SITE[i], shifted(SITES[i])) for i in 1:4])
        return System(;
            atoms = [Atom(; index = i, mass = MASS * AMU, charge = 0.0, σ = 0.0, ϵ = 0.0) for i in 1:4],
            coords = shifted.(start_positions()), velocities = start_velocities(), boundary = CubicBoundary(BOX),
            specific_inter_lists = (bonds, restraints), force_units = NoUnits, energy_units = NoUnits, k = KB,
        )
    end

    start_positions() = [s .+ 0.1 .* SVector(sin(3.0i), cos(5.0i), sin(7.0i)) for (i, s) in enumerate(SITES)]
    start_velocities() = [0.004 .* SVector(cos(2.0i), sin(3.0i), cos(5.0i + 1)) for i in 1:4]
    vectors(x) = [collect(p) for p in x]

    function verlet()
        sys = cluster()
        vv = VelocityVerlet(; dt = 0.5, remove_CM_motion = 0)
        frames = map(10:10:100) do step
            simulate!(sys, vv, 10; run_loggers = false, n_threads = 1)
            Dict{String, Any}(
                "step" => step, "positions" => vectors([p .- BOX / 2 for p in sys.coords]), "velocities" => vectors(sys.velocities),
                "potential" => potential_energy(sys), "kinetic" => kinetic_energy(sys),
            )
        end
        return Dict{String, Any}("dt" => 0.5, "x0" => vectors(start_positions()), "v0" => vectors(start_velocities()), "frames" => frames)
    end

    # The chain alone, for `n_dof` degrees of freedom whose doubled kinetic energy is `ke_ratio n_dof k T` at first:
    # its state and the factor of the velocities after 1 and 10 updates over `dt`.
    function chain()
        ξ, v, G = [0.1, -0.2, 0.05], [0.004, -0.002, 0.003], zeros(3)
        n_dof, ratio, dt = 9, 1.3, 0.25
        out = Dict{String, Any}(
            "n_dof" => n_dof, "ke_ratio" => ratio, "dt" => dt, "n_mts" => 3, "tau" => TAU, "temperature" => TEMPERATURE, "xi0" => copy(ξ), "v0" => copy(v),
        )
        total = 1.0
        for call in 1:10
            total *= propagate_nose_hoover_chain!(ξ, v, G, ratio * total^2, n_dof, 1 / TAU^2, dt, 3, (1.0,))
            call in (1, 10) && (out["after_$call"] = Dict{String, Any}("scale" => total, "xi" => copy(ξ), "v" => copy(v)))
        end
        return out
    end

    # Mean and variance of the kinetic energy over the last nine tenths of `n` steps, with the standard errors
    # of 50 blocks.
    function averages(simulator, n; conserved::Bool)
        H = Float64[]
        function record(sys, args...; heat_bath_energy = NaN, kwargs...)
            conserved && push!(H, total_energy(sys) + heat_bath_energy)
            return kinetic_energy(sys)
        end
        sys = System(cluster(); loggers = (kinetic = GeneralObservableLogger(record, Float64, 1),))
        simulate!(sys, simulator, n; n_threads = 1, rng = Xoshiro(1))
        K = values(sys.loggers.kinetic)[(n ÷ 10 + 1):end]
        m = mean(K)
        blocks = collect(Iterators.partition(K, length(K) ÷ 50))[1:50]
        out = Dict{String, Any}(
            "n_dof" => sys.df, "steps" => n, "mean" => m, "mean_error" => sqrt(var(mean.(blocks)) / 50),
            "variance" => var(K), "variance_error" => sqrt(var([mean((b .- m) .^ 2) for b in blocks]) / 50),
            "dt" => simulator.dt, "tau" => TAU, "temperature" => TEMPERATURE,
        )
        conserved && (out["conserved_spread"] = maximum(H) - minimum(H))
        return out
    end

    function main(file)
        chain_run = NoseHoover(; dt = 1.0, temperature = TEMPERATURE, damping = TAU, chain_length = 3, n_mts = 1, n_yoshida_suzuki = 7, remove_CM_motion = 0)
        rescaled_run = VelocityVerlet(; dt = 1.0, coupling = VelocityRescaleThermostat(TEMPERATURE, TAU), remove_CM_motion = 0)
        data = Dict{String, Any}(
            "molly" => string(pkgversion(Molly)), "julia" => string(VERSION),
            "model" => Dict{String, Any}("kb" => KB, "amu" => AMU, "mass" => MASS, "k_pair" => K_PAIR, "r0" => R0, "k_site" => collect(K_SITE), "sites" => vectors(SITES)),
            "verlet" => verlet(), "chain" => chain(),
            "nhc" => averages(chain_run, 1_000_000; conserved = true), "csvr" => averages(rescaled_run, 1_000_000; conserved = false),
        )
        open(io -> TOML.print(io, data; sorted = true), file, "w")
        return nothing
    end

end

MollyReference.main(joinpath(@__DIR__, "values.toml"))
