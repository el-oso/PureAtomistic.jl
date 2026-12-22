"""
    MDOptions(; dt_fs = 0.5, nsteps = 1000, temperature_K = 298.15, thermostat = :nhc, tau_fs = 100,
              nhc_length = 3, remove_drift = true, seed = 0x853C49E6748FEA9B, trajectory_path = nothing)

The options of [`run_md`](@ref).

- `dt_fs` (> 0): the time step; `nsteps` (≥ 0): the steps, so a run has `nsteps + 1` frames from `t = 0`.
- `temperature_K` (≥ 0, and > 0 with a thermostat): the temperature of the initial velocities and of the
  thermostat. At 0 the run starts at rest.
- `thermostat`: `:nve` (none), `:nhc` (a Nosé–Hoover chain of `nhc_length ≥ 2` thermostats), `:csvr`
  (stochastic velocity rescaling, `PureAtomistic.BussiThermostat`) or `:berendsen` (weak coupling, which does
  not sample the canonical distribution); `tau_fs` (> 0) is its coupling time.
- `remove_drift`: the initial velocities have no linear and no angular momentum, and the degrees of freedom
  count without them (see [`run_md`](@ref)).
- `seed`: of the generator that draws the initial velocities and the noise of `:csvr`.
- `trajectory_path`: a file for the frames, with a `.csv` table beside it (see [`run_md`](@ref)).

An invalid value throws an `ArgumentError`; `:nose_hoover`, a single thermostat instead of a chain, throws
`NotImplemented`.
"""
struct MDOptions
    dt_fs::Float64
    nsteps::Int
    temperature_K::Float64
    thermostat::Symbol
    tau_fs::Float64
    nhc_length::Int
    remove_drift::Bool
    seed::UInt64
    trajectory_path::Union{Nothing, String}
    function MDOptions(;
            dt_fs::Real = 0.5, nsteps::Integer = 1000, temperature_K::Real = 298.15, thermostat::Symbol = :nhc, tau_fs::Real = 100,
            nhc_length::Integer = 3, remove_drift::Bool = true, seed::Integer = 0x853C49E6748FEA9B,
            trajectory_path::Union{Nothing, AbstractString} = nothing,
        )
        thermostat === :nose_hoover &&
            throw(NotImplemented("12 §thermostats", "a single Nosé–Hoover thermostat is not built; use the chain, thermostat = :nhc"))
        thermostat in (:nve, :nhc, :csvr, :berendsen) ||
            throw(ArgumentError(@msg("dynamics: unknown thermostat :$(thermostat) (expected :nve, :nhc, :csvr or :berendsen)")))
        isfinite(dt_fs) && dt_fs > 0 || throw(ArgumentError(@msg("dynamics: the time step must be positive and finite, got $(Float64(dt_fs)) fs")))
        nsteps >= 0 || throw(ArgumentError(@msg("dynamics: nsteps must be ≥ 0, got $(nsteps)")))
        isfinite(temperature_K) && temperature_K >= 0 ||
            throw(ArgumentError(@msg("dynamics: the temperature must be ≥ 0 and finite, got $(Float64(temperature_K)) K")))
        if thermostat !== :nve
            temperature_K > 0 || throw(ArgumentError(@msg("dynamics: the thermostat :$(thermostat) needs a temperature above 0 K")))
            isfinite(tau_fs) && tau_fs > 0 ||
                throw(ArgumentError(@msg("dynamics: the coupling time must be positive and finite, got $(Float64(tau_fs)) fs")))
        end
        thermostat !== :nhc || nhc_length >= 2 || throw(ArgumentError(@msg("dynamics: nhc_length must be ≥ 2, got $(nhc_length)")))
        path = isnothing(trajectory_path) ? nothing : String(trajectory_path)
        isnothing(path) || !(endswith(path, ".csv") || endswith(path, ".CSV")) ||
            throw(ArgumentError(@msg("dynamics: trajectory_path $(path) ends in .csv, the name of the table written beside it")))
        return new(dt_fs, nsteps, temperature_K, thermostat, tau_fs, nhc_length, remove_drift, seed % UInt64, path)
    end
end

"""
    MDStepError(step, cause)

The error that stops a run of [`run_md`](@ref): the evaluation of step `step` failed (step 0 is the start
geometry) with the error `cause`, kept as it is. The frames of the steps before it are in the files of the
run.
"""
struct MDStepError <: QuantumEngineError
    step::Int
    cause::Exception
end

function Base.showerror(io::Base.IO, e::MDStepError)
    print(io, "dynamics: step ")
    print(io, e.step)
    print(io, " failed (its error is the field `cause`)")
    return nothing
end

"""
    run_md(evaluator, mol::Molecule{T}; options = MDOptions(), velocities = nothing, logger = <silent>)
        -> (; frames, conserved, temperature, dof)

Born–Oppenheimer molecular dynamics of `mol` on the energies and gradients of `evaluator(mol) -> (E, G)` (Ha,
Ha/bohr), such as a [`Gradients.Evaluator`](@ref QuantumEngine.Gradients.Evaluator). PureAtomistic integrates
the equations of motion with velocity Verlet and the thermostat of `options`, one evaluation per step. The
masses are those of [`Vibrations.masses`](@ref QuantumEngine.Vibrations.masses). `mol` does not change.

The result is in PureAtomistic's units. `frames` holds `options.nsteps + 1` `PureAtomistic.IO.Frame{T}`s from
`t = 0`: positions (Å), velocities (Å/fs), forces (eV/Å), potential energy (eV) and time (fs). `conserved` is
the quantity (eV) that the equations of motion conserve: potential plus kinetic energy for `:nve`, with the
energy of the chain added for `:nhc`, and `NaN` for `:csvr` and `:berendsen`, which have none. `temperature`
is the kinetic temperature (K) at the `dof` degrees of freedom.

The run starts from `velocities` (`3 × natom`, Å/fs) when they are given, and from Maxwell–Boltzmann
velocities at `options.temperature_K` otherwise. With `options.remove_drift` neither has a linear or angular
momentum: it is removed from the drawn velocities, and given ones that have it throw (a linear momentum above
`√eps(T)` of the sum of the atoms' own, or a rotation above `√eps(T)` of the largest velocity component). The integrator and the
thermostats conserve both, so `dof` is `3n − 6`, or 1 for two atoms; a linear molecule of more atoms counts as
`3n − 6` too, since it bends. Without `remove_drift`, and for one atom, `dof` is `3n`. External point charges
do not conserve the momenta, so a molecule with point charges and `remove_drift = true` throws.

With `options.trajectory_path` every frame goes to that file as extended XYZ with the energy, forces and
velocities, and a row `step,time_fs,potential,kinetic,conserved,temperature` (eV, K) to the file of the
same name with the extension `.csv`; existing files are replaced, and both are flushed at every step. `logger` gets one line per step at
`Normal`.

A failed evaluation throws an [`MDStepError`](@ref) that names the step; the files then hold the frames
before it. A ghost atom throws an `ArgumentError` before any evaluation.
"""
function run_md(
        evaluator, mol::Molecule{T}; options::MDOptions = MDOptions(), velocities::Union{Nothing, AbstractMatrix} = nothing,
        logger::Logger = Logger(devnull, devnull; verbosity = Silent),
    ) where {T <: AbstractFloat}
    options.remove_drift && !isempty(mol.point_charges) && throw(
        ArgumentError("dynamics: external point charges do not conserve the momentum of the molecule; set remove_drift = false")
    )
    potential = EvaluatorPotential(evaluator, mol)
    sys = molecule_system(mol)
    n = length(mol.atoms)
    # One atom has no drift to remove that is not its only motion.
    drift = options.remove_drift && n > 1
    dof = drift ? max(3n - 6, 1) : 3n
    rng = Xoshiro(options.seed)
    if !isnothing(velocities)
        copyto!(sys.velocities, _given_velocities(mol, velocities, drift))
    elseif options.temperature_K > 0
        maxwell_boltzmann!(sys, options.temperature_K, rng; remove_com = drift, remove_rotation = drift)
    end
    run(thermostat) = _with_files(options, thermostat, potential, sys, rng, dof, logger, [a.symbol for a in potential.mol.atoms])
    K, τ, removed_dof = options.temperature_K, options.tau_fs, 3n - dof
    # Each thermostat is a call of its own, so no variable holds one of several types.
    if options.thermostat === :nve
        return run(nothing)
    elseif options.thermostat === :nhc
        return run(NoseHooverChain(K, τ, zeros(2 * options.nhc_length); removed_dof))
    elseif options.thermostat === :csvr
        return run(BussiThermostat(K, τ; removed_dof))
    else
        return run(BerendsenThermostat(K, τ; removed_dof))
    end
end

# The given velocities as a matrix of `mol`'s element type. With `drift` they must have no linear and no
# angular momentum, up to √eps of the sum of the atoms' own.
function _given_velocities(mol::Molecule{T}, velocities::AbstractMatrix, drift::Bool) where {T}
    sys = molecule_system(mol)
    V = sys.velocities
    size(velocities) == size(V) || throw(
        DimensionMismatch(@msg("dynamics: velocities have size ($(size(velocities, 1)), $(size(velocities, 2))), expected (3, $(size(V, 2)))"))
    )
    copyto!(V, velocities)
    all(isfinite, V) || throw(ArgumentError("dynamics: the velocities must be finite"))
    given = copy(V)
    drift || return given
    tol = sqrt(eps(T))
    scale = zero(T)
    for a in axes(V, 2)
        scale += sys.masses[a] * sqrt(V[1, a]^2 + V[2, a]^2 + V[3, a]^2)
    end
    p = total_momentum(sys)
    max(abs(p[1]), abs(p[2]), abs(p[3])) <= tol * scale ||
        throw(ArgumentError("dynamics: the given velocities have a linear momentum; remove it or set remove_drift = false"))
    vmax = maximum(abs, V)
    remove_rotation!(sys)
    rotating = false
    for (v, w) in zip(V, given)
        rotating |= abs(v - w) > tol * vmax
    end
    rotating && throw(ArgumentError("dynamics: the given velocities have an angular momentum; remove it or set remove_drift = false"))
    return given
end

# What a run records after every step: called by `PureAtomistic.run!` as its observer.
struct _Recorder{T <: AbstractFloat, L <: Logger}
    symbols::Vector{String}
    dof::Int
    frames::Vector{PureAtomistic.IO.Frame{T}}
    conserved::Vector{T}
    temperature::Vector{T}
    # The trajectory and the table, or nothing.
    files::Vector{IOStream}
    logger::L
end

function _with_files(options::MDOptions, thermostat, potential::EvaluatorPotential{T}, sys, rng, dof::Int, logger, symbols) where {T}
    files = IOStream[]
    path = options.trajectory_path
    try
        if !isnothing(path)
            push!(files, open(path, "w"))
            push!(files, open(output_base(path) * ".csv", "w"))
            print(files[2], "step,time_fs,potential,kinetic,conserved,temperature\n")
        end
        rec = _Recorder(symbols, dof, PureAtomistic.IO.Frame{T}[], T[], T[], files, logger)
        return _simulate(options, thermostat, potential, sys, rng, rec)
    finally
        foreach(close, files)
    end
end

function _simulate(options::MDOptions, thermostat, potential, sys, rng, rec::_Recorder)
    sim = try
        PureAtomistic.Simulation(sys, potential, PureAtomistic.VelocityVerlet(options.dt_fs); thermostat, rng)
    catch err
        err isa InterruptException && rethrow()
        throw(MDStepError(0, err))
    end
    rec(sim)
    try
        PureAtomistic.run!(sim, options.nsteps; observer = rec)
    catch err
        # `run!` calls the recorder after each finished step, so when the recorder itself fails (a full disk)
        # it has no more frames than finished steps, and the error is not that of an evaluation.
        (err isa InterruptException || length(rec.frames) <= sim.step_count) && rethrow()
        throw(MDStepError(sim.step_count + 1, err))
    end
    return (; rec.frames, rec.conserved, rec.temperature, rec.dof)
end

function (rec::_Recorder{T})(sim) where {T}
    sys, result = sim.system, sim.potential.result
    time = T(sim.step_count * sim.integrator.dt)
    frame = PureAtomistic.IO.Frame(
        rec.symbols, copy(sys.positions); forces = copy(result.forces), velocities = copy(sys.velocities),
        pbc = (false, false, false), energy = result.energy, time,
    )
    kinetic = kinetic_energy(sys)
    conserved = _conserved(sim.thermostat, sim)
    K = temperature(sys; dof = rec.dof)
    if !isempty(rec.files)
        PureAtomistic.IO.write_extxyz(rec.files[1], frame)
        _write_row(rec.files[2], sim.step_count, time, result.energy, kinetic, conserved, K)
        foreach(flush, rec.files)
    end
    push!(rec.frames, frame)
    push!(rec.conserved, conserved)
    push!(rec.temperature, K)
    _log_step(rec.logger, sim.step_count, time, result.energy, K)
    return nothing
end

_conserved(::Nothing, sim) = PureAtomistic.total_energy(sim)
_conserved(th::NoseHooverChain, sim) = oftype(sim.potential.result.energy, PureAtomistic.total_energy(sim) + extended_energy(th, sim.system))
_conserved(::AbstractThermostat, sim) = oftype(sim.potential.result.energy, NaN)

function _write_row(io::IOStream, step::Int, values::Vararg{AbstractFloat, 5})
    print(io, step)
    for x in values
        print(io, ',')
        print(io, Float64(x))
    end
    print(io, '\n')
    return nothing
end

function _log_step(logger::Logger, step::Int, time, energy, K)
    log_print(
        logger, Normal,
        "MD step " * fmt_int(step, 6) * "  t = " * fmt_fixed(time, 10, 3) * " fs  E = " * fmt_fixed(energy, 18, 8) * " eV  T = " * fmt_fixed(K, 10, 2) * " K",
    )
    return nothing
end
