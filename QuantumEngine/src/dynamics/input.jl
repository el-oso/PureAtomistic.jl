# The library path of a molecular-dynamics run of an input file.

# The fewest SCF iterations allowed per step, as in the oracle: an MD run stops at the first step that does
# not converge.
const MD_MIN_ITERATIONS = 100

# The wavenumbers of the spectrum a run writes (cm⁻¹), as in the oracle.
const VDOS_WAVENUMBERS = 0.0:5.0:4000.0

"""
    md_from_input(path; output = nothing, echo = false, nworkers = 1, memory_limit_bytes = 512_000_000)
        -> (; frames, conserved, temperature, dof)

The molecular-dynamics run ([`run_md`](@ref)) of the input file `path`: the molecule, method, basis set and SCF
settings of the input, its `temperature` and the settings of its `md` ([`Input.MDSpec`](@ref
QuantumEngine.Input.MDSpec)). The energy and gradient come from an [`Evaluator`](@ref
QuantumEngine.Gradients.Evaluator), whose SCF starts from the density of the previous step and may take the
input's `max_iterations`, but at least 100. The inputs the gradient does not differentiate throw
`NotImplemented` before any SCF, as for [`gradient_from_input`](@ref
QuantumEngine.Gradients.gradient_from_input). The run mode of the input is not read.

The log, one line per step and then the potential energy of the last frame, goes to the file named by the input's `output` setting or `output`
(`<input>.log` by default). The extended XYZ frames go to the input's `trajectory_file`, or to the log's name
with the extension `.xyz`, and the table to the name of that file with the extension `.csv`.

The spectrum of the velocities goes to the log's name with the extension `.vdos.csv`: `wavenumber,intensity`
(cm⁻¹, fs) from 0 to 4000 cm⁻¹ by 5, the Hann-windowed transform of the mass-weighted autocorrelation function
over half of the frames. It has no rows for a run of fewer than 3 frames or with atoms at rest.

Throws an `ArgumentError` before any evaluation when an output is the input file or two outputs have one name.

An input that is parsed already is given before its path, `md_from_input(inp::InputFile, path; ...)`: `path` then only names the outputs.
With `echo` the log also goes to standard output.
"""
md_from_input(path::AbstractString; kw...) = md_from_input(Input.parse_input(path).input, path; kw...)
function md_from_input(
        inp::Input.InputFile, path::AbstractString; output::Union{Nothing, AbstractString} = nothing, echo::Bool = false, nworkers::Integer = 1,
        memory_limit_bytes::Integer = 512_000_000,
    )
    options, logfile, files = _run_settings(path, inp, output)
    mol = Input.molecule(inp)
    return _with_input_evaluator(inp, Int(nworkers), Int(memory_limit_bytes), 0.0, MD_MIN_ITERATIONS) do make
        with_run_log(logfile; echo) do log
            logger = Logger(devnull, log; verbosity = verbosity_from_input(inp.verbosity))
            result = run_md(make(), mol; options, logger)
            _write_spectrum(last(files), result.frames, masses(mol))
            log_final_results(logger, last(result.frames).energy / HARTREE_TO_EV, files, Int(nworkers))
            return result
        end
    end
end

# The options of the run of `inp`, read from `path`, the name of its log and those of its other files: the frames, their table and the spectrum.
function _run_settings(path::AbstractString, inp::Input.InputFile, output::Union{Nothing, AbstractString})
    md = inp.md
    logfile = log_path(path, isnothing(output) ? inp.output : String(output))
    base = output_base(logfile)
    trajectory = something(md.trajectory_file, base * ".xyz")
    options = MDOptions(;
        dt_fs = md.time_step, nsteps = md.max_steps, temperature_K = inp.temperature, md.thermostat, tau_fs = md.thermostat_tau,
        nhc_length = md.thermostat_chain_length, md.remove_drift, seed = md.md_seed, trajectory_path = trajectory,
    )
    files = [trajectory, output_base(trajectory) * ".csv", base * ".vdos.csv"]
    check_outputs(path, (logfile, files[1], files[2], files[3]))
    return options, logfile, files
end

# The spectrum of the velocities of `frames` in `file`, without rows for fewer than 3 frames or atoms at rest.
function _write_spectrum(file::String, frames::Vector{PureAtomistic.IO.Frame{T}}, m::Vector{T}) where {T}
    n = length(frames)
    moving = n >= 3 && any(f -> any(!iszero, f.velocities), frames)
    intensity = zeros(T, moving ? length(VDOS_WAVENUMBERS) : 0)
    if moving
        nlags = min(max(n ÷ 2, 4), n)
        f = vacf(frames; masses = m, max_lag = nlags - 1)
        velocity_spectrum!(intensity, VDOS_WAVENUMBERS, f.lag_fs, f.c)
    end
    open(file, "w") do io
        print(io, "wavenumber,intensity\n")
        for (ν, x) in zip(VDOS_WAVENUMBERS, intensity)
            print(io, ν)
            print(io, ',')
            print(io, Float64(x))
            print(io, '\n')
        end
    end
    return nothing
end
